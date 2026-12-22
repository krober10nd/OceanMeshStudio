"""Doing work on several cores, with the same result whatever their number.

Threads share the mesh and the grids, so nothing is copied, and numpy and scipy let other threads run while they work on
arrays.  Work over n rows is cut into pieces of a fixed number of rows (never depending on the number of cores), each piece
writes only its own rows of the answer, and nothing is added up across pieces.  So the answer is the same bit for bit on 1 core
and on 32, and the same as doing all rows at once.  Pieces also fit in a core's cache, which helps on one core too.

    parallel.set_cores(8)                                # for this session; keep=True: also for later ones
    y = parallel.rows(lambda s: f(x[s]), len(x))         # arrays (or a tuple of them) with one row for each row of x
    i = parallel.pick(lambda s: s.start + np.flatnonzero(x[s] > 0), len(x))      # any number of rows from each piece, in order
    a, b = parallel.together(lambda: g(x), lambda: h(x))

How many cores: set_cores(), else the environment variable OCEANMESHSTUDIO_CORES, else the number kept from an earlier session,
else all this computer lets us use.  Work started from inside a piece uses that piece's share of them.

Author: Keith Roberts.
"""
from __future__ import annotations

import contextlib
import contextvars
import json
import os
import threading

import numpy as np

from .cancel import check as _stop_check

GRAIN = 32_768                     # rows in a piece: some hundred microseconds of work, a few hundred kilobytes
_lock = threading.Lock()
_here = threading.local()          # .cores: this thread is working on a piece, with so many cores to itself
_cores = None
_pool, _pool_n = None, 0


# ----------------------------------------------------------------------------- how many
def available():
    """Cores this computer lets the program use."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return max(1, os.cpu_count() or 1)


def _file():
    from .debuglog import cache_dir
    return cache_dir() / "cores.json"


def _number(v):
    try:
        v = int(v)
    except (TypeError, ValueError):
        return None
    return v if v >= 1 else None


def kept():
    """The number kept from an earlier session, or None (use all)."""
    try:
        return _number(json.loads(_file().read_text()).get("cores"))
    except (OSError, ValueError, AttributeError):
        return None


def cores():
    """Cores to use now (inside a piece of work: its share)."""
    global _cores
    mine = getattr(_here, "cores", None)
    if mine is not None:
        return mine
    if _cores is None:
        _cores = _number(os.environ.get("OCEANMESHSTUDIO_CORES", "").strip()) or kept() or available()
    return min(_cores, 256)


def set_cores(n=None, keep=False):
    """Use n cores from now on (None or 0: all).  More than the computer has is allowed, and no faster.  keep: later sessions too."""
    global _cores
    v = None if n in (None, 0, "", "0") else _number(n)
    if v is None and n not in (None, 0, "", "0"):
        raise ValueError("the number of cores must be a whole number, 1 or more")
    _cores = v or available()
    if keep:
        try:
            f = _file()
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text(json.dumps({"cores": v}))
        except OSError:
            pass
    return cores()


@contextlib.contextmanager
def using(n):
    """Within the block, n cores."""
    global _cores
    was = _cores
    set_cores(n)
    try:
        yield
    finally:
        _cores = was


def memory():
    """Memory of this computer in bytes, or None when it cannot be told."""
    try:
        return float(os.sysconf("SC_PAGE_SIZE")) * os.sysconf("SC_PHYS_PAGES")
    except (AttributeError, ValueError, OSError):
        pass
    try:
        import ctypes

        class Status(ctypes.Structure):
            _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [(k, ctypes.c_ulonglong) for k in "abcdefg"]
        s = Status()
        s.length = ctypes.sizeof(s)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s))
        return float(s.a) or None
    except Exception:                                           # noqa: BLE001
        return None


def room(needs, part=0.3):
    """How many of several pieces of work, each needing so many bytes, may be under way at once within a part of the memory."""
    left, n = part * (memory() or 8e9), 0
    for b in sorted(needs, reverse=True):
        left -= b
        if left < 0:
            break
        n += 1
    return max(1, n)


def workers(n=None, least=50_000):
    """The `workers` for a k-d tree query of n places: threads cost more than they save on few."""
    return 1 if n is not None and n < least else cores()


# ----------------------------------------------------------------------------- doing it
def _threads(n):
    global _pool, _pool_n
    with _lock:
        if _pool is None or _pool_n < n:
            from concurrent.futures import ThreadPoolExecutor
            old, _pool, _pool_n = _pool, ThreadPoolExecutor(max_workers=n, thread_name_prefix="oceanmeshstudio"), n
            if old is not None:
                old.shutdown(wait=False)
        return _pool


def _run(job, count, most=None):
    """job(i) for i in 0 .. count-1, on as many cores as set, the calling thread being one of them.  An error (or a stop) in one
    ends the others at their next job and is raised here.  With more cores than jobs, each job may use its share of them."""
    have = cores()
    k = min(have, count, most or count)
    if k <= 1:
        for i in range(count):
            _stop_check()
            job(i)
        return
    todo, wrong = iter(range(count)), []

    def work():
        was, _here.cores = getattr(_here, "cores", None), have // k
        try:
            for i in todo:
                if wrong:
                    return
                _stop_check()
                job(i)
        except BaseException as e:                              # noqa: BLE001  (Cancelled is one)
            wrong.append(e)
        finally:
            _here.cores = was
    pool = _threads(k - 1)
    others = [pool.submit(contextvars.copy_context().run, work) for _ in range(k - 1)]      # (np.errstate goes along)
    work()
    for f in others:
        if not f.cancel():                                      # not begun yet: this thread has done everything
            f.result()
    if wrong:
        raise wrong[0]


def each(fn, n, grain=GRAIN):
    """fn(slice) for every piece of n rows."""
    _run(lambda i: fn(slice(i * grain, min(n, (i + 1) * grain))), -(-n // grain))


def rows(fn, n, grain=GRAIN):
    """The answers of fn(slice) one below the other: an array, or a tuple of arrays, with a row for each of n rows."""
    if n <= grain:
        return fn(slice(0, n))
    first = fn(slice(0, grain))
    many = isinstance(first, tuple)
    out = [np.empty((n,) + a.shape[1:], a.dtype) for a in (first if many else (first,))]

    def job(i):
        s = slice(i * grain, min(n, (i + 1) * grain))
        r = first if i == 0 else fn(s)
        for o, a in zip(out, r if many else (r,)):
            o[s] = a
    _run(job, -(-n // grain))
    return tuple(out) if many else out[0]


def pick(fn, n, grain=GRAIN):
    """Like rows, where a piece gives any number of rows; they are joined in order."""
    if n <= grain:
        return fn(slice(0, n))
    got = [None] * -(-n // grain)

    def job(i):
        got[i] = fn(slice(i * grain, min(n, (i + 1) * grain)))
    _run(job, len(got))
    if isinstance(got[0], tuple):
        return tuple(np.concatenate(v) for v in zip(*got))
    return np.concatenate(got)


def together(*fns, most=None):
    """The answers of several functions without arguments, run at the same time (at most so many)."""
    out = [None] * len(fns)

    def job(i):
        out[i] = fns[i]()
    _run(job, len(fns), most)
    return out


def over(fn, items, most=None):
    """[fn(x) for x in items], several at a time."""
    items = list(items)
    return together(*[(lambda x=x: fn(x)) for x in items], most=most) if items else []


def order(key, n):
    """np.argsort(key, kind="stable") for whole numbers 0 .. n-1, by counting instead of comparing; also where each number's
    entries begin (n + 1 rows)."""
    N = len(key)
    if N < 20_000:                                               # (setting up the counting takes longer)
        i = np.argsort(key, kind="stable")
        return i, np.r_[0, np.cumsum(np.bincount(key, minlength=max(n, 1)))]
    from scipy import sparse
    t = np.int32 if max(N, n) < 2 ** 31 - 1 else np.int64
    m = sparse.csr_matrix((np.arange(N, dtype=t), np.asarray(key).astype(t, copy=False), np.array([0, N], t)), shape=(1, max(n, 1))).tocsc()
    return m.data, m.indptr


def take(a, i, grain=GRAIN):
    """a[i] along the first axis (numpy's own indexing is several times slower for rows of two or three numbers)."""
    return rows(lambda s: a.take(i[s], axis=0), len(i), grain)
