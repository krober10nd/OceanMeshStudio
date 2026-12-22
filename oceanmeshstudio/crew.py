"""Work on several cores that numpy cannot share out: helper programs beside this one.

Improving a small area is thousands of short steps in Python, and Python runs one thread at a time (two threads took twice as long
as one).  So the areas go to helpers: Python programs of their own, started when first needed and closed after half a minute
without work.  An area is small, so sending it there and back costs little.

    crew.each("oceanmeshstudio.gui.batch:attempt", tasks)        # [attempt(t) for t in tasks], in order

The function is named by its module and name, so that a helper can find it.  With one core, or when helpers cannot be started, the
work is done here.  The answers do not depend on who does the work.  Helpers are started by themselves, not through
multiprocessing: that would run a user's own script again on Windows and macOS.

Author: Keith Roberts.
"""
from __future__ import annotations

import atexit
import importlib
import os
import pickle
import struct
import subprocess
import sys
import threading
from pathlib import Path

from . import parallel as par
from .cancel import check as _stop_check

IDLE = 30.0                                  # seconds without work until the helpers are closed
EACH = 300e6                                 # memory a helper may need
_lock = threading.Lock()
_free = []                                   # helpers without work
_timer = None


class Failed(RuntimeError):
    """The function raised an error in a helper (its report is the message)."""


def _find(name):
    module, _, fn = name.partition(":")
    return getattr(importlib.import_module(module), fn)


def _send(f, x):
    b = pickle.dumps(x, protocol=pickle.HIGHEST_PROTOCOL)
    f.write(struct.pack("<Q", len(b)))
    f.write(b)
    f.flush()


def _receive(f):
    h = f.read(8)
    if len(h) < 8:
        raise EOFError
    n = struct.unpack("<Q", h)[0]
    b = f.read(n)
    if len(b) < n:
        raise EOFError
    return pickle.loads(b)


class _Helper:
    def __init__(self):
        env = {**os.environ, "OCEANMESHSTUDIO_CORES": "1", **{k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}}
        more = {"creationflags": subprocess.CREATE_NO_WINDOW} if os.name == "nt" else {}
        self.p = subprocess.Popen([sys.executable, "-c", "from oceanmeshstudio.crew import main; main()"], stdin=subprocess.PIPE,
                                  stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=env, cwd=str(Path(__file__).resolve().parent.parent), **more)

    def do(self, name, x):
        _send(self.p.stdin, (name, x))
        return _receive(self.p.stdout)

    def close(self):
        for f in (self.p.kill, self.p.stdin.close, self.p.stdout.close, lambda: self.p.wait(5)):
            try:
                f()
            except (OSError, ValueError, subprocess.SubprocessError):
                pass


def main():
    """A helper: takes (function, argument) until its input ends."""
    out, given = os.fdopen(os.dup(1), "wb"), sys.stdin.buffer
    os.dup2(2, 1)                                                # whatever the work prints does not get between the answers
    if os.name == "nt":
        import msvcrt
        msvcrt.setmode(out.fileno(), os.O_BINARY)
        msvcrt.setmode(given.fileno(), os.O_BINARY)
    while True:
        try:
            name, x = _receive(given)
        except (EOFError, OSError):
            return
        try:
            r = (True, _find(name)(x))
        except Exception:                                        # noqa: BLE001
            import traceback
            r = (False, traceback.format_exc())
        _send(out, r)


def close():
    """End the helpers that have no work."""
    global _timer
    with _lock:
        if _timer is not None:
            _timer.cancel()
            _timer = None
        old = _free[:]
        _free.clear()
    for h in old:
        h.close()


atexit.register(close)


def _take():
    with _lock:
        while _free:
            h = _free.pop()
            if h.p.poll() is None:
                return h
    return _Helper()


def _give_back(h):
    global _timer
    with _lock:
        _free.append(h)
        if _timer is not None:
            _timer.cancel()
        _timer = threading.Timer(IDLE, close)
        _timer.daemon = True
        _timer.start()


def helpers(n):
    """How many helpers n pieces of work would get: 1 means the work is done here."""
    k = min(par.cores(), n)
    return min(k, par.room([EACH] * k)) if k > 1 and sys.executable else 1


def each(name, items, done=None):
    """[function(x) for x in items], several at a time.  done(): called here after each.  Stop ends the helpers at once."""
    items = list(items)
    k, fn = helpers(len(items)), _find(name)
    out, left, wrong = [None] * len(items), list(range(len(items)))[::-1], []
    ready = threading.Semaphore(0)

    def work():
        h = None
        try:
            h = _take()
            mine.append(h)
            while True:
                with turn:
                    if not left or wrong:
                        break
                    i = left.pop()
                try:
                    ok, r = h.do(name, items[i])
                except (OSError, EOFError, ValueError, pickle.PickleError, TypeError, AttributeError):
                    with turn:                                   # the helper is gone, or this cannot be sent: done here below
                        left.append(i)
                    return
                if not ok:
                    wrong.append(Failed(r))
                    break
                out[i] = (r,)
                ready.release()
            _give_back(h)
            h = None
        except OSError:                                          # none can be started
            pass
        finally:
            if h is not None:
                h.close()
    if k > 1:
        turn, mine = threading.Lock(), []
        threads = [threading.Thread(target=work, daemon=True) for _ in range(k)]
        for t in threads:
            t.start()
        try:
            while any(t.is_alive() for t in threads):
                if ready.acquire(timeout=0.05) and done:
                    done()
                _stop_check()
        except BaseException:
            left.clear()
            for h in mine:
                h.close()
            raise
        while ready.acquire(blocking=False):
            if done:
                done()
        if wrong:
            raise wrong[0]
    for i in range(len(items)):
        if out[i] is None:
            _stop_check()
            out[i] = (fn(items[i]),)
            if done:
                done()
    return [r[0] for r in out]
