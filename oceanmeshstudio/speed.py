"""How long mesh generation takes on this computer.

The time is close to nodes x iterations x a rate, plus the last triangulation and the cleaning, each close to nodes x a
rate.  The rates come from earlier runs on the same computer (kept in the cache folder); with none, from a trial of about
a second scaled from a reference computer.

Author: Keith Roberts.
"""
from __future__ import annotations

import json
import time

import numpy as np

from . import parallel as par
from .debuglog import cache_dir

# seconds per node on the reference computer (2 cores): one iteration, the last steps, cleaning, evening out, the front; and its trial
REF = {"iteration": 4.2e-6, "final": 2.0e-5, "clean": 7.0e-5, "even": 2.4e-4, "front": 5.0e-5}
REF_TRIAL_S = 1.0
KEEP = 12
MIN_NODES = 2000                    # smaller runs say little about large ones

_trial = {}                         # by number of cores


def _file():
    return cache_dir() / "generation_speed.json"


def _runs():
    try:
        r = json.loads(_file().read_text())
        return [x for x in r if isinstance(x, dict) and x.get("nodes", 0) >= MIN_NODES][-KEEP:]
    except (OSError, ValueError):
        return []


def record(nodes, iterations, iter_s, final_s, clean_s=None, even_s=None, front_s=None):
    """Remember a run: its nodes, its iterations and the seconds spent iterating, finishing, cleaning, evening out and on the front (None: not
    done).  Never fails."""
    if nodes < MIN_NODES or iterations < 3:
        return
    try:
        runs = _runs() + [{"nodes": int(nodes), "iteration": iter_s / nodes / iterations, "final": final_s / nodes,
                           "clean": None if clean_s is None else clean_s / nodes, "even": None if even_s is None else even_s / nodes,
                           "front": None if front_s is None else front_s / nodes, "cores": par.cores(), "when": time.strftime("%Y-%m-%d %H:%M")}]
        f = _file()
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(runs[-KEEP:]))
    except OSError:
        pass


def trial():
    """Seconds this computer takes for a fixed piece of the work with the cores set (once per session for each number)."""
    c = par.cores()
    if c not in _trial:
        from .delaunay import KeptDelaunay
        rng = np.random.default_rng(0)
        p = rng.random((40_000, 2))
        t = time.perf_counter()
        T = KeptDelaunay(p)
        for _ in range(3):
            p = p + 2e-4 * rng.standard_normal(p.shape)
            T.update(p)
        _trial[c] = time.perf_counter() - t
    return _trial[c]


def rates(nodes=None):
    """({iteration, final, clean, even, front} in seconds per node, whether they come from earlier runs here).  Runs of a similar
    size count most: the three nearest in size are used.  Only runs with the number of cores set now say how long one takes."""
    runs = [r for r in _runs() if r.get("cores", par.available()) == par.cores()]
    if runs:
        if nodes:
            runs = sorted(runs, key=lambda r: abs(np.log(r["nodes"] / nodes)))[:3]
        some = ("clean", "even", "front")
        k = min(2.0, trial() / REF_TRIAL_S) if not all(any(r.get(n) for r in runs) for n in some) else 1.0
        seen = {n: [r[n] for r in runs if r.get(n)] for n in some}
        return {"iteration": float(np.median([r["iteration"] for r in runs])), "final": float(np.median([r["final"] for r in runs])),
                **{n: float(np.median(v)) if v else REF[n] * k for n, v in seen.items()}}, True
    k = trial() / REF_TRIAL_S
    return {n: v * k for n, v in REF.items()}, False


def estimate(nodes, iterations, clean=True, even=False, front=False):
    """{low, high, seconds, known}: how long generating about `nodes` nodes takes if every iteration is used.  The
    range is wider when nothing has been generated on this computer yet."""
    r, known = rates(nodes)
    s = nodes * (iterations * r["iteration"] + r["final"] + (r["clean"] if clean else 0.0) + (r["even"] if even else 0.0) + (r["front"] if front else 0.0)) + 0.5
    lo, hi = (0.8, 1.25) if known else (0.6, 1.7)
    return {"low": lo * s, "high": hi * s, "seconds": s, "known": known}


STANDARD = 300_000                   # `nodes` of the standard comparison, which makes about 117,000 (this shape makes about 0.35 of it)
LARGER_CORES = 4                     # with fewer, the standard one says it all


def _counts():
    top = par.available()
    return sorted({2 ** i for i in range(9) if 2 ** i < top} | {top})


def larger(runs=None):
    """A comparison on a mesh large enough to keep all cores of this computer busy: {nodes, expect, seconds, cores, memory}, or None where
    the standard one is enough (fewer than 4 cores) or there is too little memory.  About 100,000 nodes for each core, at most 1.5 million,
    in at most six tenths of the memory.  seconds: about how long it takes, from the standard comparison's runs when given."""
    n, mem = par.available(), par.memory()
    if n < LARGER_CORES or not mem:
        return None
    room = (0.6 * mem - min(0.3e9 * n, 0.3 * mem)) / 2.5e3       # 300 MB for each worker (at most 30% in all), 2.5 GB for each million nodes
    expect = min(100_000 * n, 1_500_000, room)
    if expect < 300_000:
        return None
    expect = int(expect // 50_000) * 50_000
    if runs and [r["cores"] for r in runs] == _counts():
        seconds = (sum(r["seconds"] for r in runs) + runs[-1]["seconds"]) * expect / runs[0]["nodes"]
    else:
        part = [0.3 + 0.7 / c for c in _counts()]
        seconds = 88e-6 * expect * (sum(part) + part[-1])
    return {"nodes": int(expect / 0.35), "expect": expect, "seconds": seconds, "cores": n, "memory": mem}


def compare(counts=None, nodes=STANDARD, iterations=10, progress=None):
    """The same small job (a domain with a rough coast, its sizes and its mesh) with 1, 2, 4, ... cores: a list of {cores, seconds,
    same}, where same says whether the mesh is the first one bit for bit.  Shows what more cores bring on this computer."""
    from . import geodata as G
    from .cancel import check
    from .crs import CRS
    from .domain import Domain, Nest
    from .edgefx import SizeOptions, build_size
    from .meshgen import generate
    counts = sorted({max(1, int(c)) for c in counts}) if counts else _counts()
    t = np.linspace(0, 2 * np.pi, 40_000, endpoint=False)
    k = np.arange(2, 400)
    rng = np.random.default_rng(3)
    r = 1.2 * (1 + ((0.5 / k)[:, None] * np.cos(k[:, None] * t + rng.uniform(0, 6.28, len(k))[:, None])).sum(0) * 0.35)
    land = G.LineLayer("land", "", CRS.geographic(), [np.c_[-70 + r * np.cos(t), 38 + 0.8 * r * np.sin(t)]], [True])
    h0 = 1000.0 * (60_000 / nodes) ** 0.5
    box = np.array([[-74, 34.5], [-66, 34.5], [-66, 41.5], [-74, 41.5]])
    out, first = [], None
    for c in [counts[-1]] + counts:                            # the first time is for warming up
        check()
        if progress:
            progress(f"{c} core{'s' if c != 1 else ''}")
        with par.using(c):
            t0 = time.perf_counter()
            n = Nest("trial", outline=[box], shorelines=[land], h0=h0, size=SizeOptions(dis=0.06, max_el=6 * h0, g=0.15))
            D = Domain([n])
            m = generate(D, build_size(D), itmax=iterations, qual_tol=1.0)
            s = time.perf_counter() - t0
        if first is None:
            first = m
            continue
        out.append({"cores": c, "seconds": s, "nodes": m.n_nodes, "same": bool(np.array_equal(m.xy, first.xy) and np.array_equal(m.tri, first.tri))})
    return out
