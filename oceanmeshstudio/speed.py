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

from .debuglog import cache_dir

# seconds per node on the reference computer (2 cores): one iteration, the last steps, cleaning; and its trial
REF = {"iteration": 4.2e-6, "final": 2.0e-5, "clean": 7.0e-5}
REF_TRIAL_S = 1.0
KEEP = 12
MIN_NODES = 2000                    # smaller runs say little about large ones

_trial = None


def _file():
    return cache_dir() / "generation_speed.json"


def _runs():
    try:
        r = json.loads(_file().read_text())
        return [x for x in r if isinstance(x, dict) and x.get("nodes", 0) >= MIN_NODES][-KEEP:]
    except (OSError, ValueError):
        return []


def record(nodes, iterations, iter_s, final_s, clean_s=None):
    """Remember a run: its nodes, its iterations and the seconds spent iterating, finishing and cleaning (None: not
    cleaned).  Never fails."""
    if nodes < MIN_NODES or iterations < 3:
        return
    try:
        runs = _runs() + [{"nodes": int(nodes), "iteration": iter_s / nodes / iterations, "final": final_s / nodes,
                           "clean": None if clean_s is None else clean_s / nodes, "when": time.strftime("%Y-%m-%d %H:%M")}]
        f = _file()
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(runs[-KEEP:]))
    except OSError:
        pass


def trial():
    """Seconds this computer takes for a fixed piece of the work (once per session)."""
    global _trial
    if _trial is None:
        from .delaunay import KeptDelaunay
        rng = np.random.default_rng(0)
        p = rng.random((40_000, 2))
        t = time.perf_counter()
        T = KeptDelaunay(p)
        for _ in range(3):
            p = p + 2e-4 * rng.standard_normal(p.shape)
            T.update(p)
        _trial = time.perf_counter() - t
    return _trial


def rates(nodes=None):
    """({iteration, final, clean} in seconds per node, whether they come from earlier runs here).  Runs of a similar
    size count most: the three nearest in size are used."""
    runs = _runs()
    if runs:
        if nodes:
            runs = sorted(runs, key=lambda r: abs(np.log(r["nodes"] / nodes)))[:3]
        k = min(2.0, trial() / REF_TRIAL_S) if not any(r.get("clean") for r in runs) else 1.0
        clean = [r["clean"] for r in runs if r.get("clean")]
        return {"iteration": float(np.median([r["iteration"] for r in runs])), "final": float(np.median([r["final"] for r in runs])),
                "clean": float(np.median(clean)) if clean else REF["clean"] * k}, True
    k = trial() / REF_TRIAL_S
    return {n: v * k for n, v in REF.items()}, False


def estimate(nodes, iterations, clean=True):
    """{low, high, seconds, known}: how long generating about `nodes` nodes takes if every iteration is used.  The
    range is wider when nothing has been generated on this computer yet."""
    r, known = rates(nodes)
    s = nodes * (iterations * r["iteration"] + r["final"] + (r["clean"] if clean else 0.0)) + 0.5
    lo, hi = (0.8, 1.25) if known else (0.6, 1.7)
    return {"low": lo * s, "high": hi * s, "seconds": s, "known": known}
