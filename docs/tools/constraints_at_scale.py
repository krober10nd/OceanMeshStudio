"""A mesh with very many constraints: how long each step takes, how much memory, what is kept, and how good the elements beside them are.

    python docs/tools/constraints_at_scale.py 100000 [1000000 ...] [--cores 2] [--json out.json]

The numbers are of constraint points: nodes of lines and single points together.  The domain is made up, a crinkled island in a box of 100 by 90 km, with
elements of one size everywhere.  In its western two thirds winding lines run 2.6 elements apart, as the banks and beds of channels do, and every 40 elements
a line crosses them all and shares a node with each.  In the eastern third single points lie about two elements apart.  So three in ten nodes of the mesh are
constraints, far more than in a real mesh.

Author: Keith Roberts.
"""
import argparse
import json
import os
import sys
import threading
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT)]
from scipy.spatial import cKDTree                                           # noqa: E402

from oceanmeshstudio import geodata as G                                    # noqa: E402
from oceanmeshstudio import meshgen as MG                                   # noqa: E402
from oceanmeshstudio import parallel as par                                 # noqa: E402
from oceanmeshstudio import regular as RG                                   # noqa: E402
from oceanmeshstudio.constraints import build_constraints                   # noqa: E402
from oceanmeshstudio.crs import CRS                                         # noqa: E402
from oceanmeshstudio.domain import Domain, Nest                             # noqa: E402
from oceanmeshstudio.edgefx import SizeOptions, build_size                  # noqa: E402
from oceanmeshstudio.pipeline import improve, mend_worst                    # noqa: E402

W, E, S, N = -70.6, -69.4, 39.6, 40.4
KX, KY = 111_195 * np.cos(np.radians(40)), 111_195.0                        # metres in a degree here


class Memory(threading.Thread):
    """The most memory this program and its helpers held together (Linux), in bytes."""

    def __init__(self):
        super().__init__(daemon=True)
        self.most, self.on = 0, True

    def now(self):
        tree, used = {}, {}
        for p in Path("/proc").glob("[0-9]*"):
            try:
                f = (p / "stat").read_text().rsplit(")", 1)[1].split()
                tree[int(p.name)], used[int(p.name)] = int(f[1]), sum(int(x.split()[1]) for x in (p / "smaps_rollup").read_text().splitlines() if x.startswith("Pss:")) * 1024
            except (OSError, ValueError, IndexError):
                pass
        ours = {os.getpid()}
        for _ in range(4):
            ours |= {p for p, q in tree.items() if q in ours}
        return sum(used.get(p, 0) for p in ours)

    def run(self):
        while self.on:
            self.most = max(self.most, self.now())
            time.sleep(0.5)


def domain(n):
    """(domain, single points) with about n constraint points."""
    area = (E - W) * KX * (N - S) * KY
    share = (2 / 3) / 2.6 + (1 / 3) / 4.4
    h = float(np.sqrt(0.93 * area * share / n))
    line = lambda parts, closed, name: G.LineLayer(name, "", CRS.geographic(), parts, [closed] * len(parts))
    t = np.linspace(0, 2 * np.pi, 2000, endpoint=False)
    r = 0.06 * (1 + 0.25 * np.sin(5 * t) + 0.05 * np.sin(37 * t))
    isle = np.c_[-69.95 + r * np.cos(t), 40 + r * np.sin(t)]
    middle = W + (E - W) * 2 / 3
    x = np.arange(W + 2 * h / KX, middle, 2 * h / KX)
    wave = lambda x: 0.004 * np.sin(90 * x) + 0.002 * np.sin(230 * x + 1)
    along = [np.c_[x, y + wave(x)] for y in np.arange(S + 0.008, N - 0.008, 2.6 * h / KY)]
    y = np.arange(S + 0.004, N - 0.004, 2 * h / KY)
    across = [np.c_[np.full(len(y), v), y] for v in np.arange(W + 20 * h / KX, middle, 40 * h / KX)]
    rng = np.random.default_rng(1)
    d = 2.1 * h
    gx, gy = np.meshgrid(np.arange(middle + 3 * h / KX, E - 3 * h / KX, d / KX), np.arange(S + 3 * h / KY, N - 3 * h / KY, d / KY))
    one = np.c_[gx.ravel(), gy.ravel()] + rng.uniform(-0.25, 0.25, (gx.size, 2)) * h / [KX, KY]
    D = Domain([Nest("bay", [np.array([[W, S], [E, S], [E, N], [W, N]])], [line([isle], True, "island")], h0=h,
                     size=SizeOptions(dis=0.15, max_el=h), constraints=[line(along + across, False, "lines")])])
    p = D.from_lonlat(one)
    return D, one[D.sdf(p) < -1.5 * h], h


def run(n, say=print):
    mem, took, t = Memory(), {}, time.perf_counter()
    mem.start()

    def step(name):
        nonlocal t
        took[name] = time.perf_counter() - t
        t = time.perf_counter()
        say(f"  {name}: {took[name]:.1f} s, {mem.most / 1e9:.2f} GB so far", flush=True)
    D, one, h = domain(n)
    size = build_size(D)
    step("domain and sizes")
    cs = build_constraints(D, size)
    step("constraint lines to nodes")
    said, began, laid = [], time.perf_counter(), []

    def tell(i, k, s):
        said.append(s)
        if "laid in rows" in s:
            laid.append(time.perf_counter() - began)
    m = MG.generate(D, size, constraints=cs, pfix=one, progress=tell)
    step("mesh")
    took["of it, rows"] = laid[0] if laid else float("nan")
    m, _ = RG.finish(m, D, size, short=RG.SHORT)
    step("evening out")
    m = mend_worst(m)
    step("worst elements")
    m = improve(m).mesh
    step("cleaning")
    mem.on = False
    P = D.from_lonlat(m.xy)
    want = np.vstack([cs.points, D.from_lonlat(one)])
    there = cKDTree(P).query(want)[0] < 1e-3 * h
    q = np.abs(MG._quality(P, m.tri))
    near = m.fixed[m.tri].any(axis=1)
    a = P[m.tri]
    L = np.stack([np.hypot(*(a[:, (i + 1) % 3] - a[:, (i + 2) % 3]).T) for i in range(3)], 1)
    c = np.stack([(L[:, (i + 1) % 3] ** 2 + L[:, (i + 2) % 3] ** 2 - L[:, i] ** 2) / (2 * L[:, (i + 1) % 3] * L[:, (i + 2) % 3]) for i in range(3)], 1)
    angle = np.degrees(np.arccos(np.clip(c.max(axis=1), -1, 1)))
    return dict(asked=n, h=h, lines=int(cs.stats["chains_in"]), line_nodes=int(len(cs.points)), edges=int(len(cs.segs)), singles=int(len(one)), constraints=int(len(want)),
                length_kept=cs.stats["length_kept"] / cs.stats["length"], nodes=int(m.n_nodes), elements=int(m.n_elems), nodes_kept=float(there.mean()),
                edges_kept=float(m.constraint_edges_present().mean()), flips=[s for s in said if "already edges" in s], quality=float(q.mean()), worst=float(np.percentile(q[near], 1)),
                least=float(q.min()), smallest_angle=float(angle.min()), sharp=int((angle < 30).sum()), sharp_beside=int(((angle < 30) & near).sum()), memory=mem.most, cores=par.cores(), seconds={k: round(v, 1) for k, v in took.items()},
                total=sum(v for k, v in took.items() if k != "of it, rows"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("number", type=int, nargs="+")
    ap.add_argument("--cores", type=int)
    ap.add_argument("--json")
    a = ap.parse_args()
    if a.cores:
        par.set_cores(a.cores)
    out = []
    for n in a.number:
        print(f"{n:,} constraint points", flush=True)
        out.append(run(n))
        print(json.dumps(out[-1]), flush=True)
        if a.json:
            Path(a.json).write_text(json.dumps(out, indent=1))
