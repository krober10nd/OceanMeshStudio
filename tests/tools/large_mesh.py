"""A large synthetic mesh for performance work: about 5 million nodes by default.

    python tests/tools/large_mesh.py large.14 [--refine 2] [--h0 440] [--islands 600]

A ragged coast with several hundred islands is meshed with the package's own generator (about 300,000 nodes), improved,
then every element is split in four `refine` times, new nodes on a straight edge between their neighbours (each split
gives four times the nodes).  Depths deepen offshore, a few thousand nodes are moved to plant poor elements all over the
mesh, and open, mainland and island boundaries are labelled, so that editing, the walkthrough and saving have real work.

Author: Keith Roberts.
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))


def ring(rng, c, r, n):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    k = np.arange(2, 14)
    a = (rng.normal(size=(2, len(k))) / k ** 1.1) * 0.35
    s = 1 + (a[0] @ np.cos(np.outer(k, t))) + (a[1] @ np.sin(np.outer(k, t)))
    return c + r * np.clip(s, 0.3, 2.0)[:, None] * np.c_[np.cos(t) / 0.79, np.sin(t)]


def inputs(islands, seed=3):
    from oceanmeshstudio import geodata as G
    rng = np.random.default_rng(seed)
    x = np.linspace(-77.2, -71.8, 6000)
    y = 40.2 + sum(rng.normal() * 0.35 / k ** 1.05 * np.sin(k * (x + 77) * 1.2 + rng.random() * 6.3) for k in range(1, 200))
    land = [np.vstack([np.c_[x, y], [[-71.8, 43.5], [-77.2, 43.5]]])]
    for _ in range(islands):
        cx = rng.uniform(-76.9, -72.1)
        cy = np.interp(cx, x, y) - rng.gamma(1.5, 0.45) - 0.05
        if cy > 36.3:
            land.append(ring(rng, np.array([cx, cy]), rng.uniform(0.008, 0.035), 90))
    shore = G.LineLayer("coast", "", G.CRS.geographic(), land, [True] * len(land))
    return np.array([[-77, 36], [-72, 36], [-72, 42], [-77, 42.0]]), shore, x, y


def split(mesh):
    """Every element in four, attributes interpolated; the order of nodes keeps neighbours near each other."""
    from oceanmeshstudio.mesh import Mesh
    t, n = mesh.tri, mesh.n_nodes
    e = np.sort(np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1).astype(np.int64)
    key, inv = np.unique(e[:, 0] * n + e[:, 1], return_inverse=True)
    m = (n + inv).reshape(3, -1).T
    a, b = key // n, key % n
    tri = np.stack([np.c_[t[:, 0], m[:, 0], m[:, 2]], np.c_[m[:, 0], t[:, 1], m[:, 1]], np.c_[m[:, 2], m[:, 1], t[:, 2]], m], axis=1).reshape(-1, 3)
    xy = np.vstack([mesh.xy, 0.5 * (mesh.xy[a] + mesh.xy[b])])
    return Mesh(xy, tri, {"depth": np.r_[mesh.depth, 0.5 * (mesh.depth[a] + mesh.depth[b])]}, geographic=True, title=mesh.title)


def build(refine=2, h0=440.0, islands=600, max_el=6000.0, itmax=50, say=print):
    from oceanmeshstudio import Domain, Nest, SizeOptions, build_size, generate, make_bc
    from oceanmeshstudio.pipeline import improve
    t0 = time.time()
    box, shore, x, y = inputs(islands)
    D = Domain([Nest("outer", [box], [shore], h0=h0, size=SizeOptions(dis=0.05, max_el=max_el, g=0.15))])
    m = generate(D, build_size(D), itmax=itmax)
    say(f"generated: {m.n_nodes:,} nodes ({time.time() - t0:.0f} s)")
    m = improve(m).mesh
    off = np.interp(m.xy[:, 0], x, y) - m.xy[:, 1]
    m.node_attrs["depth"] = np.clip(2 + 25 * np.maximum(off, 0) ** 1.5 * 6, 1, 4000)
    m.title = "large synthetic mesh"
    for _ in range(refine):
        m = split(m)
        say(f"split: {m.n_nodes:,} nodes, {m.n_elems:,} elements ({time.time() - t0:.0f} s)")
    # poor elements all over: some inner nodes pulled 0.45 of the way to a neighbour (still valid)
    rng = np.random.default_rng(1)
    k = np.flatnonzero(~m.boundary_nodes)
    k = rng.choice(k, min(3000, len(k) // 20), replace=False)
    e = m.edges
    to = np.full(m.n_nodes, -1)
    to[e[:, 0]] = e[:, 1]
    k = k[to[k] >= 0]
    xy = m.xy.copy()
    xy[k] += 0.45 * (m.xy[to[k]] - m.xy[k])
    m = m.with_positions(xy)
    m, cnt = make_bc(m, method="depth", depth=60)
    say(f"boundaries: {cnt} ({time.time() - t0:.0f} s)")
    return m


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("out"); ap.add_argument("--refine", type=int, default=2); ap.add_argument("--h0", type=float, default=440.0)
    ap.add_argument("--islands", type=int, default=600); ap.add_argument("--max-el", type=float, default=6000.0); ap.add_argument("--itmax", type=int, default=50)
    a = ap.parse_args()
    from oceanmeshstudio.io import write_mesh
    t = time.time()
    mesh = build(a.refine, a.h0, a.islands, a.max_el, a.itmax)
    write_mesh(a.out, mesh, overwrite=True)
    print(f"wrote {a.out}: {mesh.n_nodes:,} nodes, {mesh.n_elems:,} elements, {Path(a.out).stat().st_size / 1e6:,.0f} MB, {time.time() - t:.0f} s in all")
