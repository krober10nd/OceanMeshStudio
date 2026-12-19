"""Synthetic coastal test meshes (for tests, demonstrations and timing).

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import Delaunay

from .mesh import Mesh


def _coast(x):
    return 0.75 + 0.06 * np.sin(9 * x) + 0.03 * np.sin(23 * x + 1)


def _inside(x, y):
    land = y > _coast(x)
    isl1 = (x - 0.35) ** 2 + (y - 0.5) ** 2 < 0.045 ** 2
    isl2 = ((x - 0.7) / 0.08) ** 2 + ((y - 0.42) / 0.03) ** 2 < 1
    chan = (np.abs(x - 0.55) < 0.012) & (y > _coast(x) - 0.01) & (y < 0.95)
    return (~land | chan) & ~isl1 & ~isl2 & (x > 0) & (x < 1) & (y > 0)


def _sample_curve(xy, hfun, scale):
    """Resample a dense polyline with spacing scale * hfun."""
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
    h = scale * hfun(xy[:, 0], xy[:, 1])
    s = np.r_[0, np.cumsum(np.diff(d) / (0.5 * (h[1:] + h[:-1])))]
    k = max(int(round(s[-1])), 2)
    st = np.linspace(0, s[-1], k + 1)
    return np.c_[np.interp(st, s, xy[:, 0]), np.interp(st, s, xy[:, 1])]


def coastal_mesh(n_target=20000, seed=0, lon0=-75.5, lat0=38.5, extent_deg=1.0, defects=True, geographic=True,
                 iterations=30):
    """A bay with a wavy coastline, two islands and a narrow channel, graded from coarse offshore to fine
    near shore and relaxed (distmesh-style springs) to the quality of a generated coastal mesh.

    Depth increases offshore (positive down).  With defects=True a sample of the usual problems is planted:
    high and low valence nodes, an empty one-element hole, slivers and abrupt size jumps.
    """
    rng = np.random.default_rng(seed)
    base = 1.0
    def hfun(x, y):
        d = np.abs(y - _coast(x))
        return base * (1.0 + 12.0 * np.clip(d / 0.6, 0, 1))
    # scale so that roughly n_target nodes result: integrate 1/h^2 over the domain by Monte Carlo
    c = rng.uniform(0, 1, (200000, 2)); c = c[_inside(c[:, 0], c[:, 1])]
    frac = len(c) / 200000
    dens = np.mean(1.0 / hfun(c[:, 0], c[:, 1]) ** 2) * frac
    scale = math.sqrt(dens / n_target * 2 / math.sqrt(3))
    h = lambda x, y: scale * hfun(x, y)
    # fixed boundary points
    xs = np.linspace(0, 1, 4000)
    th = np.linspace(0, 2 * np.pi, 2000)
    curves = [np.c_[xs, _coast(xs)], np.c_[xs, np.zeros_like(xs)],
              np.c_[np.zeros(500), np.linspace(0, _coast(0.0), 500)], np.c_[np.ones(500), np.linspace(0, _coast(1.0), 500)],
              np.c_[0.35 + 0.045 * np.cos(th), 0.5 + 0.045 * np.sin(th)],
              np.c_[0.7 + 0.08 * np.cos(th), 0.42 + 0.03 * np.sin(th)]]
    yc = np.linspace(_coast(0.538), 0.95, 300)
    curves += [np.c_[np.full(300, 0.538), yc], np.c_[np.full(300, 0.562), yc], np.c_[np.linspace(0.538, 0.562, 30), np.full(30, 0.95)]]
    fixed = np.vstack([_sample_curve(cv, hfun, scale) for cv in curves])
    # drop coast points inside the channel mouth, and duplicates
    fixed = fixed[~((np.abs(fixed[:, 0] - 0.55) < 0.0115) & (np.abs(fixed[:, 1] - _coast(fixed[:, 0])) < 1e-9))]
    fixed = np.unique(np.round(fixed, 9), axis=0)
    # interior points by rejection sampling, density ~ 1 / h^2
    pts, need = [], int(n_target * 1.05) - len(fixed)
    hmin = scale * base
    while need > 0:
        c = rng.uniform(0, 1, (need * 8, 2))
        c = c[_inside(c[:, 0], c[:, 1])]
        c = c[rng.uniform(0, 1, len(c)) < (hmin / h(c[:, 0], c[:, 1])) ** 2]
        pts.append(c[:need]); need -= len(c[:need])
    p = np.vstack([fixed] + pts)
    nf = len(fixed)
    # distmesh-style relaxation of the free points
    for it in range(iterations):
        tri = Delaunay(p).simplices
        cen = p[tri].mean(axis=1)
        tri = tri[_inside(cen[:, 0], cen[:, 1])]
        bars = np.unique(np.sort(np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
        v = p[bars[:, 0]] - p[bars[:, 1]]
        L = np.hypot(v[:, 0], v[:, 1])
        mid = p[bars].mean(axis=1)
        hb = h(mid[:, 0], mid[:, 1])
        L0 = hb * 1.2 * np.sqrt((L ** 2).sum() / (hb ** 2).sum())
        F = np.maximum(L0 - L, 0)
        Fv = (F / np.maximum(L, 1e-12))[:, None] * v
        move = np.zeros_like(p)
        np.add.at(move, bars[:, 0], Fv)
        np.add.at(move, bars[:, 1], -Fv)
        move[:nf] = 0
        pn = p + 0.2 * move
        out = ~_inside(pn[:, 0], pn[:, 1])
        pn[out] = p[out]
        p = pn
    tri = Delaunay(p).simplices
    cen = p[tri].mean(axis=1)
    tri = tri[_inside(cen[:, 0], cen[:, 1])]
    used = np.zeros(len(p), bool); used[tri.ravel()] = True
    ren = np.cumsum(used) - 1
    p, tri = p[used], ren[tri]
    a = p[tri]
    ar = (a[:, 1, 0] - a[:, 0, 0]) * (a[:, 2, 1] - a[:, 0, 1]) - (a[:, 1, 1] - a[:, 0, 1]) * (a[:, 2, 0] - a[:, 0, 0])
    tri[ar < 0] = tri[ar < 0][:, [0, 2, 1]]
    depth = 1.0 + 60.0 * np.clip(_coast(p[:, 0]) - p[:, 1], 0, None) ** 1.3 + rng.normal(0, 0.1, len(p))
    mesh = Mesh(p, tri, {"depth": depth}, {}, [], geographic=False)
    from .operators import delete_dangling, keep_largest_piece, make_traversable
    mesh = keep_largest_piece(make_traversable(delete_dangling(mesh).mesh).mesh).mesh
    if defects:
        mesh = plant_defects(mesh, rng)
    if geographic:
        kx = extent_deg / np.cos(np.radians(lat0))
        xy = np.c_[lon0 + (mesh.xy[:, 0] - 0.5) * kx, lat0 + (mesh.xy[:, 1] - 0.5) * extent_deg]
        mesh = Mesh(xy, mesh.tri, mesh.node_attrs, mesh.elem_attrs, [], geographic=True, title="synthetic bay")
    return mesh


def refine_uniform(mesh: Mesh, times=1):
    """Split every element into four (edge midpoints); quality is unchanged, node count grows about 4x."""
    for _ in range(times):
        e = mesh.edges
        n = mesh.n_nodes
        mid = mesh.xy[e].mean(axis=1)
        attrs = {k: np.r_[v, v[e].mean(axis=1)] for k, v in mesh.node_attrs.items() if v.dtype.kind == "f"}
        ee = mesh.elem_edge + n                       # midpoint node opposite each vertex
        t = mesh.tri
        a, b, c = t[:, 0], t[:, 1], t[:, 2]
        ma, mb, mc = ee[:, 0], ee[:, 1], ee[:, 2]     # ma is on edge b-c, mb on c-a, mc on a-b
        tri = np.vstack([np.c_[a, mc, mb], np.c_[mc, b, ma], np.c_[mb, ma, c], np.c_[ma, mb, mc]])
        mesh = Mesh(np.vstack([mesh.xy, mid]), tri, attrs, {}, [], geographic=mesh.geographic, title=mesh.title)
    return mesh


def plant_defects(mesh: Mesh, rng, n_high=12, n_jitter=40):
    """Plant typical defects in a planar mesh."""
    from .operators import _ordered_ring   # local import to avoid a cycle
    xy, tri = mesh.xy.copy(), mesh.tri.copy()
    lock = mesh.boundary_nodes
    # 1) high valence: collapse edges onto a node (merge a neighbour into it) a few times
    cand = rng.permutation(np.flatnonzero(~lock & (mesh.valence == 6)))
    done = np.zeros(len(xy), bool)
    k = 0
    for v in cand:
        if k >= n_high:
            break
        ring = _ordered_ring(mesh, v)
        if ring is None or done[ring].any() or done[v] or lock[ring].any():
            continue
        u = ring[0]
        if mesh.valence[u] != 6:
            continue
        # merge u into v: elements with both die, others re-point
        has_u = (tri == u).any(1)
        has_v = (tri == v).any(1)
        new = tri.copy(); new[new == u] = v
        drop = has_u & has_v
        t2 = new[~drop]
        a = xy[t2]
        ar = (a[:, 1, 0] - a[:, 0, 0]) * (a[:, 2, 1] - a[:, 0, 1]) - (a[:, 1, 1] - a[:, 0, 1]) * (a[:, 2, 0] - a[:, 0, 0])
        if (ar <= 0).any():
            continue
        tri = t2
        done[ring] = True; done[v] = True
        k += 1
        mesh = Mesh(xy, tri, {kk: vv for kk, vv in mesh.node_attrs.items()}, {}, [], geographic=False).compact()
        xy, tri, lock = mesh.xy.copy(), mesh.tri.copy(), mesh.boundary_nodes
        done = np.zeros(len(xy), bool)
    # 2) jitter some interior nodes to make slivers and size jumps (keeping elements valid)
    m2 = Mesh(xy, tri, mesh.node_attrs, {}, [], geographic=False)
    cand = rng.permutation(np.flatnonzero(~m2.boundary_nodes))[:n_jitter]
    for v in cand:
        ptr, el = m2.node_elems
        es = el[ptr[v]:ptr[v + 1]]
        for f in (0.7, 0.5, 0.3):
            ring = np.unique(tri[es])
            target = xy[ring[ring != v]][rng.integers(0, len(ring) - 1)]
            old = xy[v].copy()
            xy[v] = old + f * (target - old)
            a = xy[tri[es]]
            ar = (a[:, 1, 0] - a[:, 0, 0]) * (a[:, 2, 1] - a[:, 0, 1]) - (a[:, 1, 1] - a[:, 0, 1]) * (a[:, 2, 0] - a[:, 0, 0])
            if (ar > 0).all():
                break
            xy[v] = old
    m3 = Mesh(xy, tri, mesh.node_attrs, {}, [], geographic=False)
    # 3) an empty one-element hole and a low-valence (3) node: remove one interior element, split another
    inner = np.flatnonzero(~m3.boundary_nodes[tri].any(1))
    hole = inner[len(inner) // 3]
    split = inner[2 * len(inner) // 3]
    a, b, c = tri[split]
    newnode = len(xy)
    xy = np.vstack([xy, xy[[a, b, c]].mean(0)])
    attrs = {kk: np.r_[vv, vv[[a, b, c]].mean(0)] for kk, vv in m3.node_attrs.items()}
    tri = np.vstack([np.delete(tri, [hole, split], axis=0), [[a, b, newnode], [b, c, newnode], [c, a, newnode]]])
    return Mesh(xy, tri, attrs, {}, [], geographic=False)
