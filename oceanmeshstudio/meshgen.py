"""Mesh generation (OceanMesh2D meshgen / oceanmesh generate_mesh), DistMesh force balance with the paper's
modifications, made fast with numpy and scipy only:

* the signed distance comes from each nest's grid (one bilinear lookup), with exact distances only in a
  thin band at the boundary (Domain.sdf), instead of a k-d tree search and a point-in-polygon test for every
  point on every iteration;
* forces are summed with bincount, and the bars of a triangulation come from its neighbour table, with no
  sorting;
* every 10 iterations bars longer than twice their target are split and bars shorter than half are
  collapsed, and the loop stops early once quality settles (mean - 3 std >= qual_tol, as in the paper);
* fixed points: constraint lines (resampled at the local size), weir sides and any given points stay put.

    from oceanmeshstudio.domain import Nest, Domain
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    D = Domain([Nest("outer", outline=[ring], shorelines=[shore], h0=1000, size=SizeOptions(dis=0.15, max_el=2e4)),
                Nest("bay", outline=[bay_ring], shorelines=[shore_fine], h0=100, size=SizeOptions(fs=3))])
    S = build_size(D)
    mesh = generate(D, S, itmax=100)

Author: Keith Roberts.
"""
from __future__ import annotations

import math
import time

import numpy as np
from scipy.spatial import Delaunay

from .delaunay import KeptDelaunay, inverted, triangulate
from . import parallel as par

from .mesh import Mesh
from .cancel import check as _stop_check
from .cancel import finish_requested as _finish_requested
from . import progress as _progress


def _quality(p, t):
    def some(s):
        a = p.take(t[s], axis=0)
        l2 = ((a[:, 1] - a[:, 0]) ** 2).sum(1) + ((a[:, 2] - a[:, 1]) ** 2).sum(1) + ((a[:, 0] - a[:, 2]) ** 2).sum(1)
        ar = (a[:, 1, 0] - a[:, 0, 0]) * (a[:, 2, 1] - a[:, 0, 1]) - (a[:, 1, 1] - a[:, 0, 1]) * (a[:, 2, 0] - a[:, 0, 0])
        return 2 * math.sqrt(3) * ar / np.maximum(l2, 1e-300)
    return par.rows(some, len(t))


def _bars(tri, keep):
    """Unique edges of the kept triangles of a scipy Delaunay object, from its neighbour table."""
    t = tri.simplices
    nb = tri.neighbors
    out = []
    kept_idx = np.flatnonzero(keep)
    for k in range(3):
        a, b = t[kept_idx, (k + 1) % 3], t[kept_idx, (k + 2) % 3]
        n = nb[kept_idx, k]
        take = (n < 0) | ~keep[np.maximum(n, 0)] | (n > kept_idx)
        out.append(np.c_[a[take], b[take]])
    return np.vstack(out)


def _morton_order(P):
    """Order points along a Z-curve: nearby points end up nearby in memory, which speeds up the Delaunay
    triangulation and every gather and scatter."""
    lo, hi = P.min(axis=0), P.max(axis=0)
    q = ((P - lo) / np.maximum(hi - lo, 1e-300) * 65535).astype(np.uint64)

    def spread(v):
        v = (v | (v << np.uint64(8))) & np.uint64(0x00FF00FF)
        v = (v | (v << np.uint64(4))) & np.uint64(0x0F0F0F0F)
        v = (v | (v << np.uint64(2))) & np.uint64(0x33333333)
        v = (v | (v << np.uint64(1))) & np.uint64(0x55555555)
        return v
    return np.argsort(spread(q[:, 0]) | (spread(q[:, 1]) << np.uint64(1)), kind="stable")


def _lattice_points(G, H, own, rng, tile=16):
    """Initial points as DistMesh: an equilateral (hexagonal) lattice kept with probability (s / h)^2, where
    s is the lattice spacing.  The spacing is set per tile of tile x tile grid cells to the smallest size in
    the tile (rounded down to a power of sqrt 2), so fine and coarse regions both start close to their size
    and far fewer iterations are needed than from random points.  H: sizes on the grid (projected metres)."""
    ny, nx = H.shape
    ty, tx = -(-ny // tile), -(-nx // tile)
    Hp = np.full((ty * tile, tx * tile), np.inf)
    Hp[:ny, :nx] = np.where(own, H, np.inf)
    hmin = Hp.reshape(ty, tile, tx, tile).min(axis=(1, 3))
    tsize = tile * G.dx
    ok = np.isfinite(hmin)
    lev = np.full(hmin.shape, -1)
    base = float(np.nanmin(np.where(ok, hmin, np.nan))) if ok.any() else 1.0
    lev[ok] = np.floor(2 * np.log2(hmin[ok] / base)).astype(int)        # spacing base * sqrt2 ** lev
    out = []
    for L in np.unique(lev[ok]):
        s = min(base * math.sqrt(2) ** L, tsize)
        # template: a hexagonal lattice covering one tile, anchored to the global lattice through the tile origin
        dy = s * math.sqrt(3) / 2
        ny_t = int(math.ceil(tsize / dy)) + 1
        nx_t = int(math.ceil(tsize / s)) + 1
        jj, ii = np.meshgrid(np.arange(nx_t), np.arange(ny_t))
        tpl = np.c_[(jj + 0.5 * (ii % 2)).ravel() * s, ii.ravel() * dy]
        tpl = tpl[(tpl[:, 0] < tsize) & (tpl[:, 1] < tsize)]
        ti, tj = np.nonzero(lev == L)
        org = np.c_[G.x0 - 0.5 * G.dx + tj * tsize, G.y0 - 0.5 * G.dx + ti * tsize]
        P = (org[:, None, :] + tpl[None, :, :]).reshape(-1, 2)
        P += rng.uniform(-0.1, 0.1, P.shape) * s          # a little jitter breaks the perfect symmetry
        fx = np.rint((P[:, 0] - G.x0) / G.dx).astype(np.int64)
        fy = np.rint((P[:, 1] - G.y0) / G.dx).astype(np.int64)
        inb = (fx >= 0) & (fy >= 0) & (fx < nx) & (fy < ny)
        P, fx, fy = P[inb], fx[inb], fy[inb]
        ins = own[fy, fx]
        P, fx, fy = P[ins], fx[ins], fy[ins]
        h = G.interp(H, P)
        keep = rng.random(len(P)) < np.minimum(1.0, 0.85 * (s / h) ** 2)     # DistMesh settles at about 15 % fewer points than nominal
        out.append(P[keep])
    return np.vstack(out) if out else np.zeros((0, 2))


def resample_by_size(line, size, h_floor):
    """Points along a polyline (projected) spaced by the local mesh size."""
    if len(line) < 2:
        return line
    seg = np.hypot(*np.diff(line, axis=0).T)
    s = np.r_[0, np.cumsum(seg)]
    fine = np.linspace(0, s[-1], max(2, int(s[-1] / (0.25 * h_floor)) + 2))
    P = np.c_[np.interp(fine, s, line[:, 0]), np.interp(fine, s, line[:, 1])]
    h = np.maximum(size(P), h_floor)
    dens = np.r_[0, np.cumsum(0.5 * (1 / h[1:] + 1 / h[:-1]) * np.diff(fine))]
    n = max(1, int(round(dens[-1])))
    target = np.linspace(0, dens[-1], n + 1)
    st = np.interp(target, dens, fine)
    return np.c_[np.interp(st, s, line[:, 0]), np.interp(st, s, line[:, 1])]


def _clear_of_weirs(P, seg, weirs):
    """Constraint segments that do not cross a weir, and how many did (the nodes stay)."""
    from .weirs import _seg_cross
    bad = np.zeros(len(seg), bool)
    for w in weirs:
        r = w.ring
        _, j, _ = _seg_cross(r, np.roll(r, -1, axis=0), P[seg[:, 0]], P[seg[:, 1]])
        bad[j] = True
    return seg[~bad], int(bad.sum())


def weir_report(mesh, domain, weirs=None):
    """For each weir: how many of its outline's edges are element edges, of how many, and the elements inside it."""
    from scipy.spatial import cKDTree
    from .domain import inpoly, ring_edges
    weirs = [w for w in domain.all_weirs() if w.ok] if weirs is None else weirs
    P = domain.from_lonlat(mesh.xy)
    tree, cen = cKDTree(P), P[mesh.tri].mean(axis=1)
    n = mesh.n_nodes
    e = np.sort(mesh.edges, axis=1).astype(np.int64)
    keys = np.sort(e[:, 0] * n + e[:, 1])
    out = []
    for w in weirs:
        d, i = tree.query(w.ring)
        s = np.sort(i[w.segments()], axis=1)
        k = s[:, 0] * n + s[:, 1]
        at = np.minimum(np.searchsorted(keys, k), len(keys) - 1)
        ok = (keys[at] == k) & (d[w.segments()] < 1e-3 * w.width + 1e-6).all(1)
        out.append({"faces": int(ok.sum()), "of": len(s), "inside": int(inpoly(cen, ring_edges([w.ring])).sum())})
    return out


def first_points(domain, size, rng, init="random", max_nodes=8_000_000):
    """Points to start from: Poisson numbers per grid cell of each nest's own region, or a lattice fitted to the sizes."""
    pts = []
    for k, (Dk, N) in enumerate(zip(domain.data, size.nests)):
        G = Dk.grid
        own = Dk.region & Dk.mask
        if k + 1 < len(domain.data):
            P = G.points()
            own &= ~(domain.nest_of(P).reshape(G.shape) > k)
        Hp = N.H * G.scale_factor()
        if init == "lattice":
            q = _lattice_points(G, Hp.astype(float), own, rng)
            if len(q) + sum(len(x) for x in pts) > max_nodes:
                raise ValueError(f"more than {max_nodes:,} nodes would be generated; raise h0 or max_el")
            pts.append(q)
            continue
        lam = G.dx ** 2 / (Hp.astype(float) ** 2 * math.sqrt(3) / 2)
        lam = np.where(own, lam, 0)
        counts = rng.poisson(lam.ravel())
        total = int(counts.sum())
        if total + sum(len(q) for q in pts) > max_nodes:
            raise ValueError(f"more than {max_nodes:,} nodes would be generated; raise h0 or max_el")
        cell = np.repeat(np.arange(counts.size), counts)
        ii, jj = np.divmod(cell, G.nx)
        pts.append(np.c_[G.x0 + (jj + rng.random(total) - 0.5) * G.dx, G.y0 + (ii + rng.random(total) - 0.5) * G.dx])
    return np.vstack(pts)


def generate(domain, size, itmax=100, seed=0, max_nodes=8_000_000, pfix=None, qual_tol=0.85, progress=None,
             clean=True, density_control=True, kept_mode=True, constraints=None, collar=0.5, init="random", step=0.2,
             on_iteration=None):
    """Generate a mesh of `domain` (Domain) with sizes `size` (SizeField).  pfix: extra fixed points
    (lon/lat).  Returns a geographic Mesh with depth 0 and, where the nests define them, weir pairs
    (mesh.node_attrs['_fixed_tag'] marks fixed points).  on_iteration(iteration, nodes, elements, mean quality,
    mean minus 3 standard deviations) is called after every iteration.  cancel.request_finish() ends the run
    after the iteration in hand: the mesh made so far is triangulated, its constraint edges recovered, and returned."""
    t0 = time.time()
    rng = np.random.default_rng(seed)
    say = progress or (lambda *a: None)
    h0 = size.h0
    # ---- fixed points: high-fidelity constraints (resampled by the size function and cleaned), weirs, then
    # the user's points; constraint segments are recovered as edges after the last triangulation
    from .constraints import build_constraints, recover_edges
    cs = constraints if constraints is not None else build_constraints(domain, size, collar=collar)
    fixed, tags, orders = [], [], []
    weir_count = 0
    if len(cs.points):
        fixed.append(cs.points)
        tags.append(np.full(len(cs.points), -1))
        orders.append(np.arange(len(cs.points)))
        st = cs.stats
        say(0, 0, f"constraints: {st['chains_in']:,} lines and polygons resampled to {st['points_in']:,} points; kept "
                  f"{st['points']:,} points and {st['segments']:,} segments in {st['chains']:,} chains"
                  + (f"; dropped {st['near_boundary']:,} near the boundary, {st['conflicts']:,} in conflicts, {st['short']:,} in short pieces"
                     if st['near_boundary'] or st['conflicts'] or st['short'] else ""))
    cseg = cs.segs.copy() if len(cs.points) else np.zeros((0, 2), np.int64)
    weirs = [w for w in domain.all_weirs() if w.ok]
    weir_count = len(weirs)
    n_faces = 0
    if weirs:
        # both faces and the tips of every weir: fixed points joined by edges the mesh must keep
        base = sum(len(f) for f in fixed)
        if len(cseg):
            cseg, cut = _clear_of_weirs(cs.points, cseg, weirs)
            if cut:
                say(0, 0, f"warning: {cut:,} constraint segment{'s' if cut != 1 else ''} crossing a weir left out")
        for i, w in enumerate(weirs):
            n = len(w.front)
            fixed.append(w.ring)
            tags.append(np.r_[-3, np.full(n, 1000 + 2 * i), -3, np.full(n, 1001 + 2 * i)])
            orders.append(np.r_[0, np.arange(n), 0, np.arange(n)[::-1]])
            cseg = np.vstack([cseg, base + w.segments()])
            base += 2 * n + 2
            n_faces += 2 * n + 2
    if pfix is not None and len(pfix):
        P = domain.from_lonlat(np.asarray(pfix, float))
        fixed.append(P)
        tags.append(np.full(len(P), -1))
        orders.append(np.arange(len(P)))
    pf = np.vstack(fixed) if fixed else np.zeros((0, 2))
    ptag = np.concatenate(tags) if tags else np.zeros(0, int)
    pord = np.concatenate(orders) if orders else np.zeros(0, int)
    if len(pf):
        keep = domain.sdf(pf) <= 1e-3 * h0
        keep |= (ptag >= 1000) | (ptag == -3)
        if len(cseg):
            remap = np.cumsum(keep) - 1
            ok = keep[cseg[:, 0]] & keep[cseg[:, 1]]
            cseg = remap[cseg[ok]]
        pf, ptag, pord = pf[keep], ptag[keep], pord[keep]
    nfix = len(pf)
    # ---- initial points
    pts = [domain.first_points(size, rng, init, max_nodes) if hasattr(domain, "first_points") else first_points(domain, size, rng, init, max_nodes)]
    p = np.vstack([pf] + pts)
    geps = 1e-3 * h0
    d0 = domain.sdf(p[nfix:])
    p = np.vstack([pf, p[nfix:][d0 < -geps]])
    # drop free points that sit on top of fixed points
    if nfix:
        from scipy.spatial import cKDTree
        dd, _ = cKDTree(pf).query(p[nfix:], workers=par.workers(len(p)))
        p = np.vstack([pf, p[nfix:][dd > 0.5 * np.maximum(size(p[nfix:]), h0)]])
    p = np.vstack([p[:nfix], p[nfix:][_morton_order(p[nfix:])]])
    say(0, len(p), f"{len(p):,} initial points ({nfix:,} fixed)")
    Fscale, deltat, ttol, dptol = 1.2, float(step), 0.1, 0.001
    pold = np.full_like(p, np.inf)
    T = None
    tri = keep = bars = None
    history = []
    retri = 0
    held = 0
    rebuilds = flips = 0
    dp = None
    for it in range(1, itmax + 1):
        _stop_check()
        if T is None or len(T.tri) == 0 or T.n != len(p):
            if T is not None:
                rebuilds += T.rebuilds
                flips += T.flips
            T = KeptDelaunay(p)
            pold = p.copy()
            tri = None
        elif kept_mode or np.max(np.hypot(*(p - pold).T) / np.maximum(size(p), h0)) > ttol:
            T.update(p, checked=kept_mode and getattr(T, "valid", True))
            T.valid = True
            pold = p.copy()
            tri = None
        if tri is None:
            tri = T
            # inside test at the centroids; a triangle whose vertices are all farther inside than its longest
            # edge cannot reach outside, so only the others need the signed distance
            if dp is None or len(dp) != len(p):
                dp = domain.sdf(p)
            tv = T.tri

            def reach(s):
                a = p.take(tv[s], axis=0)
                return np.maximum.reduce([((a[:, i] - a[:, (i + 1) % 3]) ** 2).sum(1) for i in range(3)]), dp.take(tv[s]).max(axis=1)
            e2, dmax = par.rows(reach, len(tv))
            need = dmax > -np.sqrt(e2)
            same = getattr(T, "touched", None) is not None and keep is not None and len(keep) == len(tv)
            if same:
                # unchanged triangles away from the boundary keep their answer: only triangles changed by flips,
                # outside last time, or with a vertex at the boundary are tested again
                need &= T.touched | ~keep | (dmax > -0.25 * np.sqrt(e2))
                knew = keep.copy()
            else:
                knew = np.ones(len(tv), bool)
            need = np.flatnonzero(need)
            if len(need):
                knew[need] = domain.sdf(par.rows(lambda s: p.take(tv[need[s]], axis=0).mean(axis=1), len(need))) < -geps
            keep = knew
            T.touched = np.zeros(len(tv), bool)
            bars = T.bars(keep)
            retri += 1
        hp_all = size(p)                               # once per point; bars take the mean of their ends

        def along(s):
            i, j = bars[s, 0], bars[s, 1]
            v = p.take(i, axis=0) - p.take(j, axis=0)
            return v, np.hypot(v[:, 0], v[:, 1]), 0.5 * (hp_all.take(i) + hp_all.take(j))
        v, L, hb = par.rows(along, len(bars))
        L0 = hb * Fscale * math.sqrt(np.sum(L ** 2) / np.sum(hb ** 2))
        # density control every 10 iterations (not near the end)
        if density_control and it % 10 == 0 and it < itmax - 5 and kept_mode and T is not None and T.n == len(p):
            # the same density control, done on the kept triangulation (merges and edge splits, then flips)
            n_before = len(p)
            short = np.flatnonzero(L < 0.5 * hb)
            longb = np.flatnonzero(L > 2.0 * hb)
            if len(short) or len(longb):
                a0, b0 = bars[short, 0], bars[short, 1]
                vv = np.where(a0 >= nfix, a0, b0)
                ww = np.where(a0 >= nfix, b0, a0)
                p = T.collapse(p, vv, ww, protect=nfix)
                ed = T.bars(np.ones(len(T.tri), bool))
                Le = np.hypot(*(p[ed[:, 0]] - p[ed[:, 1]]).T)
                mid = 0.5 * (p[ed[:, 0]] + p[ed[:, 1]])
                lg = np.flatnonzero((Le > 2.0 * size(mid)) & (domain.sdf(mid) < -geps))
                p = T.split(p, ed[lg, 0], ed[lg, 1])
                perm = np.r_[np.arange(nfix), nfix + _morton_order(p[nfix:])]
                p = p[perm]
                T.renumber(perm)
                T.update(p, checked=True)
                T.valid = True
                pold = p.copy()
                tri = None
                say(it, len(p), f"iteration {it}: short bars merged and long bars split in place "
                                f"({n_before:,} -> {len(p):,} points)")
                if _finish_requested():
                    say(it, len(p), f"stopped after iteration {it}, as asked; making the mesh from the points so far")
                    break
                continue
        elif density_control and it % 10 == 0 and it < itmax - 5:
            n_before = len(p)
            short = np.flatnonzero(L < 0.5 * hb)
            longb = np.flatnonzero(L > 2.0 * hb)
            drop = np.zeros(len(p), bool)
            if len(short):
                cand = np.where(bars[short, 0] >= nfix, bars[short, 0], bars[short, 1])
                cand = cand[cand >= nfix]
                drop[np.unique(cand)] = True
            add = 0.5 * (p[bars[longb, 0]] + p[bars[longb, 1]]) if len(longb) else np.zeros((0, 2))
            if drop.any() or len(add):
                p = np.vstack([p[~drop], add])
                p = np.vstack([p[:nfix], p[nfix:][_morton_order(p[nfix:])]])
                rebuilds += T.rebuilds
                flips += T.flips
                T = None
                say(it, len(p), f"iteration {it}: {int(drop.sum()):,} short bars collapsed, {len(add):,} long bars split "
                                f"({n_before:,} -> {len(p):,} points)")
                if _finish_requested():
                    say(it, len(p), f"stopped after iteration {it}, as asked; making the mesh from the points so far")
                    break
                continue
        n = len(p)
        Fv = par.rows(lambda s: (np.maximum(L0[s] - L[s], 0) / np.maximum(L[s], 1e-12))[:, None] * v[s], len(bars))
        # (one sum for each end and direction at a time: adding up in pieces would round differently)
        f = par.together(*[(lambda e=e, c=c: np.bincount(bars[:, e], Fv[:, c], n)) for c in (0, 1) for e in (0, 1)])
        Ft = np.c_[f[0] - f[1], f[2] - f[3]]
        Ft[:nfix] = 0
        p_prev = p
        p = p + deltat * Ft
        # signed distance: points well inside (more than 3 sizes, refreshed every 10 iterations) cannot reach the
        # boundary in one step, so only the others are evaluated
        if dp is None or len(dp) != len(p) or it % 10 == 1:
            d = domain.sdf(p)
        else:
            d = dp.copy()
            nearp = np.flatnonzero(dp > -3.0 * hp_all)
            if len(nearp):
                d[nearp] = domain.sdf(p[nearp])
        out = (d > 0)
        out[:nfix] = False
        if out.any():
            p[out] = domain.project(p[out])
        if kept_mode and T is not None and T.n == len(p):
            # hold back, for this step, the few points whose move would invert a triangle, so the
            # triangulation can be repaired by flips instead of being rebuilt
            sub = None                                 # every triangle
            for rnd in range(10):
                bad = inverted(p, T.tri) if sub is None else sub[inverted(p, T.tri[sub])]
                if len(bad) == 0:
                    break
                v = np.unique(T.tri[bad])
                if rnd == 0 and len(v) > max(20, 0.002 * len(p)):
                    T.valid = False            # too many: let them move and rebuild the triangulation once
                    break
                # go part of the way (the flips then let the point continue next step), finally stay put
                p[v] = 0.5 * (p[v] + p_prev[v]) if rnd < 5 else p_prev[v]
                held += len(v)
                vm = np.zeros(len(p), bool)
                vm[v] = True
                sub = par.pick(lambda s: s.start + np.flatnonzero(vm.take(T.tri[s]).any(axis=1)), len(T.tri))
            else:
                T.valid = False
        dp = d
        inside = d < -geps
        hp = hp_all[inside] if inside.any() else np.ones(1)
        move = float(np.max(deltat * np.hypot(*Ft[inside].T) / hp)) if inside.any() else 0.0
        # quality of the current elements (control limit as in the paper)
        q = _quality(p, T.tri[keep])
        q = np.abs(q)
        lcl = float(q.mean() - 3 * q.std()) if len(q) else 0.0
        history.append(lcl)
        if on_iteration is not None:
            on_iteration(it, len(p), int(keep.sum()), float(q.mean()) if len(q) else 0.0, lcl)
        if it % 5 == 0 or it == 1:
            say(it, len(p), f"iteration {it}/{itmax}: {len(p):,} points, {int(keep.sum()):,} elements, "
                            f"quality mean {q.mean():.3f}, mean - 3 std {lcl:.3f}")
        if it > 15 and (lcl >= qual_tol or move < dptol or
                        (len(history) > 10 and max(history[-6:]) - min(history[-6:]) < 0.002 and it > 40)):
            say(it, len(p), f"stopped at iteration {it}: mean - 3 std {lcl:.3f}, largest move {move:.4f} h")
            break
        if _finish_requested():
            say(it, len(p), f"stopped after iteration {it}, as asked: mean - 3 std {lcl:.3f}; making the mesh from the points so far")
            break
    if T is not None:
        rebuilds += T.rebuilds
        flips += T.flips
    if weirs:                                    # points pushed onto a weir's face would split its edges
        near = np.zeros(len(p), bool)
        from .weirs import distance_to_line
        for w in weirs:
            r = np.vstack([w.ring, w.ring[:1]])
            pad = 0.3 * w.spacing
            sel = nfix + np.flatnonzero((p[nfix:] > r.min(0) - pad).all(1) & (p[nfix:] < r.max(0) + pad).all(1))
            near[sel] |= distance_to_line(p[sel], r)[0] < pad
        p = p[~near]
    # ---- final triangulation, with the constraint segments recovered as edges
    _stop_check()
    _progress.stage("Generating the mesh: final triangulation")
    t = triangulate(p)
    _stop_check()
    n_rec = 0
    if len(cseg):
        t, n_rec, miss = recover_edges(p, t, cseg)
        say(itmax, len(p), f"constraints: {len(cseg):,} segments, {len(cseg) - n_rec - len(miss):,} already edges, "
                           f"{n_rec:,} recovered by edge flips" + (f", {len(miss):,} could not be recovered" if len(miss) else ""))
    t = t[domain.sdf(p[t].mean(axis=1)) < -geps]
    qq = _quality(p, t)
    t = t[np.abs(qq) > 0.02]                      # flat slivers along the boundary
    qq = _quality(p, t)
    t[qq < 0] = t[qq < 0][:, [0, 2, 1]]
    used = np.zeros(len(p), bool)
    used[t.ravel()] = True
    ren = np.cumsum(used) - 1
    ll = domain.to_lonlat(p[used])
    tag = np.full(len(p), -2)
    tag[:nfix] = ptag
    order = np.full(len(p), -1)
    order[:nfix] = pord
    fixed_mask = np.zeros(len(p), bool)
    fixed_mask[:nfix] = True
    ckeep = cseg[used[cseg].all(axis=1)] if len(cseg) else np.zeros((0, 2), np.int64)
    mesh = Mesh(ll, ren[t], {"depth": np.zeros(int(used.sum())), "_fixed_tag": tag[used].astype(float),
                             "_fixed_order": order[used].astype(float)}, {}, [], fixed=fixed_mask[used],
                geographic=True, title="generated mesh", constraints=ren[ckeep] if len(ckeep) else None)
    if clean:
        from .operators import delete_dangling, fill_holes, keep_largest_piece, make_traversable
        mesh = keep_largest_piece(make_traversable(delete_dangling(mesh).mesh).mesh).mesh
        mesh = fill_holes(mesh).mesh
    if weir_count:
        from .boundary import weirs_from_tags
        mesh, made = weirs_from_tags(mesh, [(w.height, 1.0, 1.0) for w in weirs])
        say(itmax, mesh.n_nodes, f"{made} weir boundary pair string(s) made")
        for w, r in zip(weirs, weir_report(mesh, domain, weirs)):
            say(itmax, mesh.n_nodes, ("" if r["faces"] == r["of"] and not r["inside"] else "warning: ")
                + f"{w.name}: {r['faces']:,} of {r['of']:,} face edges present, {r['inside']:,} elements inside, {len(w.front):,} node pairs")
    say(itmax, mesh.n_nodes, f"done: {mesh.n_nodes:,} nodes, {mesh.n_elems:,} elements in {time.time() - t0:.0f} s "
                              f"({rebuilds} full triangulations, {flips:,} edge flips, {held:,} point moves held back)")
    return mesh


# ----------------------------------------------------------------------------- compatibility (single domain)
def single_domain(domain_layer, shorelines=(), features=(), h0=1000.0, invert=False, **size_kw):
    """One-nest domain and sizes from layers, as the earlier MeshDomain / EdgeFx pair."""
    from .domain import Domain, Nest
    from .edgefx import SizeOptions, build_size
    outline = None
    if domain_layer is not None:
        outline = [p for p, c in zip(domain_layer.parts, domain_layer.closed) if c and len(p) >= 3]
    nest = Nest("domain", outline, list(shorelines), h0=h0, size=SizeOptions(**size_kw),
                features=[(L, None, size_kw.get("dis", 0.15), None) for L in features])
    D = Domain([nest], invert=invert)
    return D, build_size(D)
