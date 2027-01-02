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
from . import crew, tiles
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


# ----------------------------------------------------------------------------- the force balance
FSCALE = 1.2                         # bars are asked to be this much longer than their share, so that they push
TILE = 20_000                        # points of its own in a tile of a large mesh
HALO = 8.0                           # rows of its neighbours' points around a tile, in their own sizes; the outer ones do not move
WALK = 6                             # stages in which points of a tile may reach their new places, with flips in between
BLOCK = 10                           # iterations a tile does before the tiles are cut anew


class Steps:
    """Points under DistMesh's forces, with their triangulation: a whole mesh or one tile of it.  The first nfix points stay.

    For a tile: mine tells its own points from the company it was given; sums count each bar and element by its share of own points,
    so that over all tiles everything counts once; scale: the sum of the squared lengths over that of the squared sizes, which has to be
    the same for all tiles (from the iterations before); without it, that of the points here."""

    def __init__(self, domain, size, p, nfix, geps, h0, step=0.2, kept_mode=True, density=True, mine=None, scale=None, say=None, exact=False):
        self.domain, self.size, self.p, self.nfix, self.geps, self.h0 = domain, size, p, nfix, geps, h0
        self.step, self.kept_mode, self.density, self.mine, self.scale = step, kept_mode, density, mine, scale
        self.exact = exact                             # sides and circles decided exactly (exact.py)
        self.say = say or (lambda *a: None)
        self.T = self.tri = self.keep = self.bars = self.dp = None
        self.pold = np.full_like(p, np.inf)
        self.held = self.rebuilds = self.flips = 0
        self.fresh = False

    def count(self):
        """Full triangulations and edge flips so far."""
        T = self.T
        return self.rebuilds + (T.rebuilds if T else 0), self.flips + (T.flips if T else 0)

    def connect(self):
        """The triangulation of the points where they are now, which triangles are in the domain, and the bars."""
        p, T, domain = self.p, self.T, self.domain
        if T is None or len(T.tri) == 0 or T.n != len(p):
            if T is not None:
                self.rebuilds += T.rebuilds
                self.flips += T.flips
            T = self.T = KeptDelaunay(p, exact=self.exact)
            self.pold = p.copy()
            self.tri = None
        elif self.fresh:                               # (its flips are done)
            self.fresh, self.tri = False, None
        elif self.kept_mode or np.max(np.hypot(*(p - self.pold).T) / np.maximum(self.size(p), self.h0)) > 0.1:
            T.update(p, checked=self.kept_mode and getattr(T, "valid", True))
            T.valid = True
            self.pold = p.copy()
            self.tri = None
        if self.tri is not None:
            return
        self.tri = T
        # inside test at the centroids; a triangle whose vertices are all farther inside than its longest
        # edge cannot reach outside, so only the others need the signed distance
        if self.dp is None or len(self.dp) != len(p):
            self.dp = domain.sdf(p)
        dp, tv, keep = self.dp, T.tri, self.keep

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
            knew[need] = domain.sdf(par.rows(lambda s: p.take(tv[need[s]], axis=0).mean(axis=1), len(need))) < -self.geps
        if self.mine is not None:
            knew[inverted(p, tv, self.exact)] = False              # (flat ones along the shore that _walk let be)
        self.keep = knew
        T.touched = np.zeros(len(tv), bool)
        self.bars = T.bars(knew)

    def do(self, it, adjust):
        """One iteration; adjust: first merge short bars and split long ones.  Returns (elements, mean quality, the square of its
        standard deviation, largest move) or None where points were merged or split instead."""
        self.connect()
        p, T, bars, nfix, size = self.p, self.T, self.bars, self.nfix, self.size
        hp_all = size(p)                               # once per point; bars take the mean of their ends

        def along(s):
            i, j = bars[s, 0], bars[s, 1]
            v = p.take(i, axis=0) - p.take(j, axis=0)
            return v, np.hypot(v[:, 0], v[:, 1]), 0.5 * (hp_all.take(i) + hp_all.take(j))
        v, L, hb = par.rows(along, len(bars))
        # the common scale of the bars: DistMesh weighs them by their length, so 50 km bars decide how 30 m ones push.  After a front the lengths are
        # right already, and every bar counts the same, against its own size
        a, b = (L / hb, np.ones(len(L))) if self.exact else (L, hb)
        if self.mine is None:
            self.sums = float(np.sum(a ** 2)), float(np.sum(b ** 2))
        else:
            w = 0.5 * (self.mine.take(bars[:, 0]).astype(float) + self.mine.take(bars[:, 1]))
            self.sums = float(np.sum(w * a ** 2)), float(np.sum(w * b ** 2))
        L0 = hb * FSCALE * math.sqrt(self.sums[0] / max(self.sums[1], 1e-300) if self.scale is None else self.scale)
        if adjust and self._merge_and_split(it, L, hb):
            return None
        n = len(p)
        Fv = par.rows(lambda s: (np.maximum(L0[s] - L[s], 0) / np.maximum(L[s], 1e-12))[:, None] * v[s], len(bars))
        # (one sum for each end and direction at a time: adding up in pieces would round differently)
        f = par.together(*[(lambda e=e, c=c: np.bincount(bars[:, e], Fv[:, c], n)) for c in (0, 1) for e in (0, 1)])
        Ft = np.c_[f[0] - f[1], f[2] - f[3]]
        Ft[:nfix] = 0
        p_prev = p
        p = p + self.step * Ft
        # signed distance: points well inside (more than 3 sizes, refreshed every 10 iterations) cannot reach the
        # boundary in one step, so only the others are evaluated
        if self.dp is None or len(self.dp) != len(p) or it % 10 == 1:
            d = self.domain.sdf(p)
        else:
            d = self.dp.copy()
            nearp = np.flatnonzero(self.dp > -3.0 * hp_all)
            if len(nearp):
                d[nearp] = self.domain.sdf(p[nearp])
        out = (d > 0)
        out[:nfix] = False
        if out.any():
            p[out] = self.domain.project(p[out])
        if self.mine is not None:
            p = self._walk(p_prev, p, d > -self.geps)
        elif self.kept_mode and T.n == len(p):
            # hold back, for this step, the few points whose move would invert a triangle, so the
            # triangulation can be repaired by flips instead of being rebuilt
            sub = None                                 # every triangle
            for rnd in range(10):
                bad = inverted(p, T.tri, self.exact) if sub is None else sub[inverted(p, T.tri[sub], self.exact)]
                if len(bad) == 0:
                    break
                v = np.unique(T.tri[bad])
                if rnd == 0 and len(v) > max(20, 0.002 * len(p)):
                    T.valid = False            # too many: let them move and rebuild the triangulation once
                    break
                # go part of the way (the flips then let the point continue next step), finally stay put
                p[v] = 0.5 * (p[v] + p_prev[v]) if rnd < 5 else p_prev[v]
                self.held += len(v)
                vm = np.zeros(len(p), bool)
                vm[v] = True
                sub = par.pick(lambda s: s.start + np.flatnonzero(vm.take(T.tri[s]).any(axis=1)), len(T.tri))
            else:
                T.valid = False
        self.p, self.dp = p, d
        inside = d < -self.geps
        if self.mine is not None:
            inside &= self.mine
        move = float(np.max(self.step * np.hypot(*Ft[inside].T) / hp_all[inside])) if inside.any() else 0.0
        # quality of the current elements (control limit as in the paper)
        t = T.tri[self.keep]
        q = np.abs(_quality(p, t))
        if self.mine is None:
            return (len(q), float(q.mean()), float(q.std()) ** 2, move) if len(q) else (0, 0.0, 0.0, move)
        w = self.mine.take(t).sum(axis=1) / 3.0
        m = float(w.sum())
        a = float((w * q).sum()) / max(m, 1e-300)
        return m, a, float((w * (q - a) ** 2).sum()) / max(m, 1e-300), move

    def _walk(self, x, p, shore):
        """From x to p with the triangulation kept: where a triangle would turn over its points first go part of the way, and the flips
        there clear the rest of it.  So a tile is seldom triangulated anew though many points cross an edge.  A flat triangle between three
        points on the shore may go either way (which way is a matter of rounding, and no bar depends on it).  Returns where they got."""
        T, near, left = self.T, None, len(p)

        def turned(y, sub):
            t = T.tri if sub is None else T.tri[sub]
            i = inverted(y, t, self.exact)
            u = t[i]
            i = i[~shore[u].all(axis=1) | (_quality(y, u) < -0.01)]
            return i if sub is None else sub[i]
        for _ in range(4):                                         # flat ones at the rim, outside the domain or among the company: not needed
            t, n = T.tri, T.nb
            rim = np.flatnonzero((n < 0).any(axis=1))
            rim = rim[inverted(p, t[rim], self.exact)]
            rim = rim[~self.keep[rim] | ~self.mine[t[rim]].any(axis=1)]
            if not len(rim):
                break
            gone = np.zeros(len(t), bool)
            gone[rim] = True
            T.drop(gone)
            self.keep = self.keep[~gone]
            T.touched = T.touched[~gone] if T.touched is not None and len(T.touched) == len(gone) else None
        for k in range(WALK):
            y, back = p.copy(), np.zeros(len(p), bool)
            sub = near
            for rnd in range(10):
                bad = turned(y, sub)
                if not len(bad):
                    break
                v = np.unique(T.tri[bad])
                back[v] = True
                y[v] = 0.5 * (y[v] + x[v]) if rnd < 6 else x[v]
                sub = self._around(back)
            else:
                T.valid = False
                return p
            made = T.rebuilds
            T.update(y, checked=True, near=near)
            if T.rebuilds != made:                                 # the flips did not settle and it was triangulated anew: other triangles
                self.keep = self.domain.sdf(y.take(T.tri, axis=0).mean(axis=1)) < -self.geps
                self.held += int(back.sum())
                self.fresh = True
                return y
            n = int((back & self.mine).sum())                      # (its own points: the rim of the company is never tidy)
            if not n or n > 0.7 * left:                            # flat triangles on a straight shore stay stuck
                break
            x, near, left = y, self._around(back), n
        if n > max(20, 0.002 * len(p)):
            T.valid = False
            return p
        self.held += int(back.sum())
        self.fresh = True
        return y

    def _around(self, some):
        """The triangles with one of these points."""
        t = self.T.tri
        return np.flatnonzero(some.take(t[:, 0]) | some.take(t[:, 1]) | some.take(t[:, 2]))

    def _merge_and_split(self, it, L, hb):
        """Bars shorter than half their size are merged, those longer than twice their size split."""
        p, T, bars, nfix, size, domain, geps = self.p, self.T, self.bars, self.nfix, self.size, self.domain, self.geps
        n_before = len(p)
        ours = (lambda a, b: slice(None)) if self.mine is None else (lambda a, b: self.mine.take(a) & self.mine.take(b))
        short = np.flatnonzero(L < 0.5 * hb)
        longb = np.flatnonzero(L > 2.0 * hb)
        if self.mine is not None:                      # (what lies across two tiles waits until the tiles are cut elsewhere)
            short, longb = short[ours(*bars[short].T)], longb[ours(*bars[longb].T)]
        if not len(short) and not len(longb):
            return False
        if self.kept_mode:
            # done on the kept triangulation (merges and edge splits, then flips)
            a0, b0 = bars[short, 0], bars[short, 1]
            vv = np.where(a0 >= nfix, a0, b0)
            ww = np.where(a0 >= nfix, b0, a0)
            p = T.collapse(p, vv, ww, protect=nfix)
            if self.mine is not None:
                self.mine = self.mine[T.kept]
            ed = T.bars(np.ones(len(T.tri), bool))
            Le = np.hypot(*(p[ed[:, 0]] - p[ed[:, 1]]).T)
            mid = 0.5 * (p[ed[:, 0]] + p[ed[:, 1]])
            lg = np.flatnonzero((Le > 2.0 * size(mid)) & (domain.sdf(mid) < -geps))
            if self.mine is not None:
                lg = lg[ours(*ed[lg].T)]
            p = T.split(p, ed[lg, 0], ed[lg, 1])
            if self.mine is not None:
                self.mine = np.r_[self.mine, np.ones(len(p) - len(self.mine), bool)]
            perm = np.r_[np.arange(nfix), nfix + _morton_order(p[nfix:])]
            p = p[perm]
            if self.mine is not None:
                self.mine = self.mine[perm]
            T.renumber(perm)
            T.update(p, checked=True)
            T.valid = True
            self.pold = p.copy()
            self.tri, self.fresh = None, False
            self.say(it, len(p), f"iteration {it}: short bars merged and long bars split in place ({n_before:,} -> {len(p):,} points)")
        else:
            drop = np.zeros(len(p), bool)
            if len(short):
                cand = np.where(bars[short, 0] >= nfix, bars[short, 0], bars[short, 1])
                cand = cand[cand >= nfix]
                drop[np.unique(cand)] = True
            add = 0.5 * (p[bars[longb, 0]] + p[bars[longb, 1]]) if len(longb) else np.zeros((0, 2))
            if not drop.any() and not len(add):
                return False
            p = np.vstack([p[~drop], add])
            p = np.vstack([p[:nfix], p[nfix:][_morton_order(p[nfix:])]])
            self.rebuilds += T.rebuilds
            self.flips += T.flips
            self.T = None
            self.say(it, len(p), f"iteration {it}: {int(drop.sum()):,} short bars collapsed, {len(add):,} long bars split "
                                 f"({n_before:,} -> {len(p):,} points)")
        self.p = p
        return True


class _Watch:
    """Follows the quality from iteration to iteration and says when to stop."""

    def __init__(self, itmax, qual_tol, say, on_iteration, laid=False):
        self.itmax, self.qual_tol, self.say, self.on_iteration, self.laid = itmax, qual_tol, say, on_iteration, laid     # laid: from a front
        self.history = []

    def note(self, it, n, elems, mean, var, move):
        """After iteration it: (mean minus 3 standard deviations, largest move, whether that is enough)."""
        lcl = mean - 3 * math.sqrt(max(var, 0.0)) if elems else 0.0
        self.history.append(lcl)
        h = self.history
        if self.on_iteration is not None:
            self.on_iteration(it, n, int(round(elems)), mean, lcl)
        if it % 5 == 0 or it == 1:
            self.say(it, n, f"iteration {it}/{self.itmax}: {n:,} points, {int(round(elems)):,} elements, quality mean {mean:.3f}, mean - 3 std {lcl:.3f}")
        still = max(h[-6:]) - min(h[-6:]) < 0.002 and (len(h) > 6 if self.laid else len(h) > 10 and it > 40)
        return lcl, move, it > (4 if self.laid else 15) and (lcl >= self.qual_tol or move < 0.001 or still)

    def over(self, it, n, lcl, move, enough):
        """Whether to end after iteration it."""
        if enough:
            self.say(it, n, f"stopped at iteration {it}: mean - 3 std {lcl:.3f}, largest move {move:.4f} h")
            return True
        if _finish_requested():
            self.say(it, n, f"stopped after iteration {it}, as asked: mean - 3 std {lcl:.3f}; making the mesh from the points so far")
            return True
        return False


def _adjusts(it, itmax):
    """Every tenth iteration looks for bars to merge and split, but not near the end."""
    return it % 10 == 0 and it < itmax - 5


def _run(domain, size, p, nfix, geps, h0, step, itmax, qual_tol, say, on_iteration, kept_mode=True, density=True, laid=False, show=None):
    S, W = Steps(domain, size, p, nfix, geps, h0, step, kept_mode, say=say, exact=laid), _Watch(itmax, qual_tol, say, on_iteration, laid)
    for it in range(1, itmax + 1):
        _stop_check()
        r = S.do(it, density and _adjusts(it, itmax))
        if show is not None:
            show(S.p)
        if r is None:
            if _finish_requested():
                say(it, len(S.p), f"stopped after iteration {it}, as asked; making the mesh from the points so far")
                break
            continue
        if W.over(it, len(S.p), *W.note(it, len(S.p), *r)):
            break
    return (S.p,) + S.count() + (S.held,)


def _tile(a):
    """Some iterations on one tile (what a helper program does): its own points afterwards, and what they add to the sums."""
    domain, size = crew.shared(a["ref"])
    S = Steps(domain, size, a["p"], a["nfix"], a["geps"], a["h0"], a["step"], mine=a["mine"], scale=a["scale"], exact=a["laid"])
    facts, n = [], []
    for it in range(a["first"], a["last"] + 1):
        r = S.do(it, _adjusts(it, a["itmax"]))
        facts.append((0.0, 0.0, 0.0, 0.0) if r is None else r)
        n.append(int(S.mine.sum()))
    own = np.flatnonzero(S.mine[S.nfix:]) + S.nfix
    p = S.p[own]
    return p, size(p), np.array(facts), np.array(n), S.sums, S.count() + (S.held,)


def _lean(o):
    """For sending a domain and its sizes to helpers: without the data they were made from and without what only pictures need."""
    from types import FunctionType, MethodType
    from .edgefx import NestSize
    from .geodata import LineLayer, RasterLayer, RasterStack
    if isinstance(o, (LineLayer, RasterLayer, RasterStack)) or isinstance(o, (FunctionType, MethodType)) and "<" in o.__qualname__:
        return type(None), ()
    if isinstance(o, NestSize) and o.parts:
        return NestSize, (o.grid, o.H, {})
    return NotImplemented


def _run_in_tiles(domain, size, p, nfix, geps, h0, step, itmax, qual_tol, say, on_iteration, kept_mode=True, density=True, laid=False, show=None):
    """The same iterations for many points, by helper programs.  Each tile gets its points and HALO rows of its neighbours', triangulates
    them and does BLOCK iterations by itself.  What it cannot know, how the points beyond move, comes in by about a row an iteration, so
    it reaches at most the outermost of its own points, in the last few iterations and weakened.  The tiles are then cut elsewhere, so nothing
    marks where they met, and there is only one exchange in BLOCK iterations.
    The points are in no order between tiles; the first nfix stay as they are."""
    W, h, scale, it, turn, total = _Watch(itmax, qual_tol, say, on_iteration, laid), size(p), None, 0, 0, np.zeros(3, np.int64)
    pieces = max(2, int(round(len(p) / TILE)))
    with crew.Shared((domain, size), pieces, _lean) as shared:
        while it < itmax:
            _stop_check()
            some = min(BLOCK - it % BLOCK, itmax - it)
            turn += 1
            hs = np.maximum(h, 1e-9)

            def task(part):
                i, box, mine = part
                far = tiles.away(p.take(i, axis=0), box) > (HALO - 1.5) * hs.take(i)
                stay = (i < nfix) | far
                i = np.r_[i[stay], i[~stay]]
                mine = np.r_[mine[stay], mine[~stay]]
                return dict(ref=shared.ref, p=p.take(i, axis=0), nfix=int(stay.sum()), mine=mine, scale=scale, geps=geps, h0=h0, step=step, first=it + 1, last=it + some, itmax=itmax, laid=laid)
            tasks = par.over(task, tiles.cuts(p, TILE, turn, HALO * hs))
            _progress.detail(f"iterations {it + 1} to {it + some}, tile by tile", len(tasks))
            got = shared.each("oceanmeshstudio.meshgen:_tile", tasks, _progress.detail_advance)
            _progress.detail_done()
            before = len(p)
            p = np.vstack([p[:nfix]] + [g[0] for g in got])
            h = np.concatenate([h[:nfix]] + [g[1] for g in got])
            if show is not None:
                show(p)
            total += np.sum([g[5] for g in got], axis=0)
            scale = sum(g[4][0] for g in got) / max(sum(g[4][1] for g in got), 1e-300)
            F, N = np.array([g[2] for g in got]), np.sum([g[3] for g in got], axis=0)
            enough = False
            for k in range(some):
                it += 1
                m, mean, var, move = F[:, k].T
                e = float(m.sum())
                a = float((m * mean).sum()) / max(e, 1e-300)
                if _adjusts(it, itmax):
                    say(it, len(p), f"iteration {it}: short bars merged and long bars split in place ({before:,} -> {len(p):,} points)")
                    continue
                lcl, most, yes = W.note(it, int(N[k]), e, a, float((m * (var + (mean - a) ** 2)).sum()) / max(e, 1e-300), float(move.max()))
                enough |= yes
            if it < itmax and W.over(it, len(p), lcl, most, enough):          # (the tiles have done the block to its end)
                break
    return (p,) + tuple(int(x) for x in total)


def generate(domain, size, itmax=100, seed=0, max_nodes=8_000_000, pfix=None, qual_tol=0.85, progress=None,
             clean=True, density_control=True, kept_mode=True, constraints=None, collar=0.5, init="front", step=0.2,
             on_iteration=None, on_front=None, lost=0.5, on_points=None):
    """Generate a mesh of `domain` (Domain) with sizes `size` (SizeField).  pfix: extra fixed points
    (lon/lat).  init: where the points start, "front" (in rows from the shoreline and the constraints, front.py) or "random" or "lattice", as
    before version 2.0.  Returns a geographic Mesh with depth 0 and, where the nests define them, weir pairs
    (mesh.node_attrs['_fixed_tag'] marks fixed points).  on_iteration(iteration, nodes, elements, mean quality,
    mean minus 3 standard deviations) is called after every iteration, on_front(points so far) as the front advances.
    on_points(points, laying) is given the points themselves, on the domain's plane, after every round of rows (laying: true) or of iterations; they must not be changed.
    lost: constraints.ConstraintsLost is raised when more than this part of the constraints is not kept, before any meshing where that is known.  cancel.request_finish() ends the run
    after the iteration in hand: the mesh made so far is triangulated, its constraint edges recovered, and returned."""
    t0 = time.time()
    rng = np.random.default_rng(seed)
    say = progress or (lambda *a: None)
    h0 = size.h0
    # ---- fixed points: high-fidelity constraints (resampled by the size function and cleaned), weirs, then
    # the user's points; constraint segments are recovered as edges after the last triangulation
    from .constraints import build_constraints, check_kept, make_asked, recover_edges
    cs = constraints if constraints is not None else build_constraints(domain, size, collar=collar)
    ends = lambda c: (c.points[c.segs[:, 0]], c.points[c.segs[:, 1]])
    asked = make_asked(cs)
    check_kept(asked, *ends(cs), lost)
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
                     if st['near_boundary'] or st['conflicts'] or st['short'] else "")
                  + (f"; {st['shared']:,} on nodes shared with other lines" if st.get("shared") else ""))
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
    single = np.arange(len(pf)) >= len(pf) - (0 if pfix is None else len(pfix))
    ptag = np.concatenate(tags) if tags else np.zeros(0, int)
    pord = np.concatenate(orders) if orders else np.zeros(0, int)
    if len(pf):
        keep = domain.sdf(pf) <= 1e-3 * h0
        keep |= (ptag >= 1000) | (ptag == -3)
        if len(cseg):
            remap = np.cumsum(keep) - 1
            ok = keep[cseg[:, 0]] & keep[cseg[:, 1]]
            cseg = remap[cseg[ok]]
        pf, ptag, pord, single = pf[keep], ptag[keep], pord[keep], single[keep]
    nfix = len(pf)
    # ---- initial points
    geps, laid = 1e-3 * h0, init == "front"
    if laid:
        from .front import fill
        lined = np.zeros(nfix, bool)
        lined[cseg.ravel()] = True
        p, facts = fill(domain, size, pf, lined, max_nodes, None if on_front is None else lambda n: on_front(n), cseg, None if on_points is None else lambda q: on_points(q, True))
        say(0, len(p), f"{len(p) - nfix:,} points laid in rows from {facts['boundary']:,} nodes on the boundary"
                       + (f" and {nfix:,} fixed ones" if nfix else "") + f", in {facts['turns']:,} turns")
    else:
        pts = [domain.first_points(size, rng, init, max_nodes) if hasattr(domain, "first_points") else first_points(domain, size, rng, init, max_nodes)]
        p = np.vstack([pf] + pts)
        d0 = domain.sdf(p[nfix:])
        p = np.vstack([pf, p[nfix:][d0 < -geps]])
        # drop free points that sit on top of fixed points
        if nfix:
            from scipy.spatial import cKDTree
            dd, _ = cKDTree(pf).query(p[nfix:], workers=par.workers(len(p)))
            p = np.vstack([pf, p[nfix:][dd > 0.5 * np.maximum(size(p[nfix:]), h0)]])
    p = np.vstack([p[:nfix], p[nfix:][_morton_order(p[nfix:])]])
    say(0, len(p), f"{len(p):,} initial points ({nfix:,} fixed)")
    if laid and _finish_requested():
        say(0, len(p), "stopped after the first points, as asked; making the mesh from them")
        itmax = 0
    many = kept_mode and density_control and len(p) >= 2 * TILE
    p, rebuilds, flips, held = (_run_in_tiles if many else _run)(domain, size, p, nfix, geps, h0, float(step), itmax, qual_tol, say, on_iteration, kept_mode,
                                                                 density_control, laid, None if on_points is None else lambda q: on_points(q, False))
    if weirs:                                    # points pushed onto a weir's face would split its edges
        near = np.zeros(len(p), bool)
        from .weirs import distance_to_line
        for w in weirs:
            r = np.vstack([w.ring, w.ring[:1]])
            pad = 0.3 * w.spacing
            sel = nfix + np.flatnonzero((p[nfix:] > r.min(0) - pad).all(1) & (p[nfix:] < r.max(0) + pad).all(1))
            near[sel] |= distance_to_line(p[sel], r)[0] < pad
        p = p[~near]
    if laid and len(p) > nfix:
        from .front import spare
        p = p[~spare(domain, size, p, nfix)]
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
    if len(cs.segs) or pfix is not None and len(pfix):
        P, e = domain.from_lonlat(mesh.xy), mesh.constraints[mesh.constraint_edges_present()] if mesh.constraints is not None and len(mesh.constraints) else np.zeros((0, 2), np.int64)
        check_kept(asked, P[e[:, 0]], P[e[:, 1]], lost, (int(single.sum()), int(used[:nfix][single].sum())), "in the mesh")
    if clean:
        from .operators import delete_dangling, fill_holes, keep_largest_piece, make_traversable
        if laid:                                        # else the corners of the domain are cut off here
            from .pipeline import open_corners
            mesh = open_corners(mesh)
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
