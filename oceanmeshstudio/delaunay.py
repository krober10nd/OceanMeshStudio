"""A Delaunay triangulation kept up to date as points move (for mesh generation).

DistMesh-style generation moves every point a little on each iteration.  Rebuilding the triangulation from
scratch (Qhull) each time costs most of the run.  Instead the triangulation and its neighbour table are kept
and repaired by Lawson edge flips: an interior edge whose opposite vertex lies inside the circumcircle of
the other triangle is flipped, in batches of flips that share no triangle, until none is left.  Only edges
next to the last batch are checked again, and the neighbour table is patched locally, so a repair costs about
as much as the number of flips.  If a triangle is inverted (a point jumped across an edge), Qhull rebuilds it.

    T = KeptDelaunay(points)       # Qhull once
    T.update(points)               # after moving points: flips, or a rebuild if needed
    T.tri, T.nb                    # triangles (counter-clockwise) and neighbours across edge k = (t[k], t[k+1])
    T.bars(keep)                   # unique edges of the kept triangles

Author: Keith Roberts.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import Delaunay

from . import progress as _progress
from .cancel import check as _stop_check


def _orient(p, t):
    a, b, c = p[t[:, 0]], p[t[:, 1]], p[t[:, 2]]
    return (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])


def _incircle(p, a, b, c, d):
    """> 0 when d is inside the circumcircle of the counter-clockwise triangle a, b, c (scaled)."""
    ax, ay = p[a, 0] - p[d, 0], p[a, 1] - p[d, 1]
    bx, by = p[b, 0] - p[d, 0], p[b, 1] - p[d, 1]
    cx, cy = p[c, 0] - p[d, 0], p[c, 1] - p[d, 1]
    a2, b2, c2 = ax * ax + ay * ay, bx * bx + by * by, cx * cx + cy * cy
    det = ax * (by * c2 - b2 * cy) - ay * (bx * c2 - b2 * cx) + a2 * (bx * cy - by * cx)
    return det / ((a2 + b2 + c2) ** 2 + 1e-300)


def neighbours(t, n):
    """nb[i, k]: the triangle across edge k of triangle i (-1 on the hull)."""
    m = len(t)
    a = t.reshape(-1)
    b = np.roll(t, -1, axis=1).reshape(-1)
    key = np.minimum(a, b).astype(np.int64) * n + np.maximum(a, b)
    order = np.argsort(key, kind="stable")
    ks = key[order]
    same = np.flatnonzero(ks[1:] == ks[:-1])
    i1, i2 = order[same], order[same + 1]
    nb = np.full(3 * m, -1, np.int64)
    nb[i1] = i2 // 3
    nb[i2] = i1 // 3
    return nb.reshape(m, 3)


def _slot(t, nb, u, v):
    """Edge slot of triangle u that faces triangle v."""
    return np.argmax(nb[u] == v[:, None], axis=1)


class KeptDelaunay:
    def __init__(self, p, max_rounds=60):
        self.max_rounds = max_rounds
        self.rebuilds = 0
        self.flips = 0
        self._rebuild(p)

    def _rebuild(self, p):
        _stop_check()                              # Qhull itself cannot be interrupted
        _progress.detail("triangulating every point")
        T = Delaunay(p, qhull_options="Qbb Qc Qz Q12")
        _progress.detail_done()
        _stop_check()
        t = T.simplices.astype(np.int64)
        neg = _orient(p, t) < 0
        t[neg] = t[neg][:, [0, 2, 1]]
        self.tri = t
        self.n = len(p)
        self.nb = neighbours(t, self.n)
        self.rebuilds += 1
        self.touched = None                        # None: every triangle is new

    def update(self, p, tol=1e-12, checked=False):
        """Make the triangulation Delaunay again for the moved points p (same number of points).
        checked=True: the caller has made sure no triangle is inverted."""
        if len(p) != self.n or (not checked and (_orient(p, self.tri) <= 0).any()):
            self._rebuild(p)
            return
        t, nb = self.tri, self.nb
        # candidate edges: every interior edge once
        tt, kk = np.nonzero(nb > np.arange(len(t))[:, None])
        for _ in range(self.max_rounds):
            if len(tt) == 0:
                return
            _stop_check()
            u = nb[tt, kk]
            ku = _slot(t, nb, u, tt)
            a, b, c = t[tt, kk], t[tt, (kk + 1) % 3], t[tt, (kk + 2) % 3]
            d = t[u, (ku + 2) % 3]
            viol = _incircle(p, a, b, c, d) > tol
            if not viol.any():
                return
            cand = np.flatnonzero(viol)
            ids = np.arange(len(cand))
            first = np.full(len(t), len(cand), np.int64)
            np.minimum.at(first, tt[cand], ids)
            np.minimum.at(first, u[cand], ids)
            go = cand[(first[tt[cand]] == ids) & (first[u[cand]] == ids)]
            t1, k1, t2, k2 = tt[go], kk[go], u[go], ku[go]
            A, B, C, D = a[go], b[go], c[go], d[go]
            new1, new2 = np.c_[A, D, C], np.c_[D, B, C]
            ok = (_orient(p, new1) > 0) & (_orient(p, new2) > 0)
            t1, k1, t2, k2, new1, new2 = t1[ok], k1[ok], t2[ok], k2[ok], new1[ok], new2[ok]
            if len(t1) == 0:
                return
            # outer neighbours before the flip
            n_bc, n_ca = nb[t1, (k1 + 1) % 3], nb[t1, (k1 + 2) % 3]
            n_ad, n_db = nb[t2, (k2 + 1) % 3], nb[t2, (k2 + 2) % 3]
            t[t1], t[t2] = new1, new2
            if self.touched is not None and len(self.touched) == len(t):
                self.touched[t1] = True
                self.touched[t2] = True
            # new t1 = (A, D, C): edges A-D (n_ad), D-C (t2), C-A (n_ca); new t2 = (D, B, C): D-B, B-C, C-D
            nb[t1] = np.c_[n_ad, t2, n_ca]
            nb[t2] = np.c_[n_db, n_bc, t1]
            # re-match every edge of the flipped triangles and their former outer neighbours: all partners of
            # edges that changed lie in this set (neighbouring flips in one batch can swap which half owns an edge)
            S = np.unique(np.r_[t1, t2, n_bc, n_ca, n_ad, n_db])
            S = S[S >= 0]
            ta = t[S].reshape(-1)
            tb = t[S][:, [1, 2, 0]].reshape(-1)
            key = np.minimum(ta, tb).astype(np.int64) * self.n + np.maximum(ta, tb)
            order = np.argsort(key, kind="stable")
            ks = key[order]
            same = np.flatnonzero(ks[1:] == ks[:-1])
            i1, i2 = order[same], order[same + 1]
            nb[S[i1 // 3], i1 % 3] = S[i2 // 3]
            nb[S[i2 // 3], i2 % 3] = S[i1 // 3]
            self.flips += len(t1)
            # next round: the edges of the flipped triangles
            ch = np.unique(np.r_[t1, t2])
            tt = np.repeat(ch, 3)
            kk = np.tile(np.arange(3), len(ch))
            keep = nb[tt, kk] >= 0
            tt, kk = tt[keep], kk[keep]
            # each edge once (from the triangle with the smaller index, or the only one listed)
            other = nb[tt, kk]
            listed = np.zeros(len(t), bool)
            listed[ch] = True
            once = ~listed[other] | (tt < other)
            tt, kk = tt[once], kk[once]
        self._rebuild(p)

    # -- changing the point set without a rebuild (density control)
    def _incidence(self):
        t = self.tri
        order = np.argsort(t.reshape(-1), kind="stable")
        counts = np.bincount(t.reshape(-1), minlength=self.n)
        starts = np.r_[0, np.cumsum(counts)]
        return order // 3, starts, counts

    def collapse(self, p, v, w, protect=0):
        """Remove points v by merging each onto its neighbour w (edges v-w), where the stars of the merges do
        not overlap, v is not a fixed point (index < protect) or on the hull, and no triangle would invert.
        Returns the new points; the triangulation is renumbered (Delaunay is restored by the next update)."""
        t = self.tri
        v, w = np.asarray(v, np.int64), np.asarray(w, np.int64)
        ok = (v >= protect) & (v != w)
        v, w = v[ok], w[ok]
        if len(v) == 0:
            return p
        # one candidate per point v
        v, first = np.unique(v, return_index=True)
        w = w[first]
        tri_of, starts, counts = self._incidence()
        def star(x):
            c = counts[x]
            idx = np.repeat(starts[x], c) + (np.arange(c.sum()) - np.repeat(np.cumsum(c) - c, c))
            return tri_of[idx], np.repeat(np.arange(len(x)), c)
        sv, cv = star(v)
        sw, cw = star(w)
        hull = (self.nb < 0).any(axis=1)
        bad = np.zeros(len(v), bool)
        np.logical_or.at(bad, cv, hull[sv])
        # the triangles of each merge's stars must not be shared with another merge
        claim = np.full(len(t), len(v), np.int64)
        np.minimum.at(claim, np.r_[sv, sw], np.r_[cv, cw])
        own = np.ones(len(v), bool)
        np.logical_and.at(own, np.r_[cv, cw], claim[np.r_[sv, sw]] == np.r_[cv, cw])
        acc = own & ~bad
        # the moved triangles must keep a positive area
        tv = t[sv]
        has_w = (tv == w[cv][:, None]).any(axis=1)
        moved = np.where(tv == v[cv][:, None], w[cv][:, None], tv)
        inv = (~has_w) & (_orient(p, moved) <= 0)
        np.logical_and.at(acc, cv, ~inv)
        # the edge v-w must exist (two shared triangles, or one)
        nshared = np.bincount(cv, weights=has_w.astype(float), minlength=len(v))
        acc &= nshared >= 1
        if not acc.any():
            return p
        sel = acc[cv]
        tt = t.copy()
        tt[sv[sel & ~has_w]] = moved[sel & ~has_w]
        dead = np.zeros(len(t), bool)
        dead[sv[sel & has_w]] = True
        tt = tt[~dead]
        drop = np.zeros(self.n, bool)
        drop[v[acc]] = True
        remap = np.cumsum(~drop) - 1
        self.tri = remap[tt]
        self.n = int((~drop).sum())
        self.nb = neighbours(self.tri, self.n)
        self.collapsed = getattr(self, "collapsed", 0) + int(acc.sum())
        self.touched = None
        return p[~drop]

    def split(self, p, a, b):
        """Insert the midpoints of edges a-b (where no two splits share a triangle), splitting the one or two
        triangles of each edge in two.  Returns the new points (appended at the end)."""
        t, n = self.tri, self.n
        a, b = np.asarray(a, np.int64), np.asarray(b, np.int64)
        if len(a) == 0:
            return p
        ta = t.reshape(-1)
        tb = t[:, [1, 2, 0]].reshape(-1)
        key = np.minimum(ta, tb).astype(np.int64) * n + np.maximum(ta, tb)
        order = np.argsort(key, kind="stable")
        ks = key[order]
        q = np.minimum(a, b) * n + np.maximum(a, b)
        i0 = np.searchsorted(ks, q, "left")
        i1 = np.searchsorted(ks, q, "right")
        found = (i1 - i0) >= 1
        a, b, i0, i1 = a[found], b[found], i0[found], i1[found]
        e1 = order[i0]
        e2 = np.where(i1 - i0 >= 2, order[np.minimum(i0 + 1, len(order) - 1)], -1)
        t1, k1 = e1 // 3, e1 % 3
        t2, k2 = np.where(e2 >= 0, e2 // 3, -1), np.where(e2 >= 0, e2 % 3, 0)
        ids = np.arange(len(a))
        claim = np.full(len(t), len(a), np.int64)
        np.minimum.at(claim, t1, ids)
        np.minimum.at(claim, t2[t2 >= 0], ids[t2 >= 0])
        acc = (claim[t1] == ids) & ((t2 < 0) | (claim[np.maximum(t2, 0)] == ids))
        a, b, t1, k1, t2, k2 = a[acc], b[acc], t1[acc], k1[acc], t2[acc], k2[acc]
        m = n + np.arange(len(a))
        newp = 0.5 * (p[a] + p[b])
        tt = t.copy()
        add = []
        for T, K, use in ((t1, k1, np.ones(len(t1), bool)), (t2, k2, t2 >= 0)):
            T, K, M = T[use], K[use], m[use]
            x, y, z = tt[T, K], tt[T, (K + 1) % 3], tt[T, (K + 2) % 3]
            tt[T] = np.c_[x, M, z]
            add.append(np.c_[M, y, z])
        self.tri = np.vstack([tt] + add)
        self.n = n + len(a)
        self.nb = neighbours(self.tri, self.n)
        self.splits = getattr(self, "splits", 0) + len(a)
        self.touched = None
        return np.vstack([p, newp])

    def renumber(self, perm):
        """Points reordered: new point i is old point perm[i]."""
        inv = np.empty_like(perm)
        inv[perm] = np.arange(len(perm))
        self.tri = inv[self.tri]

    def bars(self, keep):
        """Unique edges of the kept triangles."""
        t, nb = self.tri, self.nb
        m = len(t)
        tt, kk = np.nonzero((nb < 0) | (nb > np.arange(m)[:, None]))
        other = nb[tt, kk]
        sel = keep[tt] | ((other >= 0) & keep[np.maximum(other, 0)])
        tt, kk = tt[sel], kk[sel]
        return np.c_[t[tt, kk], t[tt, (kk + 1) % 3]]

    def check(self, p):
        """(for tests) neighbour table consistent and every interior edge locally Delaunay."""
        nb_ref = neighbours(self.tri, self.n)
        consistent = bool((nb_ref == self.nb).all())
        tt, kk = np.nonzero(self.nb > np.arange(len(self.tri))[:, None])
        u = self.nb[tt, kk]
        ku = _slot(self.tri, self.nb, u, tt)
        d = self.tri[u, (ku + 2) % 3]
        viol = _incircle(p, self.tri[tt, kk], self.tri[tt, (kk + 1) % 3], self.tri[tt, (kk + 2) % 3], d) > 1e-12
        return consistent, int(viol.sum())
