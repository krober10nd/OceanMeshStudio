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
    points, went = T.insert(points, new, at)     # many new points at once, without triangulating anew

exact=True: sides and circles are decided as exact arithmetic would (exact.py); needed where points may lie on edges.

Author: Keith Roberts.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph
from scipy.spatial import Delaunay, cKDTree

from . import exact as _exact
from . import parallel as par
from . import progress as _progress
from .cancel import check as _stop_check


def _orient(p, t):
    def some(s):
        a, b, c = p.take(t[s, 0], axis=0), p.take(t[s, 1], axis=0), p.take(t[s, 2], axis=0)
        return (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    return par.rows(some, len(t))


def inverted(p, t, exact=False):
    """Numbers of the triangles that are flat or turned over."""
    if exact:
        return par.pick(lambda s: s.start + np.flatnonzero(_exact.side(p, *t[s].T) <= 0), len(t))
    return par.pick(lambda s: s.start + np.flatnonzero(_orient(p, t[s]) <= 0), len(t))


def _incircle(p, a, b, c, d):
    """> 0 when d is inside the circumcircle of the counter-clockwise triangle a, b, c (scaled)."""
    q = p.take(d, axis=0)
    (ax, ay), (bx, by), (cx, cy) = ((p.take(i, axis=0) - q).T for i in (a, b, c))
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


TILE = 40_000                                     # points in a tile of a triangulation done in parts
_QHULL = "Qbb Qc Qz Q12"


def _boxes(p, k):
    """The points in 2^k tiles by halving at medians: [(numbers of the points, box (x0, y0, x1, y1), open outwards)]."""
    parts = [(np.arange(len(p)), (-np.inf, -np.inf, np.inf, np.inf))]
    for _ in range(k):
        def halve(part):
            i, (x0, y0, x1, y1) = part
            q = p.take(i, axis=0)
            c = int(np.ptp(q[:, 1]) > np.ptp(q[:, 0]))
            m = float(np.median(q[:, c]))
            low = q[:, c] < m
            a = (x0, y0, m, y1) if c == 0 else (x0, y0, x1, m)
            b = (m, y0, x1, y1) if c == 0 else (x0, m, x1, y1)
            return (i[low], a), (i[~low], b)
        parts = [h for two in par.over(halve, parts) for h in two]
    return parts


def triangulate(p):
    """The Delaunay triangulation of the points: triangles, counter-clockwise.

    Many points are done in tiles, several at a time.  In a tile's own triangulation every triangle whose circumcircle lies in the
    tile is final, as no other point can be in the circle.  All other triangles of the whole join points that are not yet surrounded by
    final ones; these few points are triangulated together, and of the result the triangles are taken that fill what the final ones leave
    open.  The tiles depend on the points only, not on the number of cores.  Should the parts not fit (points on one circle, say), Qhull
    does all points at once."""
    k = 0 if len(p) < 2 * TILE else int(round(np.log2(len(p) / TILE)))
    t = _in_tiles(p, k) if k else None
    if t is None:
        t = _turned(p, Delaunay(p, qhull_options=_QHULL).simplices.astype(np.int64))
    return t


def _peel(p, t):
    """A triangulation without the flat triangles between points on one straight side of the outline, and those triangles.  Their area
    is no more than rounding, so that even which way round they are is chance."""
    all_, where = t, np.arange(len(t))
    x = p[t]
    long2 = np.max([((x[:, i] - x[:, i - 1]) ** 2).sum(1) for i in range(3)], axis=0)
    flat = np.abs(_orient(p, t)) <= 1e-11 * long2
    while flat.any():
        n = len(p)
        a = np.sort(t, axis=1)
        b = np.concatenate([a[:, 0] * n + a[:, 1], a[:, 1] * n + a[:, 2], a[:, 0] * n + a[:, 2]])
        f = np.flatnonzero(flat)
        mine = np.stack([a[f, 0] * n + a[f, 1], a[f, 1] * n + a[f, 2], a[f, 0] * n + a[f, 2]], axis=1)
        q = np.unique(mine)
        c = np.bincount(np.searchsorted(q, b[_among(b, q)]), minlength=len(q))
        out = f[(c[np.searchsorted(q, mine)] == 1).any(axis=1)]                # on the outline
        if not len(out):
            break
        keep = np.ones(len(t), bool)
        keep[out] = False
        t, flat, where = t[keep], flat[keep], where[keep]
    gone = np.ones(len(all_), bool)
    gone[where] = False
    return t, all_[gone]


def _turned(p, t):
    neg = _orient(p, t) < 0
    t[neg] = t[neg][:, [0, 2, 1]]
    return t


def _in_tiles(p, k):
    def tile(part):
        i, (x0, y0, x1, y1) = part
        q = p.take(i, axis=0)
        try:
            t = Delaunay(q, qhull_options=_QHULL).simplices.astype(np.int64)
        except Exception:                          # (all on a line, say)
            return np.zeros((0, 3), np.int64), i
        t = _turned(q, t)
        a = q.take(t[:, 0], axis=0)
        b, c = q.take(t[:, 1], axis=0) - a, q.take(t[:, 2], axis=0) - a
        d = 2.0 * (b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0])
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            b2, c2 = (b * b).sum(1), (c * c).sum(1)
            ux, uy = (c[:, 1] * b2 - b[:, 1] * c2) / d, (b[:, 0] * c2 - c[:, 0] * b2) / d
            r = np.hypot(ux, uy) * (1 + 1e-9)
            x, y = a[:, 0] + ux, a[:, 1] + uy
            final = (x - r > x0) & (y - r > y0) & (x + r < x1) & (y + r < y1)
        n = len(q)
        loose = np.ones(n, bool)
        loose[t[final]] = False
        loose[t[~final]] = True
        e = np.minimum(t, np.roll(t, -1, axis=1)) * n + np.maximum(t, np.roll(t, -1, axis=1))      # the outer edges
        u, m = np.unique(e, return_counts=True)
        u = u[m == 1]
        loose[u // n] = True
        loose[u % n] = True
        return i[t[final]], i[loose]
    got = par.over(tile, _boxes(p, k))
    done = np.concatenate([g[0] for g in got])
    left = np.sort(np.concatenate([g[1] for g in got]))
    if len(left) < 3 or len(left) > 0.7 * len(p):
        return None
    q = p[left]
    t = triangulate(q) if 4 * TILE < len(left) < 0.5 * len(p) else _turned(q, Delaunay(q, qhull_options=_QHULL).simplices.astype(np.int64))
    t, flat = _peel(q, t)                                                     # (left out while the parts are fitted together)
    t, flat = left[t], left[flat]
    # the outline of the final triangles, as directed edges; beyond it lie the triangles to take
    n = len(p)
    key = lambda t: (t * n + np.roll(t, -1, axis=1)).reshape(-1)
    back = lambda e: (e % n) * n + e // n
    isleft = np.zeros(n, bool)
    isleft[left] = True
    near = done[isleft.take(done).any(axis=1)]                                # (only these can have an outer edge)
    e = np.sort(key(near))
    rim = e[~_among(back(e), e)]
    rim = rim[isleft[rim // n] & isleft[rim % n]]                             # edges inside, between near and the other final ones, drop out
    f = key(t)
    order = np.argsort(f, kind="stable")
    fs = f[order]
    at = lambda e: np.minimum(np.searchsorted(fs, e), len(fs) - 1)
    a, b = at(back(rim)), at(rim)
    beyond, within = fs[a] == back(rim), fs[b] == rim
    if not (beyond | within).all():                                           # an edge of the outline is missing
        return None                                                           # (beyond is not there where it is the hull of all points)
    side_in, side_out = order[b[within]] // 3, order[a[beyond]] // 3
    j = at(back(f))
    has = fs[j] == back(f)
    open_ = has & ~_among(f, np.sort(np.r_[rim, back(rim)]))
    g = sparse.coo_matrix((np.ones(int(open_.sum()), np.int8), (np.flatnonzero(open_) // 3, order[j[open_]] // 3)), shape=(len(t), len(t)))
    nc, lab = csgraph.connected_components(g, directed=False)
    take, drop = np.zeros(nc, bool), np.zeros(nc, bool)
    take[lab[side_out]] = True
    drop[lab[side_in]] = True
    if (take & drop).any() or not (take | drop).all():
        return None
    out = np.concatenate([done, t[take[lab]]])
    # Euler: a triangulation of n points with h of them on the hull has 2 n - h - 2 triangles
    hull = int((~has & take[lab][np.arange(len(f)) // 3]).sum()) + int((~beyond).sum())
    used = np.zeros(n, bool)
    used[out] = True
    if len(out) != 2 * int(used.sum()) - hull - 2:
        return None
    return np.concatenate([out, flat])


def _among(q, s):
    """Which of q are in the sorted s."""
    if not len(s):
        return np.zeros(len(q), bool)
    return s[np.minimum(np.searchsorted(s, q), len(s) - 1)] == q


def _slot(t, nb, u, v):
    """Edge slot of triangle u that faces triangle v."""
    return np.argmax(nb.take(u, axis=0) == v[:, None], axis=1)


def _corner(t, e, k):
    """t[e, k % 3] of a table with three columns."""
    return t.reshape(-1).take(3 * e + k % 3)


class KeptDelaunay:
    def __init__(self, p, max_rounds=60, exact=False):
        self.max_rounds = max_rounds
        self.exact = exact
        self.rebuilds = 0
        self.flips = 0
        self._rebuild(p)

    def _rebuild(self, p):
        _stop_check()
        _progress.detail("triangulating every point")
        t = triangulate(p)
        _progress.detail_done()
        _stop_check()
        self.tri = t
        self.n = len(p)
        self.nb = neighbours(t, self.n)
        self.rebuilds += 1
        self.touched = None                        # None: every triangle is new

    def update(self, p, tol=1e-12, checked=False, near=None):
        """Make the triangulation Delaunay again for the moved points p (same number of points).
        checked=True: the caller has made sure no triangle is inverted.  near: the triangles with a point that moved (None: any)."""
        if len(p) != self.n or (not checked and len(inverted(p, self.tri, self.exact))):
            self._rebuild(p)
            return
        t, nb = self.tri, self.nb
        def wrong(tt, kk):
            """Of these edges (sides kk of triangles tt), the ones to flip, with their four corners."""
            u = _corner(nb, tt, kk)
            ku = _slot(t, nb, u, tt)
            a, b, c = _corner(t, tt, kk), _corner(t, tt, kk + 1), _corner(t, tt, kk + 2)
            d = _corner(t, u, ku + 2)
            v = np.flatnonzero((_exact.in_circle(p, a, b, c, d) > 0) if self.exact else (_incircle(p, a, b, c, d) > tol))
            return tuple(x[v] for x in (tt, kk, u, ku, a, b, c, d))

        def every(s):                              # first every interior edge once
            tt, kk = np.nonzero(nb[s] > np.arange(s.start, s.stop)[:, None])
            return wrong(tt + s.start, kk)
        def some(near):                            # every interior edge of these, once
            mark = np.zeros(len(t), bool)
            mark[near] = True
            tt, kk = np.repeat(near, 3), np.tile(np.arange(3), len(near))
            u = nb[tt, kk]
            keep = (u >= 0) & (~mark[np.maximum(u, 0)] | (tt < u))
            return tt[keep], kk[keep]
        tt, kk = (None, None) if near is None else some(near)
        for _ in range(self.max_rounds):
            if tt is not None and len(tt) == 0:
                return
            _stop_check()
            tt, kk, u, ku, a, b, c, d = par.pick(every, len(t)) if tt is None else par.pick(lambda s: wrong(tt[s], kk[s]), len(tt))
            if not len(tt):
                return
            ids = np.arange(len(tt))
            first = np.full(len(t), len(tt), np.int64)
            np.minimum.at(first, tt, ids)
            np.minimum.at(first, u, ids)
            go = np.flatnonzero((first[tt] == ids) & (first[u] == ids))
            t1, k1, t2, k2 = tt[go], kk[go], u[go], ku[go]
            A, B, C, D = a[go], b[go], c[go], d[go]
            new1, new2 = np.c_[A, D, C], np.c_[D, B, C]
            ok = (_exact.side(p, *new1.T) > 0) & (_exact.side(p, *new2.T) > 0) if self.exact else (_orient(p, new1) > 0) & (_orient(p, new2) > 0)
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

    def drop(self, gone):
        """Leave out some triangles at the rim (a mask)."""
        num = np.cumsum(~gone) - 1
        num = np.r_[np.where(gone, -1, num), -1]    # (the last for "no neighbour", -1)
        self.tri, self.nb = self.tri[~gone], num[self.nb[~gone]]

    # -- changing the point set without a rebuild
    def insert(self, p, new, at):
        """Put new points in: each triangle that holds one is split in three, then edges are flipped.  at: for each a triangle to look from.
        A point waits when another one goes into the same triangle, when it lies on an edge, or outside the hull.  Returns the points (those
        put in at the end) and which of the new ones went in."""
        q, went = self._put(np.vstack([p, new]), len(p) + np.arange(len(new)), at, len(p))
        return q, went

    def whole(self, p):
        """Put in the points that the triangulation leaves out: where sizes differ by a factor of a million Qhull runs out of digits and drops
        some.  Returns how many are still out (those exactly on an edge or on another point)."""
        left = np.inf
        while True:
            out = np.ones(len(p), bool)
            out[self.tri] = False
            out = np.flatnonzero(out)
            if not len(out) or len(out) >= left:
                return len(out)
            left = len(out)
            c = p[self.tri].mean(axis=1)
            self._put(p, out, cKDTree(c).query(p[out])[1])

    def _put(self, q, num, at, first=None):
        """Points num of q put in (first: they are the last of q, and those that wait are left out of it)."""
        t, nb = self.tri, self.nb
        at, lost, on = np.array(at, np.int64), np.zeros(len(at), bool), np.zeros(len(at), bool)
        go = np.arange(len(at))                    # still on their way
        for _ in range(1000):
            if not len(go):
                break
            tt = t[at[go]]
            s = np.stack([_exact.side(q, tt[:, k], tt[:, (k + 1) % 3], num[go]) for k in range(3)], axis=1)
            k = s.argmin(axis=1)
            low = s[np.arange(len(go)), k]
            on[go] = low == 0
            go, k = go[low < 0], k[low < 0]
            n = nb[at[go], k]
            lost[go[n < 0]] = True
            go, n = go[n >= 0], n[n >= 0]
            at[go] = n
        lost[go] = True
        went = np.zeros(len(at), bool)
        i = np.flatnonzero(~lost & ~on)
        went[i[np.unique(at[i], return_index=True)[1]]] = True
        if not went.any():
            return q if first is None else q[:first], went
        at = at[went]
        g, m = len(at), len(t)
        v, q1, q2 = num[went] if first is None else first + np.arange(g), m + np.arange(g), m + g + np.arange(g)
        A, B, C = t[at].T
        N0, N1, N2 = nb[at].T
        t, nb = np.vstack([t, np.c_[B, C, v], np.c_[C, A, v]]), np.vstack([nb, np.c_[N1, q2, at], np.c_[N2, at, q1]])
        t[at], nb[at] = np.c_[A, B, v], np.c_[N0, q1, q2]
        piece = np.full(m, -1)
        piece[at] = np.arange(g)
        for mine, N, x, y in ((at, N0, A, B), (q1, N1, B, C), (q2, N2, C, A)):       # the edges x-y to the neighbours, themselves perhaps split
            j = np.flatnonzero(N >= 0)
            z = piece[N[j]]
            for other in (N[j], np.where(z >= 0, m + z, N[j]), np.where(z >= 0, m + g + z, N[j])):
                for k in range(3):
                    h = np.flatnonzero((t[other, k] == y[j]) & (t[other, (k + 1) % 3] == x[j]))
                    nb[other[h], k] = mine[j[h]]
                    nb[mine[j[h]], 0] = other[h]
        p = q if first is None else np.vstack([q[:first], q[first:][went]])
        self.tri, self.nb, self.n, self.touched = t, nb, len(p), None
        self.update(p, checked=True, near=np.r_[at, q1, q2])
        return p, went

    # -- (density control)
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
        self.kept = np.ones(self.n, bool)          # which points stay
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
        self.kept = ~drop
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

        def some(s):
            tt, kk = np.nonzero((nb[s] < 0) | (nb[s] > np.arange(s.start, s.stop)[:, None]))
            tt += s.start
            other = _corner(nb, tt, kk)
            sel = keep.take(tt) | ((other >= 0) & keep.take(np.maximum(other, 0)))
            tt, kk = tt[sel], kk[sel]
            return np.c_[_corner(t, tt, kk), _corner(t, tt, kk + 1)]
        return par.pick(some, len(t))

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
