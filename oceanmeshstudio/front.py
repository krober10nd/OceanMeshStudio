"""The first points of a mesh, laid in rows that advance from the shoreline and the constraints (an advancing front).

Points strewn by chance and then pushed about settle with three in ten nodes having five or seven neighbours, and moving them cannot mend
that.  Points laid row upon row have six from the start.  Each new point goes over the middle of an edge that is finished on one side, at the height the
size function asks for, but no farther than the centre of the circle through the element there; so the triangulation stays Delaunay
and the sizes are followed (Rebay 1993, Erten and Ungor 2009, Engwirda and Ivers 2016).  No point is ever added only for an
element's shape: that would make edges shorter than asked for, and with them the time step.

    first_row(domain, size, fixed)                     # nodes along the domain's boundary
    p, facts = fill(domain, size, fixed, lined)        # fixed points, the boundary's nodes and all others

Only the front is worked on, in tiles by helper programs, after SeismicMesh (Roberts, Gioria and Pringle 2021): a tile gets the live points in its box, HALO rows
of its neighbours' and the finished points round it, advances ROWS rows and gives back its new points in the box.  What it cannot know
comes nearer by a row at a time and does not reach the box.  The tiles are then cut elsewhere.  They depend on the points alone, so the
result is the same for any number of cores.  Every new point is checked against every point there is: no two come too near, so the front ends.

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree

from . import crew
from . import parallel as par
from . import progress as _progress
from . import tiles
from .cancel import check as _stop_check
from .contour import link_segments
from .delaunay import KeptDelaunay, triangulate

HEIGHT = math.sqrt(3) / 2                # of an equilateral triangle
LARGE = 1.35                             # an element this much larger than asked for is not finished
APART = 0.72                             # no point nearer to another, in local sizes
SHORE = 0.45                             # nor to the boundary
JOINED = 1.6                             # two neighbours on a line are joined by an edge up to this length
CORNER = 40.0                            # degrees: a shoreline turning more within an element's length keeps a node there
FINE = 0.25                              # sizes along a line are looked up in steps of this many local sizes
CROWD = 0.8                              # nodes on one shoreline no nearer than this
MIDSTREAM = 0.6                          # a point between two banks is at least this many sizes from their nodes
PUSHED = 0.4                             # after the forces: two points nearer than this are one
BANKS = 0.25                             # two nodes face each other across water or land when the middle is this far from the shore, in their distance
THIN = 0.05                              # and in local sizes: what is narrower than twice this is one line
TILE = 1500                              # live points of its own in a tile
AROUND = 3.0                             # sizes round a live point within which every point goes along
ROWS, HALO, BEHIND = 8, 11.0, 4.0        # rows a tile advances; rows of its neighbours' front it is given; and finished points beyond those
GHOSTS = 8                               # points far outside, so that all others are inside the hull


# ----------------------------------------------------------------------------- choosing among points that are too near each other
def _chosen(X, reach, rank, unless=None):
    """Of points nearer to each other than the smaller of their reaches the one of lowest rank, as if taken one by one in order of rank (then place).
    unless(a, b): which of these pairs may stay."""
    n = len(X)
    if n < 2:
        return np.ones(n, bool)
    order = np.lexsort((X[:, 1], X[:, 0], rank))
    no = np.empty(n, np.int64)
    no[order] = np.arange(n)
    tree, i, k, first, second = cKDTree(X), np.arange(n), 8, [], []
    while len(i):                                             # every pair that is too near: more neighbours where all those seen are
        k = min(k, n)
        d, j = tree.query(X[i], k=k)
        near = d < reach[i][:, None]
        full = near[:, -1] & (k < n)
        near[full] = False
        a, b = np.repeat(i, near.sum(axis=1)), j[near]
        ok = (a != b) & (np.hypot(*(X[a] - X[b]).T) < reach[b])
        first.append(a[ok])
        second.append(b[ok])
        i, k = i[full], 3 * k
    a, b = np.concatenate(first), np.concatenate(second)
    if unless is not None and len(a):
        stay = unless(np.minimum(a, b), np.maximum(a, b))
        a, b = a[~stay], b[~stay]
    a, b = a[no[b] < no[a]], b[no[b] < no[a]]                 # b comes before a
    state = np.zeros(n, np.int8)                              # 0 open, 1 taken, 2 left out
    while len(a):
        waits = np.zeros(n, bool)
        waits[a] = True
        state[(state == 0) & ~waits] = 1
        state[a[state[b] == 1]] = 2
        go = (state[a] == 0) & (state[b] == 0)
        a, b = a[go], b[go]
    return state != 2


class _Points:
    """All points so far, for asking what is near: search trees of growing size, so that adding points stays cheap."""

    def __init__(self, p):
        self.n, self.trees = 0, []
        self.add(p)

    def add(self, q):
        if not len(q):
            return
        self.trees.append((self.n, cKDTree(q)))
        self.n += len(q)
        while len(self.trees) > 1 and self.trees[-1][1].n * 2 > self.trees[-2][1].n:
            (_, b), (at, a) = self.trees.pop(), self.trees.pop()
            self.trees.append((at, cKDTree(np.vstack([a.data, b.data]))))

    def nearest(self, X, within=np.inf):
        """Distance to the nearest and its number (infinity and -1 when none is within that far)."""
        d, i = np.full(len(X), np.inf), np.full(len(X), -1)
        for at, t in self.trees:
            e, j = t.query(X, distance_upper_bound=within, workers=par.workers(len(X)))
            s = e < d
            d[s], i[s] = e[s], at + j[s]
        return d, i


# ----------------------------------------------------------------------------- the boundary's nodes
def _chains(A, B, tol):
    """The segments A-B joined to lines, end to end: [(points, closed)]."""
    n = len(A)
    if not n:
        return []
    same = (np.abs(B[:-1] - A[1:]) <= tol).all(axis=1)       # (most follow each other already)
    start = np.r_[0, np.flatnonzero(~same) + 1]
    end = np.r_[start[1:], n]
    out, loose = [], []
    for s, e in zip(start.tolist(), end.tolist()):
        q = np.vstack([A[s:e], B[e - 1:e]])
        if len(q) > 3 and (np.abs(q[0] - q[-1]) <= tol).all():
            out.append(q)
        else:
            loose.append((s, e))
    if loose:                                                  # pieces that begin and end elsewhere: joined by their ends
        ends = {}
        S = np.array([[A[s], B[e - 1]] for s, e in loose])
        for i, (x, y) in enumerate(np.round(S.reshape(-1, 4)[:, :] / tol).astype(np.int64).reshape(-1, 2, 2).tolist()):
            ends.setdefault((tuple(x), tuple(y)), []).append((i, False))
            ends.setdefault((tuple(y), tuple(x)), []).append((i, True))
        used = np.zeros(len(loose), bool)
        for line in link_segments(S, tol=tol):
            key = [tuple(k) for k in np.round(line / tol).astype(np.int64).tolist()]
            q = []
            for x, y in zip(key[:-1], key[1:]):
                i, back = next(((i, b) for i, b in ends.get((x, y), []) if not used[i]), (None, None))
                if i is None:
                    continue
                used[i] = True
                s, e = loose[i]
                piece = np.vstack([A[s:e], B[e - 1:e]])
                q.append((piece[::-1] if back else piece)[1 if q else 0:])
            if q:
                out.append(np.vstack(q))
    return [(q, bool((np.abs(q[0] - q[-1]) <= 2 * tol).all())) for q in out if len(q) > 1]


def _in_steps(q, size, h0):
    """A line with more points on it, no farther apart than FINE of the size there, and the sizes.  The steps go by the size at each place, not by the
    smallest of the domain: a coast in mid-ocean would need millions of steps of a harbor's size.  Sizes change slowly along a line, so what lies
    between two points that near each other has nearly their size."""
    h = np.maximum(size(q), h0)
    while True:
        d = np.hypot(*np.diff(q, axis=0).T)
        k = np.ceil(d / (FINE * np.minimum(h[1:], h[:-1])) - 1e-9)
        if not (k > 1).any():
            return q, h
        k = np.clip(k, 1, 16).astype(np.int64)                 # a few at a time: farther along the sizes may be larger
        i = np.repeat(np.arange(len(k)), k)
        f = (np.arange(len(i)) - np.repeat(np.cumsum(k) - k, k)) / k[i]
        at = np.r_[np.cumsum(k) - k, len(i)]                   # where the points there already go
        new = np.vstack([q[i] + f[:, None] * (q[i + 1] - q[i]), q[-1:]])
        g = np.empty(len(new))
        fresh = np.ones(len(new), bool)
        fresh[at] = False
        new[at], g[at] = q, h
        if fresh.any():
            g[fresh] = np.maximum(size(new[fresh]), h0)
        q, h = new, g


def _spaced(line, closed, size, h0):
    """Nodes along one line, which of them are at corners, and its length in elements."""
    seg = np.hypot(*np.diff(line, axis=0).T)
    ok = np.r_[True, seg > 0]
    line, seg = line[ok], seg[seg > 0]
    if len(line) < 2:
        return np.zeros((0, 2)), np.zeros(0, bool), 0.0
    q, h = _in_steps(line, size, h0)
    d = np.hypot(*np.diff(q, axis=0).T)
    u = np.r_[0.0, np.cumsum(0.5 * (1 / h[1:] + 1 / h[:-1]) * d)]
    U = float(u[-1])
    if U <= 0:
        return np.zeros((0, 2)), np.zeros(0, bool), 0.0

    def at(v):
        v = np.mod(v, U) if closed else np.clip(v, 0, U)
        return np.c_[np.interp(v, u, q[:, 0]), np.interp(v, u, q[:, 1])]
    # corners as an element sees them: how much the line turns from half a size before to half a size after
    a, b = q - at(u - 0.5), at(u + 0.5) - q
    turn = np.degrees(np.abs(np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], (a * b).sum(1))))
    if closed:
        turn[-1] = -1.0
    else:
        turn[[0, -1]] = 360.0
    c = np.flatnonzero(turn > CORNER)
    sharp = len(c) > 0
    if len(c):                                                 # the sharpest first, none nearer than an element's length to it along the line
        w = 2 * np.pi * u[c] / U if closed else None
        R = U / (2 * np.pi)
        X = np.c_[R * np.cos(w), R * np.sin(w)] if closed else np.c_[u[c], np.zeros(len(c))]
        c = np.sort(c[_chosen(X, np.full(len(c), CROWD), -turn[c])])
    if closed:
        if not len(c):
            c = np.array([int(np.argmax(turn))])
        s = u[c]
        gap = np.diff(np.r_[s, s[0] + U])
        n = np.maximum(1, np.round(gap)).astype(np.int64)
        if n.sum() < 3:                                        # an island keeps three
            s, gap, n = s[:1], np.array([U]), np.array([3])
    else:
        s, gap = u[c][:-1], np.diff(u[c])
        n = np.maximum(1, np.round(gap)).astype(np.int64)
    j = np.repeat(np.arange(len(s)), n)
    k = np.arange(len(j)) - np.repeat(np.cumsum(n) - n, n)
    v, corner = s[j] + gap[j] * k / n[j], (k == 0) & sharp
    if not closed:
        v, corner = np.r_[v, U], np.r_[corner, True]
    return at(v), corner, U


def first_row(domain, size, fixed=None):
    """Nodes along the whole boundary of the domain, spaced by the size function, with one at every corner sharper than CORNER that an element
    can show.  Of two that are too near each other on one stretch of shoreline one is left out (corners stay first), also where the shorelines of two nests
    lie on top of each other, and those too near a fixed point.  Opposite banks, with water or land between them, both keep theirs."""
    h0 = size.h0
    got = []
    for line, closed in _chains(np.asarray(domain.A, float), np.asarray(domain.B, float), 1e-6 * h0):
        _stop_check()
        got.append(_spaced(line, closed, size, h0) + (closed,))
    got = sorted((g for g in got if len(g[0])), key=lambda g: -g[2])                 # the longest lines first
    if not got:
        return np.zeros((0, 2))
    q, corner = np.vstack([g[0] for g in got]), np.concatenate([g[1] for g in got])
    n = np.array([len(g[0]) for g in got])
    line, place = np.repeat(np.arange(len(got)), n), np.arange(len(q))
    ends = np.concatenate([np.isin(np.arange(k), [] if g[3] else [0, k - 1]) for k, g in zip(n.tolist(), got)])               # of open lines
    small = np.repeat([g[3] and len(g[0]) <= 3 and g[2] >= 1.5 for g in got], n)              # (an island that three edges of half a size can show keeps its nodes)
    h = np.maximum(size(q), h0)
    if fixed is not None and len(fixed):
        ok = cKDTree(fixed).query(q, workers=par.workers(len(q)))[0] > CROWD * h
        q, corner, line, place, small, ends, h = q[ok], corner[ok], line[ok], place[ok], small[ok], ends[ok], h[ok]

    def apart(a, b):
        same = line[a] == line[b]
        stay = same & small[a]
        far = np.flatnonzero(~(same & (np.abs(place[a] - place[b]) <= 3)) & ~(ends[a] & ends[b]))          # (two loose ends are one corner)
        d = np.hypot(*(q[a[far]] - q[b[far]]).T)
        off = np.abs(domain.sdf(0.5 * (q[a[far]] + q[b[far]])))                      # between opposite banks half of d; on one shore nothing,
        stay[far] |= (off > BANKS * d) & (off > THIN * np.minimum(h[a[far]], h[b[far]]))   # or as little as two drawings of it differ
        return stay
    return q[_chosen(q, CROWD * h, place + len(q) * 4.0 * ~corner, apart)]


def spare(domain, size, p, held):
    """Which points are too much: of two nearer than PUSHED sizes one goes, unless they face each other across water or land.  The forces leave such pairs
    on a crooked shore, where nodes that left the water are put back at nearly the same place.  The first `held` points always stay."""
    h = np.maximum(size(p), size.h0)
    d = cKDTree(p).query(p, k=2, workers=par.workers(len(p)))[0][:, 1]
    i = np.flatnonzero(d < PUSHED * h)
    gone = np.zeros(len(p), bool)
    if len(i):
        q, hq = p[i], h[i]

        def apart(a, b):
            s = np.hypot(*(q[a] - q[b]).T)
            off = np.abs(domain.sdf(0.5 * (q[a] + q[b])))
            both = np.abs(domain.sdf(q)) < 1e-3 * hq                                  # (on the shore, that is)
            return both[a] & both[b] & (off > BANKS * s) & (off > THIN * np.minimum(hq[a], hq[b])) | (i[a] < held) & (i[b] < held)
        gone[i] = ~_chosen(q, PUSHED * hq, np.where(i < held, 0, i), apart)
        gone[:held] = False
    return gone


# ----------------------------------------------------------------------------- the front in one tile
def _circles(p, t):
    """Centres and radii of the circles through triangles."""
    a = p.take(t[:, 0], axis=0)
    b, c = p.take(t[:, 1], axis=0) - a, p.take(t[:, 2], axis=0) - a
    w = 2 * (b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0])
    b2, c2 = (b * b).sum(1), (c * c).sum(1)
    w = np.where(np.abs(w) < 1e-300, 1e-300, w)
    u = np.c_[c[:, 1] * b2 - b[:, 1] * c2, b[:, 0] * c2 - c[:, 0] * b2] / w[:, None]
    return a + u, np.hypot(u[:, 0], u[:, 1])


class _Front:
    """Points, their sizes and triangulation, and what of it is still too large."""

    def __init__(self, domain, size, p, h, live, lined):
        self.domain, self.size = domain, size
        lo, hi = p.min(axis=0), p.max(axis=0)
        mid, far = 0.5 * (lo + hi), 1.5 * float((hi - lo).max()) + 1.5 * float(h.max())         # (no farther than needed: farther out digits are lost)
        w = 2 * np.pi * np.arange(GHOSTS) / GHOSTS + 0.1
        none = np.zeros(GHOSTS, bool)
        self.p = np.vstack([mid + far * np.c_[np.cos(w), np.sin(w)], p])
        self.h = np.r_[np.zeros(GHOSTS), h]
        self.live, self.lined = np.r_[none, live], np.r_[none, lined]
        self.T = KeptDelaunay(self.p, exact=True)
        self.T.whole(self.p)
        self.lo, self.hi = lo, hi
        self.look()

    def look(self):
        """Which elements are too large, and a point for each edge finished on one side."""
        p, h, T, t, nb = self.p, self.h, self.T, self.T.tri, self.T.nb
        real = t >= GHOSTS
        whole = real.all(axis=1)
        self.centre, self.radius = _circles(p, t)
        self.large = large = ~whole | (self.radius * math.sqrt(3) > LARGE * h.take(t).mean(axis=1))
        i = np.flatnonzero(large & (real.sum(axis=1) >= 2) & self.live.take(t).any(axis=1))
        k = np.tile(np.arange(3), len(i))
        i = np.repeat(i, 3)
        a, b = t[i, k], t[i, (k + 1) % 3]
        ok = (a >= GHOSTS) & (b >= GHOSTS) & (self.live[a] | self.live[b])
        i, k, a, b = i[ok], k[ok], a[ok], b[ok]
        e = p[b] - p[a]
        L, he = np.hypot(e[:, 0], e[:, 1]), 0.5 * (h[a] + h[b])
        n = nb[i, k]
        done = (n < 0) | ~large[np.maximum(n, 0)]
        line = self.lined[a] & self.lined[b] & (L < JOINED * he)          # along the shore and constraints on both sides
        ok = (done & (L < 2.2 * he)) | line
        i, a, b, e, L, he = i[ok], a[ok], b[ok], e[ok], L[ok], he[ok]
        up = np.c_[-e[:, 1], e[:, 0]] / np.maximum(L, 1e-300)[:, None]
        m = 0.5 * (p[a] + p[b])
        cap = np.where(whole[i], ((self.centre[i] - m) * up).sum(axis=1), np.inf)
        ok = cap > 0
        i, a, b, L, he, up, m, cap = i[ok], a[ok], b[ok], L[ok], he[ok], up[ok], m[ok], cap[ok]
        x, hx = m + HEIGHT * he[:, None] * up, he
        for _ in range(2):
            hx = 0.5 * he + 0.5 * self.size(x) if len(x) else he
            x = m + np.minimum(HEIGHT * hx, cap)[:, None] * up
        ok = self.domain.sdf(x) < -SHORE * hx if len(x) else np.zeros(0, bool)
        self.at, self.a, self.b, self.x, self.hx, self.rank = i[ok], a[ok], b[ok], x[ok], hx[ok], np.abs(np.log(L / he))[ok]

    def _clear(self, x, h, rank):
        """The numbers of those that have room, the best first where two are too near."""
        d = cKDTree(self.p[GHOSTS:]).query(x)[0] if len(x) else np.zeros(0)
        i = np.flatnonzero(d > APART * h)
        if len(i):
            i = i[~self._in_the_way(x[i])]
        return i[_chosen(x[i], APART * h[i], rank[i])]

    def _in_the_way(self, x):
        """Points in the circle that has an edge of a line as its diameter: without any there the edge is in the Delaunay triangulation."""
        t = self.T.tri
        a, b = t.reshape(-1), np.roll(t, -1, axis=1).reshape(-1)
        s = np.flatnonzero(self.lined[a] & self.lined[b] & (a < b))
        a, b = a[s], b[s]
        L, he = np.hypot(*(self.p[a] - self.p[b]).T), 0.5 * (self.h[a] + self.h[b])
        s = (L < JOINED * he) & (L > APART * he * 1.35)               # (over shorter ones there is no room anyway)
        if not s.any():
            return np.zeros(len(x), bool)
        m, r = 0.5 * (self.p[a[s]] + self.p[b[s]]), 0.5 * L[s]
        d, j = cKDTree(m).query(x, k=min(3, len(m)), distance_upper_bound=float(r.max()))
        d, j = d.reshape(len(x), -1), j.reshape(len(x), -1)
        return (d < np.r_[r, 0.0][j]).any(axis=1)

    def row(self):
        """One more row; False when nothing has room."""
        first = np.lexsort((self.x[:, 1], self.x[:, 0], self.rank, self.at))              # one for each element
        first = first[np.unique(self.at[first], return_index=True)[1]]
        at, x, h = self.at[first], self.x[first], self.hx[first]
        s = self._clear(x, h, self.rank[first])
        at, x = at[s], x[s]
        if not len(s):                                                                      # fronts have met: the middle of what is still too large
            i = np.flatnonzero(self.large & (self.T.tri >= GHOSTS).all(axis=1) & self.live.take(self.T.tri).any(axis=1))
            c = self.centre[i]
            ok = (c >= self.lo).all(axis=1) & (c <= self.hi).all(axis=1)
            i, c = i[ok], c[ok]
            if not len(i):
                return False
            h = self.size(c)
            ok = (self.radius[i] < 6 * h) & (self.domain.sdf(c) < -SHORE * h)
            i, c, h = i[ok], c[ok], h[ok]
            s = self._clear(c, h, -self.radius[i] / h)
            at, x = i[s], c[s]
            if not len(s):
                return False
        n = len(self.p)
        self.p, went = self.T.insert(self.p, x, at)
        if not went.any():
            return False
        self.h = np.r_[self.h, self.size(self.p[n:])]
        self.live = np.r_[self.live, np.ones(len(self.p) - n, bool)]
        self.lined = np.r_[self.lined, np.zeros(len(self.p) - n, bool)]
        self.look()
        return True


def _tile(a):
    """ROWS rows in one tile (what a helper program does): its new points and their sizes, and which points are live."""
    domain, size = crew.shared(a["ref"])
    n0 = GHOSTS + len(a["p"])
    F = _Front(domain, size, a["p"], a["h"], a["live"], a["lined"])
    for _ in range(ROWS):
        if not F.row():
            break
    t = F.T.tri
    live = np.zeros(len(F.p), bool)
    live[F.a] = live[F.b] = True
    small = np.zeros(len(F.p), bool)
    small[t[~F.large]] = True
    alone = np.zeros(len(F.p), bool)
    alone[GHOSTS:n0] = a["fixed"]
    live |= alone & ~small                                                                   # (a fixed point no front has reached yet)
    x0, y0, x1, y1 = a["box"]
    own = (F.p[:, 0] >= x0) & (F.p[:, 0] < x1) & (F.p[:, 1] >= y0) & (F.p[:, 1] < y1)
    new = np.flatnonzero(own[n0:]) + n0
    old = slice(GHOSTS, n0)
    return F.p[new], F.h[new], live[new], live[old], own[old]


# ----------------------------------------------------------------------------- the whole front
def _round(p, h, live):
    """The numbers of all points within AROUND sizes of a live one.  With these a live point sees everything there is where its next point could go, so
    the first row of a tile never lands in water that is filled already: each turn either adds points or leaves fewer live."""
    q, hq = p[live], h[live]
    d, j = cKDTree(q).query(p, distance_upper_bound=AROUND * float(hq.max()) * (1 + 1e-9), workers=par.workers(len(p)))
    near = np.isfinite(d)
    near[near] = d[near] < AROUND * np.maximum(hq[j[near]], h[near])
    return np.flatnonzero(near | live)


def _midstream(domain, size, p, line, edges, every):
    """Points in the middle of channels a little wider than an element.  A triangle from bank to bank there has the size asked for, so the front is done with
    it, but with nodes on the banks only the channel carries next to nothing.  It gets a point at the centre of its circle where that is clear of the
    banks' nodes.  line: the numbers of the points on the shore and on constraint lines; edges: those of the constraint lines."""
    if len(line) < 4:
        return np.zeros((0, 2))
    q = p[line]
    t = triangulate(q)
    with np.errstate(over="ignore", invalid="ignore"):
        c, r = _circles(q, t)
        near = ((c >= q.min(axis=0)) & (c <= q.max(axis=0))).all(axis=1)          # (the circles of flat ones have no centre to speak of)
    t, c, r = t[near], c[near], r[near]
    h = np.maximum(size(c), size.h0)
    ok = (r > MIDSTREAM * h) & (r < 1.5 * h)
    t, c, r, h = t[ok], c[ok], r[ok], h[ok]
    ok = (domain.sdf(c) < -0.4 * h) & (every.nearest(c)[0] > r * (1 - 1e-6)) if len(c) else np.zeros(0, bool)      # (no other point in the circle: a triangle of the whole, too)
    t, c, r, h = t[ok], c[ok], r[ok], h[ok]
    if not len(t):
        return c
    # how many of its sides run along the shore or a line: two in a corner, one or none across a channel
    key = lambda a, b: np.minimum(a, b).astype(np.int64) * len(p) + np.maximum(a, b)
    kept = key(edges[:, 0], edges[:, 1]) if edges is not None and len(edges) else np.zeros(0, np.int64)
    along = np.zeros(len(t), int)
    for k in range(3):
        a, b = t[:, k], t[:, (k + 1) % 3]
        along += (domain.sdf(0.5 * (q[a] + q[b])) > -0.15 * h) | np.isin(key(line[a], line[b]), kept)
    c, h = c[along < 2], h[along < 2]
    return c[_chosen(c, MIDSTREAM * h, np.arange(len(c)))]


def fill(domain, size, fixed=None, lined=None, max_nodes=8_000_000, say=None, edges=None, show=None):
    """Points for the whole domain: the fixed ones first (lined: which of them lie on constraint or weir lines, edges: those lines' edges, by number), then the boundary's nodes, then row
    upon row.  show(points) is given them after every turn.  Returns them and {boundary, turns, tiles}."""
    from .meshgen import _lean
    fixed = np.zeros((0, 2)) if fixed is None else np.asarray(fixed, float).reshape(-1, 2)
    lined = np.zeros(len(fixed), bool) if lined is None else np.asarray(lined, bool)
    _progress.detail("spacing nodes along the shoreline")
    edge = first_row(domain, size, fixed)
    _progress.detail_done()
    facts = {"boundary": len(edge), "turns": 0, "tiles": 0}
    p = np.vstack([fixed, edge])
    if not len(p):
        return p, facts
    lined = np.r_[lined, np.ones(len(edge), bool)]
    held = np.arange(len(p)) < len(fixed)
    h = size(p)
    live, idle = np.ones(len(p), bool), 0
    every = _Points(p)
    many = max(2, int(math.ceil(len(p) / TILE)))
    with crew.Shared((domain, size), many if len(p) > 4 * TILE else 1, _lean) as shared:
        while live.any():
            _stop_check()
            facts["turns"] += 1
            K = _round(p, h, live)
            q, hq, lq = p.take(K, axis=0), h.take(K), live.take(K)

            def task(part):
                i, box, _ = part
                d = tiles.away(q.take(i, axis=0), box) / hq.take(i)
                k = K.take(i)
                return k, dict(ref=shared.ref, p=p.take(k, axis=0), h=h.take(k), box=box, live=lq.take(i) & (d <= HALO), lined=lined.take(k), fixed=held.take(k))
            jobs = par.over(task, tiles.cuts(q, TILE, facts["turns"], (HALO + BEHIND) * hq, own=lq))
            facts["tiles"] += len(jobs)
            got = shared.each("oceanmeshstudio.front:_tile", [j for _, j in jobs])
            still = np.zeros(len(p), bool)
            for (k, _), g in zip(jobs, got):
                still[k[g[4]]] = g[3][g[4]]
            x, hx, lx = (np.concatenate([g[c] for g in got]) for c in range(3))
            if not len(x):
                break
            d, j = every.nearest(x, float(hx.max()))
            bad = d < 0.98 * APART * np.minimum(hx, h[j])
            ok = ~bad
            ok[ok] = _chosen(x[ok], 0.98 * APART * hx[ok], np.arange(int(ok.sum())))                    # where two tiles met
            if not ok.all():                                                                             # what is round them has to be looked at again
                gone = cKDTree(x[~ok])
                for y, hy, l in ((p, h, still), (x, hx, lx)):
                    l |= gone.query(y, workers=par.workers(len(y)))[0] < 2.2 * hy
            idle = 0 if ok.any() else idle + 1
            if idle > 2:                                                                             # (cut three ways, and nothing fitted)
                break
            every.add(x[ok])
            m = int(ok.sum())
            p, h = np.vstack([p, x[ok]]), np.r_[h, hx[ok]]
            live = np.r_[still, lx[ok]]
            lined, held = np.r_[lined, np.zeros(m, bool)], np.r_[held, np.zeros(m, bool)]
            if len(p) > max_nodes:
                raise ValueError(f"more than {max_nodes:,} nodes would be generated; raise h0 or max_el")
            if say is not None:
                say(len(p))
            if show is not None:
                show(p)
    line = np.flatnonzero(lined)
    for _ in range(3):
        x = _midstream(domain, size, p, line, edges, every)
        if not len(x):
            break
        every.add(x)
        p = np.vstack([p, x])
    return p, facts
