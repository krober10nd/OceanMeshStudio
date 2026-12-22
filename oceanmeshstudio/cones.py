"""Joining the sizes of nests so that no size changes faster than a chosen rate.

What is built.  Each nest q has its own sizes A_q, already limited to its gradation g_q.  Around every finer nest c, sizes
grow outwards from its edge at the rate r_c (Nest.transition; by default the gradation of the nest around it).  With v the
sizes on a nest's edge, the size at a place x in nest q is

    S(x) = min( A_q(x),  min over the edges of the finer nests c in q of  v_c(y) + r_c |x - y|,
                         min over q's own edge of                          v_q(y) + g_q |x - y| )

and v, on every edge, is S itself seen from both sides: the smallest of all of these, repeated until it no longer changes.

Why it is smooth.  Each term is a cone (or a graded field), which changes by at most its rate per metre.  The smallest of
functions that change at most at a rate k does so too:  S(a) <= f(a) <= f(b) + k |a - b| = S(b) + k |a - b|, f being the one
that is smallest at b.  On an edge the two sides have the same value v, so the same holds along any path that crosses it.
Therefore |S(a) - S(b)| <= k |a - b| for any two places, with k the largest of the rates met on the way, and S is the largest
such field that is nowhere above the sizes asked for: nothing is made finer than it must be.  Neighbouring elements then
differ by about the fraction k at most, however large the step between the nests.

How it is held.  Near the edge of a finer nest S is kept on tiles of its own cell size, then on tiles of twice, four times ...
that, each used while its cells are at most half an element wide, so the growth is resolved from the first element on.  Towards
the outer side of the tiles the values pass over to those of the coarser cells beyond, so S has no step there either.

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np

from . import parallel as par
from .domain import inpoly
from .grid import Grid

T = 32                                      # cells along a tile
LOWERED = 0.995                             # an edge value this far below a nest's own size is carried into the nest


class Cones:
    """The smallest of v(y) + rate |x - y| over the places y on some segments, v running evenly from va to vb along each."""

    def __init__(self, A, B, va, vb, rate, spacing):
        self.seg = np.asarray(A, float).reshape(-1, 2), np.asarray(B, float).reshape(-1, 2), np.asarray(va, float), np.asarray(vb, float)
        self.rate, self.spacing = float(rate), float(spacing)
        self._thin = {}

    def __len__(self):
        return len(self.seg[2])

    def thinned(self, spacing):
        """Fewer, longer segments for places a long way off."""
        m = 2 ** int(math.log2(max(1.0, spacing / self.spacing)))
        A, B, va, vb = self.seg
        if m == 1 or len(va) < 64:
            return self.seg
        if m not in self._thin:
            new = np.r_[True, np.any(A[1:] != B[:-1], axis=1)]           # where another line starts
            run = np.cumsum(new) - 1
            first = np.flatnonzero(new)
            head = np.flatnonzero((np.arange(len(va)) - first[run]) % m == 0)
            tail = np.r_[head[1:], len(va)] - 1
            low = np.minimum.reduceat(np.minimum(va, vb), head)
            f = np.minimum(0, low - np.minimum(va[head], vb[tail]))       # a dip inside a longer segment is kept
            self._thin[m] = A[head], B[tail], va[head] + f, vb[tail] + f
        return self._thin[m]

    def _blocks(self, P, cuts, seg, cap):
        """The cones at compact groups of places, P[cuts[i]:cuts[i + 1]]; inf where none of them is below the group's cap.
        Many small groups are worked out in one go: large arrays leave the other cores free, small ones do not."""
        A, B, va, vb = seg
        r = self.rate
        head, count = cuts[:-1], np.diff(cuts)
        lo, hi = np.minimum.reduceat(P, head, axis=0), np.maximum.reduceat(P, head, axis=0)
        c, rho = 0.5 * (lo + hi), 0.5 * np.hypot(*(hi - lo).T)
        U = B - A
        L = np.hypot(U[:, 0], U[:, 1])
        D = r * np.hypot(0.5 * (A[:, 0] + B[:, 0]) - c[:, 0, None], 0.5 * (A[:, 1] + B[:, 1]) - c[:, 1, None])
        least, most = np.minimum(va, vb) + D - 0.5 * r * L, 0.5 * (va + vb) + D        # at c, for each group and segment
        some = least <= most.min(axis=1)[:, None] + (2 * r * (1 + 1e-9)) * rho[:, None]
        some[least.min(axis=1) - r * rho * (1 + 1e-9) >= cap] = False
        out = np.full(len(P), np.inf)
        of, near = np.nonzero(some)                                    # the segments that matter to each group
        if not len(of):
            return out
        m = np.bincount(of, minlength=len(count))
        first = np.cumsum(m) - m
        U, lean_m = U / np.maximum(L, 1e-300)[:, None], (vb - va) / np.maximum(L, 1e-300)
        lean = np.where(np.abs(lean_m) < r, lean_m / np.sqrt(np.maximum(r * r - lean_m * lean_m, 1e-300)), np.sign(lean_m) * 1e30)
        pairs = np.cumsum(m * count)
        a = 0
        while a < len(count):                                          # so many pairs of a place and a segment at a time
            b = max(a + 1, int(np.searchsorted(pairs, (pairs[a - 1] if a else 0) + 100_000, side="right")))
            g = a + np.flatnonzero(m[a:b])
            a = b
            if not len(g):
                continue
            n = count[g]
            q = np.repeat(head[g] - (np.cumsum(n) - n), n) + np.arange(int(n.sum()))        # the places
            k = np.repeat(m[g], n)                                                           # their number of segments
            start = np.cumsum(k) - k
            s = near.take(np.repeat(np.repeat(first[g], n) - start, k) + np.arange(int(k.sum())))
            x, y = np.repeat(P[q, 0], k) - A[:, 0].take(s), np.repeat(P[q, 1], k) - A[:, 1].take(s)
            ux, uy = U[:, 0].take(s), U[:, 1].take(s)
            along, off = x * ux + y * uy, np.abs(y * ux - x * uy)
            at = np.minimum(np.maximum(along - lean.take(s) * np.maximum(off, 1e-12), 0), L.take(s))      # the place on the segment that gives the least
            out[q] = np.minimum.reduceat(va.take(s) + lean_m.take(s) * at + r * np.hypot(off, along - at), start)
        return out

    def below(self, P, values, spacing=None):
        """values, lowered to the cones where they are lower."""
        P, out = np.asarray(P, float), np.array(values, float)
        if not len(P) or not len(self):
            return out
        seg = self.thinned(0.5 * spacing) if spacing else self.seg
        span = np.ptp(P, axis=0).max()
        side = max(span / max(1.0, math.sqrt(len(P) / 150)), 1e-9)
        b = np.floor((P - P.min(axis=0)) / side).astype(np.int64)
        key = b[:, 0] * (b[:, 1].max() + 1) + b[:, 1]
        order = np.argsort(key, kind="stable")
        cuts = np.r_[0, np.flatnonzero(np.diff(key[order])) + 1, len(P)]

        Q, caps = P[order], np.maximum.reduceat(out[order], cuts[:-1])

        def some(b):
            c = cuts[b.start:b.stop + 1]
            s = order[c[0]:c[-1]]
            out[s] = np.minimum(out[s], self._blocks(Q[c[0]:c[-1]], c - c[0], seg, caps[b]))
        par.each(some, len(cuts) - 1, max(1, min(256, 400_000 // len(seg[2]))))
        return out

    def lower_grid(self, G, H, where, B=32):
        """H on grid G lowered to the cones, in the cells of `where`."""
        A, E = self.thinned(8 * G.dx)[:2]
        mid = 0.5 * (A + E)
        slack = 0.5 * float(np.hypot(*(E - A).T).max(initial=0)) + 0.71 * B * G.dx
        xs, ys = G.xs, G.ys
        rows, cols = np.arange(0, G.ny, B), np.arange(0, G.nx, B)
        i, j = np.nonzero(np.logical_or.reduceat(np.logical_or.reduceat(where, rows, axis=0), cols, axis=1))
        if not len(i):
            return
        ij = np.c_[i, j] * B
        cx = np.array([xs[j:j + B].mean() for j in range(0, G.nx, B)])[ij[:, 1] // B]
        cy = np.array([ys[i:i + B].mean() for i in range(0, G.ny, B)])[ij[:, 0] // B]
        # a place far away needs the edge in less detail: pieces of a fiftieth of the distance
        off = par.rows(lambda s: np.hypot(mid[:, 0] - cx[s, None], mid[:, 1] - cy[s, None]).min(axis=1), len(ij), max(1, 200_000 // len(mid))) - slack
        detail = np.array([len(self.thinned(max(0.5 * G.dx, 0.02 * o))[2]) for o in off])
        jobs = []
        for d in np.unique(detail):
            i = np.flatnonzero(detail == d)
            step = max(1, min(48, 400_000 // int(d)))
            jobs += [i[a:a + step] for a in range(0, len(i), step)]

        u = np.arange(B)

        def some(these):
            seg = self.thinned(max(0.5 * G.dx, 0.02 * off[these[0]]))
            y, x = (np.broadcast_to(v, (len(these), B, B)).ravel() for v in (ij[these, 0, None, None] + u[:, None], ij[these, 1, None, None] + u))
            use = np.flatnonzero((y < G.ny) & (x < G.nx))
            use = use[where[y[use], x[use]]]
            y, x = y[use], x[use]
            h = H[y, x]
            cuts = np.r_[0, np.cumsum(np.bincount(use // (B * B), minlength=len(these)))]           # (each of the blocks has some)
            low = self._blocks(np.c_[xs[x], ys[y]], cuts, seg, np.maximum.reduceat(h, cuts[:-1]))
            H[y, x] = np.minimum(h, low)
        par.over(some, jobs)


class Edge:
    """Samples along the outline of nest k, the nest q just outside each, and the sizes v there."""

    def __init__(self, domain, k, spacing):
        D = domain.data[k]
        parts, nxt = [], []
        for r in D.outline:
            a = np.asarray(r, float)
            b = np.roll(a, -1, axis=0)
            L = np.hypot(*(b - a).T)
            keep = L > 0
            a, b, L = a[keep], b[keep], L[keep]
            n = np.maximum(1, np.ceil(L / spacing)).astype(int)
            i = np.repeat(np.arange(len(n)), n)
            f = (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)) / n[i]
            u = (b - a)[i] / L[i, None]
            parts.append((a[i] + f[:, None] * (b - a)[i], np.c_[u[:, 1], -u[:, 0]]))
            nxt.append(np.roll(np.arange(len(i)), -1) + sum(len(x) for x in nxt))
        self.Y = np.vstack([p[0] for p in parts])
        nrm = np.vstack([p[1] for p in parts])
        eps = 0.25 * D.grid.dx
        out = np.where(inpoly(self.Y + eps * nrm, D.outline_edges)[:, None], -nrm, nrm)
        self.normal, self.next = out, np.concatenate(nxt)               # next: the sample after each, round its ring
        self.spacing = spacing
        self.q = nest_below(domain, self.Y + eps * out, k)
        self.v = None

    def cones(self, rate, of=None):
        """The cones of the sizes on the edge (of: only the parts of it that have one of these samples)."""
        i = np.arange(len(self.Y)) if of is None else np.flatnonzero(of | of[self.next])
        j = self.next[i]
        return Cones(self.Y[i], self.Y[j], self.v[i], self.v[j], rate, self.spacing)


def nest_below(domain, P, k):
    """The finest of the nests before k that holds each place (0, the outer one, when none does)."""
    q = np.zeros(len(P), np.int64)
    for p in range(1, k):
        q[inpoly(P, domain.data[p].outline_edges)] = p
    return q


class Joined:
    """The sizes of all nests of a domain, joined.  A: each nest's own sizes on grids[k]; own: (smallest, largest)
    gradation of each nest; rates: r_c of each nest, or {'width': metres} to have it found."""

    def __init__(self, domain, grids, A, own, rates, samples=20_000):
        self.domain, self.grids, self.A, self.own = domain, grids, A, own
        n = len(A)
        self.edges = [None]
        for k in range(1, n):
            L = sum(np.hypot(*(np.roll(r, -1, axis=0) - r).T).sum() for r in domain.data[k].outline)
            self.edges.append(Edge(domain, k, max(domain.data[k].nest.h0 / 2, L / samples)))
        self.parents = [set()] + [set(np.unique(e.q).tolist()) for e in self.edges[1:]]
        self.children = [[c for c in range(1, n) if q in self.parents[c]] for q in range(n)]
        self.around = [None] + [max(self.parents[k], key=lambda q, k=k: np.count_nonzero(self.edges[k].q == q)) for k in range(1, n)]
        self.rates = [None] * n
        for k in range(1, n):
            r = rates[k]
            if isinstance(r, dict):
                r = self._rate_for_width(k, float(r["width"]))
            self.rates[k] = own[self.around[k]][1] if r is None else float(r)
        self._solve()

    def a(self, q, P):
        return self.grids[q].interp(self.A[q], P)

    def _rate_for_width(self, k, W):
        """The slowest rate at which sizes have reached those of the nest around, W metres from the edge."""
        e = self.edges[k]
        far = e.Y + W * e.normal
        ok = ~inpoly(far, self.domain.data[k].outline_edges)
        if not ok.any():
            ok[:] = True
        q = nest_below(self.domain, far, k)
        t = np.empty(len(far))
        for p in np.unique(q):
            s = q == p
            t[s] = self.a(p, far[s])
        rise = (t - np.minimum(self.a(k, e.Y), t))[ok]
        return float(np.clip(np.percentile(rise, 90) / W, 0.005, 10.0))

    # -- the sizes on the edges
    def _solve(self):
        n = len(self.A)
        ins = [None] * n
        outs = [None] * n
        for k in range(1, n):
            e = self.edges[k]
            ins[k] = self.a(k, e.Y)
            outs[k] = np.empty(len(e.Y))
            for q in self.parents[k]:
                s = e.q == q
                outs[k][s] = self.a(q, e.Y[s])
            e.v = np.minimum(ins[k], outs[k])
            e.lowered = e.v < LOWERED * ins[k]
        for turn in range(8):
            change = 0.0
            for k in range(n - 1, 0, -1):
                e = self.edges[k]
                e.lowered = e.v < LOWERED * ins[k]
                v = self.outward(k).below(e.Y, e.v)                          # along the edge itself
                v = self.inward(k).below(e.Y, v)
                for c in self.children[k]:                                  # what lies inside
                    v = self.outward(c).below(e.Y, v)
                for q in self.parents[k]:                                   # what lies outside
                    s = np.flatnonzero(e.q == q)
                    for c in self.children[q]:
                        if c != k:
                            v[s] = self.outward(c).below(e.Y[s], v[s])
                    if q:
                        v[s] = self.inward(q).below(e.Y[s], v[s])
                change = max(change, float((1 - v / e.v).max()))
                e.v = v
                e.lowered = e.v < LOWERED * ins[k]
            if change < 1e-3 or n == 2 and turn:
                break
        for k in range(1, n):                                               # the final cones, used many times
            self.edges[k].out, self.edges[k].inn = self.outward(k), self.inward(k)

    def outward(self, k):
        e = self.edges[k]
        return e.out if getattr(e, "out", None) is not None else e.cones(self.rates[k])

    def inward(self, k):
        e = self.edges[k]
        return e.inn if getattr(e, "inn", None) is not None else e.cones(self.own[k][0], e.lowered)

    # -- the sizes anywhere
    def nest_of(self, P):
        return nest_below(self.domain, P, len(self.A))

    def __call__(self, P, spacing=None, joined=True, without=None):
        """S(P) in metres.  joined=False: each nest's own sizes only; without=k: as if nest k were not there."""
        P = np.asarray(P, float)
        q_of = self.nest_of(P) if without is None else nest_below(self.domain, P, without)
        out = np.empty(len(P))
        for q in np.unique(q_of):
            s = np.flatnonzero(q_of == q)
            h = self.a(q, P[s])
            if joined:
                for c in self.children[q]:
                    if c != without:
                        h = self.edges[c].out.below(P[s], h, spacing)
                if q:
                    h = self.edges[q].inn.below(P[s], h, spacing)
            out[s] = h
        return out

    def on_grids(self):
        """Every nest's grid with the joined sizes: its own cells lowered, the cells of finer nests given theirs."""
        out = []
        D = self.domain
        for q, (G, A) in enumerate(zip(self.grids, self.A)):
            H = np.array(A, float)
            if len(self.A) > 1:
                P = None
                own = np.ones(G.shape, bool)
                for c in range(q + 1, len(self.A)):
                    b = np.vstack(D.data[c].outline)
                    i0, i1 = np.searchsorted(G.ys, [b[:, 1].min(), b[:, 1].max()])
                    j0, j1 = np.searchsorted(G.xs, [b[:, 0].min(), b[:, 0].max()])
                    if i1 <= i0 or j1 <= j0:
                        continue
                    X, Z = np.meshgrid(G.xs[j0:j1], G.ys[i0:i1])
                    P = np.c_[X.ravel(), Z.ravel()]
                    s = inpoly(P, D.data[c].outline_edges)
                    h = H[i0:i1, j0:j1].ravel()
                    h[s] = self.grids[c].interp(self.A[c], P[s])
                    H[i0:i1, j0:j1] = h.reshape(X.shape)
                    own[i0:i1, j0:j1] &= ~s.reshape(X.shape)
                for c in self.children[q]:
                    self.edges[c].out.lower_grid(G, H, own)
                if q and len(self.edges[q].inn):
                    self.edges[q].inn.lower_grid(G, H, own)
            out.append(H.astype(np.float32))
        return out

    def tiles(self, H):
        """Tiles around the edge of every finer nest, fine to coarse; H: the grids of on_grids()."""
        base = Base(self.domain, self.grids, H)
        sets = []
        for k in range(1, len(self.A)):
            e, G, rate = self.edges[k], self.grids[k], self.rates[k]
            coarse = max(self.grids[q].dx for q in self.parents[k])
            l = 0
            while l == 0 or G.dx * 2 ** l < 0.75 * coarse:
                dx = G.dx * 2 ** l
                Y, _, v, vb = e.out.thinned(0.25 * T * dx)
                v = np.minimum(v, vb)
                reach = np.clip((4 * dx - v) / rate, 0, None) + 3 * dx     # beyond it cells twice as wide are half an element
                sets.append(TileSet(k, l, Grid(G.proj, G.x0, G.y0, dx, 2, 2), Y, reach))
                l += 1
        for s in sorted(sets, key=lambda s: -s.dx):                          # coarse first: a tile's rim takes the coarser values
            P = s.nodes()
            h = self(P, spacing=s.dx)
            w = s.towards_the_rim()
            m = w > 0
            h[m] += w[m] * (base(P[m], [t for t in sets if t.H is not None and t.dx > s.dx]) - h[m])
            s.fill(h)
        return sorted(sets, key=lambda s: (s.level > 0, s.dx))


class Base:
    """Sizes from the nests' grids and tiles: the finest one that holds a place."""

    def __init__(self, domain, grids, H):
        self.domain, self.grids, self.H = domain, grids, H

    def __call__(self, P, tiles):
        g = np.maximum(self.domain.grid_of(P), 0)
        out = np.empty(len(P))
        dx = np.empty(len(P))
        for q in np.unique(g):
            s = np.flatnonzero(g == q)
            out[s] = self.grids[q].interp(self.H[q], P[s])
            dx[s] = self.grids[q].dx
        for t in sorted(tiles, key=lambda t: -t.dx):                         # the finest last
            s, h = t.at(P)
            use = (t.dx < dx[s] * (1 + 1e-9)) | (t.level == 0)
            out[s[use]] = h[use]
            dx[s[use]] = t.dx
        return out


class TileSet:
    """Square tiles of T cells of one size, where they are needed around an edge."""

    def __init__(self, k, level, G, Y, reach):
        self.k, self.level, self.dx, self.H = k, level, G.dx, None
        w = T * G.dx
        self.w = w
        lo = np.floor((Y.min(axis=0) - reach.max() - [G.x0, G.y0]) / w).astype(int)
        hi = np.floor((Y.max(axis=0) + reach.max() - [G.x0, G.y0]) / w).astype(int)
        self.origin = np.array([G.x0, G.y0]) + lo * w
        self.shape = tuple((hi - lo + 1)[::-1])
        on = np.zeros(self.shape, bool)
        a = np.floor((Y - reach[:, None] - self.origin) / w).astype(int)
        b = np.floor((Y + reach[:, None] - self.origin) / w).astype(int)
        for (j0, i0), (j1, i1) in np.unique(np.stack([a, b], axis=1), axis=0):
            on[i0:i1 + 1, j0:j1 + 1] = True
        self.on = on
        self.index = np.full(self.shape, -1, np.int64)
        self.index[on] = np.arange(int(on.sum()))

    def nodes(self):
        i, j = np.nonzero(self.on)
        u = np.arange(T + 1) * self.dx
        X = (self.origin[0] + j * self.w)[:, None, None] + u[None, None, :]
        Z = (self.origin[1] + i * self.w)[:, None, None] + u[None, :, None]
        X, Z = np.broadcast_arrays(X, Z)
        return np.c_[X.ravel(), Z.ravel()]

    def towards_the_rim(self):
        """For each node 1 on the outer side of the tiles, falling to 0 half a tile inside it."""
        i, j = np.nonzero(self.on)
        on = np.pad(self.on, 1)
        u = np.arange(T + 1)
        near = np.full((len(i), T + 1, T + 1), np.inf)
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                off = ~on[i + 1 + di, j + 1 + dj]
                if off.any():
                    y = {-1: u, 0: 0 * u, 1: T - u}[di]
                    x = {-1: u, 0: 0 * u, 1: T - u}[dj]
                    near[off] = np.minimum(near[off], np.hypot(y[:, None], x[None, :]))
        return np.clip(1 - near / (T / 2), 0, 1).ravel()

    def fill(self, h):
        self.H = h.reshape(-1, T + 1, T + 1).astype(np.float32)

    def at(self, P):
        """(indices of the places on a tile, their sizes)."""
        f = (P - self.origin) / self.w
        c = np.floor(f).astype(np.int64)
        s = np.flatnonzero((c[:, 0] >= 0) & (c[:, 1] >= 0) & (c[:, 0] < self.shape[1]) & (c[:, 1] < self.shape[0]))
        t = self.index[c[s, 1], c[s, 0]]
        s, t = s[t >= 0], t[t >= 0]
        u = (f[s] - c[s]) * T
        j, i = (np.minimum(u[:, m].astype(np.int64), T - 1) for m in (0, 1))
        a, b = u[:, 0] - j, u[:, 1] - i
        H = self.H
        return s, (H[t, i, j] * (1 - a) + H[t, i, j + 1] * a) * (1 - b) + (H[t, i + 1, j] * (1 - a) + H[t, i + 1, j + 1] * a) * b

    def steepest(self):
        """The largest change of size per metre between neighbouring nodes, also diagonally."""
        H = self.H.astype(float)
        d = [np.abs(np.diff(H, axis=1)).max(), np.abs(np.diff(H, axis=2)).max(),
             np.abs(H[:, 1:, 1:] - H[:, :-1, :-1]).max() / math.sqrt(2), np.abs(H[:, 1:, :-1] - H[:, :-1, 1:]).max() / math.sqrt(2)]
        return max(d) / self.dx
