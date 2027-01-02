"""Constraint lines that meet, cross or run close together share nodes instead of being cut apart.

Lines are laid one by one, the longest first.  Where a line is nearer than NEAR local sizes to those already laid it uses their nodes; where
it comes clear it gets nodes of its own and is joined on by one edge.  So a tributary reaches its river, lines side by side become one until there is
room for two, and no two nodes come too near each other.  Junctions, crossings and lines side by side need no rule of their own.

    lay(...)                    # called by constraints.build_constraints for the lines that which_meet() finds; the others stay as they are

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree

from .cancel import check as _stop_check
from .front import _Points

NEAR = 0.8                                   # lines nearer to each other than this many local sizes share nodes
STEP = 0.12                                  # how finely lines are followed, in local sizes
ROOM = 0.85                                  # a line that runs into the shoreline ends this many local sizes before it: room for one element


def short_of_shore(run, d, h, before, after, most=2.0):
    """Where a run of points, which ends at its first (before) or last point (after) or was cut off there at the shoreline, is to start and stop instead, so that an element
    fits between its end and the shoreline.  d: signed distances, h: sizes, at the points.  A line that goes on alongside the shore stays."""
    a, b = 0, len(run)
    step = np.r_[0.0, np.hypot(*np.diff(run, axis=0).T)] if b > 1 else np.zeros(b)
    far = np.cumsum(step)
    clear = np.flatnonzero(d <= -ROOM * h)
    if before:
        k = int(clear[0]) if len(clear) else b
        a = k if k < b and far[k] <= most * h[0] else a
    if after:
        k = int(clear[-1]) if len(clear) else -1
        b = k + 1 if k >= a and far[-1] - far[k] <= most * h[-1] else b
    return a, b


def _flat(got):
    """Neighbour lists as two columns: whose, which."""
    i = np.repeat(np.arange(len(got)), [len(g) for g in got])
    return i, np.fromiter((k for g in got for k in g), np.int64, count=len(i))


def pairs(X, r):
    """Pairs i < j of points nearer to each other than the larger of their two lengths."""
    i, j = _flat(cKDTree(X).query_ball_point(X, r=r, return_sorted=False))
    i, j = np.minimum(i, j)[i != j], np.maximum(i, j)[i != j]
    k = np.unique(i * len(X) + j)
    return np.c_[k // len(X), k % len(X)]


def which_meet(P, h, cid, pos, clen, closed, allowed, near):
    """The chains that come nearer than `near` sizes to another one, or to a far part of themselves: {chain: whether to itself}."""
    a = np.flatnonzero(cid[:-1] == cid[1:])
    a = a[allowed[a] & allowed[a + 1]]
    X = np.vstack([P[allowed], 0.5 * (P[a] + P[a + 1])])
    if len(X) < 2:
        return {}
    c, s = np.r_[cid[allowed], cid[a]], np.r_[pos[allowed].astype(float), pos[a] + 0.5]
    i, j = _flat(cKDTree(X).query_ball_point(X, r=(near + 0.1) * np.r_[h[allowed], 0.5 * (h[a] + h[a + 1])], return_sorted=False))
    other = c[i] != c[j]
    gap = np.abs(s[i] - s[j])
    gap = np.minimum(gap, np.where(closed[c[i]], clen[c[i]] - gap, np.inf))
    itself, some = np.zeros(len(clen), bool), np.zeros(len(clen), bool)
    itself[c[i[~other & (gap > near + 1.6)]]] = True
    some[c[i[other]]] = True
    some[c[j[other]]] = True
    return {int(k): bool(itself[k]) for k in np.flatnonzero(some | itself)}


def _angle(v, w):
    return abs(math.degrees(math.atan2(v[0] * w[1] - v[1] * w[0], v[0] * w[0] + v[1] * w[1])))


def _cross(a, b, c, d):
    r, s, q = b - a, d - c, c - a
    m = r[0] * s[1] - r[1] * s[0]
    if m == 0:
        return False
    t, u = (q[0] * s[1] - q[1] * s[0]) / m, (q[0] * r[1] - q[1] * r[0]) / m
    return 0 <= t <= 1 and 0 <= u <= 1


class _Laid:
    """Nodes and edges laid so far, and points along the edges for asking how near they are."""

    def __init__(self):
        self.P, self.n, self.edges, self.around = np.zeros((1024, 2)), 0, [], []
        self.nodes, self.along = _Points(np.zeros((0, 2))), _Points(np.zeros((0, 2)))

    def add(self, z):
        n = self.n + len(z)
        if n > len(self.P):
            self.P = np.vstack([self.P, np.zeros((max(n, len(self.P)), 2))])
        self.P[self.n:n] = z
        self.nodes.add(z)
        self.around += [[] for _ in range(len(z))]
        self.n = n
        return np.arange(n - len(z), n)

    def join(self, new):
        t, got = np.linspace(0, 1, 9)[:, None], []
        for a, b in new:
            self.edges.append((a, b))
            self.around[a].append(b)
            self.around[b].append(a)
            got.append(self.P[a] + t * (self.P[b] - self.P[a]))
        if got:
            self.along.add(np.vstack(got))

    def best(self, i, nxt, h, own):
        """The node to join node i to: about a size away, at wide angles to the edges there, clear of other nodes and edges; None when there is
        none.  nxt: the node after i on its line; own: nodes that do not count."""
        x = self.P[i]
        w = [at + np.asarray(t.query_ball_point(x, 1.7 * h), np.int64) for at, t in self.nodes.trees]
        w = np.sort(np.concatenate(w))
        w = w[~np.isin(w, own)]
        best, top = None, 0.45
        for v in w.tolist():
            e = self.P[v] - x
            L = math.hypot(*e)
            if L < 0.5 * h:
                continue
            ang = [_angle(-e, self.P[u] - self.P[v]) for u in self.around[v]] + ([_angle(e, self.P[nxt] - x)] if nxt is not None else [])
            mark = min(L / h, h / L) * min(min(ang, default=180.0), 60.0) / 60.0
            rest = w[w != v]
            if mark > top and len(rest):
                t = np.linspace(0.15, 0.85, 8)[:, None, None]
                mark *= min(1.0, float(np.hypot(*(x + t * e - self.P[rest]).transpose(2, 0, 1)).min()) / (0.55 * h))
            if mark > top and not any(_cross(x, self.P[v], self.P[g], self.P[k]) for g in w.tolist() for k in self.around[g] if v not in (g, k) and i not in (g, k)):
                best, top = v, mark
        return best


def _followed(line, size, h0, itself, near):
    """A line in fine steps: points, sizes, and where it comes back near to an earlier part of itself."""
    from .constraints import resample_chain
    least = max(h0, 0.5 * float(size(line).min()))                   # (along this line, not in the whole domain: a coast in mid-ocean is long)
    f = resample_chain(line, lambda p: STEP * np.maximum(size(p), h0), STEP * least, False)
    h = np.maximum(size(f), h0)
    back = np.zeros(len(f), bool)
    if itself and len(f) > 3:
        u = np.r_[0.0, np.cumsum(np.hypot(*np.diff(f, axis=0).T) / (0.5 * (h[1:] + h[:-1])))]
        i, j = _flat(cKDTree(f).query_ball_point(f, r=near * h, return_sorted=False))
        back[i[u[j] < u[i] - near - 1.6]] = True
    return f, h, back


def lay(domain, size, lines, order, nests_of, itself, near, boundary_gap, min_points):
    """Lays the lines in this order: (nodes, edges, {line: (its fine points, what became of each: a number in constraints.FATES)})."""
    from .constraints import resample_chain
    h0 = getattr(size, "h0", 0.0)
    size_of = lambda x: np.maximum(size(x), h0)
    S, became = _Laid(), {}
    for m, c in enumerate(order):
        if m % 64 == 0:
            _stop_check()
        f, hf, back = _followed(lines[c], size, h0, itself[c], near)
        inside = np.isin(np.asarray(domain.nest_of(f)), list(nests_of[c]))
        d = domain.sdf(f)
        shore = d > -boundary_gap * hf
        used = back | (S.along.nearest(f, near * float(hf.max()))[0] < near * hf) if S.along.n else back
        what = np.where(~inside, 4, np.where(shore, 1, np.where(used, 5, 0)))
        own = not np.array_equal(f[0], f[-1])                  # its own two ends count too, unless it is closed
        ends = np.flatnonzero(np.diff(np.r_[0, (what == 0).astype(int), 0]))
        for a, b in zip(ends[0::2].tolist(), ends[1::2].tolist()):
            u, v = short_of_shore(f[a:b], d[a:b], hf[a:b], what[a - 1] == 1 if a else own, what[b] == 1 if b < len(f) else own)
            what[a:a + u] = what[a + v:b] = 1
            a, b = a + u, a + v
            q = f[a:b]
            L = float(np.hypot(*np.diff(q, axis=0).T).sum()) if len(q) > 1 else 0.0
            before, after = a > 0 and what[a - 1] == 5, b < len(f) and what[b] == 5
            link = L < 0.6 * float(hf[a:b].mean())             # room for one node at most: only as a link between two others
            z = (q[len(q) // 2][None] if before and after else np.zeros((0, 2))) if link else resample_chain(q, size, h0, False)
            if not len(z) or (len(z) < min_points and not (before or after)):
                what[a:b] = 3
                continue
            num = S.add(z)
            S.join(list(zip(num[:-1].tolist(), num[1:].tolist())))
            for e, nxt, yes in ((0, 1, before), (len(z) - 1, len(z) - 2, after)):
                if yes:
                    v = S.best(int(num[e]), int(num[nxt]) if len(z) > 1 else None, float(size_of(z[e][None])[0]), num[max(0, e - 3):e + 4])
                    if v is not None and v not in S.around[num[e]]:
                        S.join([(v, int(num[e]))])
        became[c] = f, what
    X, E = S.P[:S.n], np.asarray(S.edges, np.int64).reshape(-1, 2)
    if len(E):
        E = E[fitting(X, E, size_of(X))]
        deg = np.bincount(E.ravel(), minlength=len(X)) == 1      # a single edge on its own is no line
        E = E[~(deg[E[:, 0]] & deg[E[:, 1]])]
    ok = np.zeros(len(X), bool)
    ok[E.ravel()] = True
    return X[ok], (np.cumsum(ok) - 1)[E].reshape(-1, 2), became


def fitting(P, E, h):
    """Which edges can stay together: of two that cross the later one goes, and of an edge and a node nearer to it than half a size the later laid."""
    alive = np.ones(len(E), bool)
    for _ in range(20):
        I = np.flatnonzero(alive)
        if len(I) < 2:
            break
        a, b = P[E[I, 0]], P[E[I, 1]]
        m, bad = 0.5 * (a + b), np.zeros(len(E), bool)
        pr = pairs(m, np.hypot(*(b - a).T))
        u, v = I[pr[:, 0]], I[pr[:, 1]]
        ok = (E[u][:, :, None] != E[v][:, None, :]).all(axis=(1, 2))
        u, v = u[ok], v[ok]
        r, s, q = P[E[u, 1]] - P[E[u, 0]], P[E[v, 1]] - P[E[v, 0]], P[E[v, 0]] - P[E[u, 0]]
        d = r[:, 0] * s[:, 1] - r[:, 1] * s[:, 0]
        d = np.where(d == 0, 1e-300, d)
        t, w = (q[:, 0] * s[:, 1] - q[:, 1] * s[:, 0]) / d, (q[:, 0] * r[:, 1] - q[:, 1] * r[:, 0]) / d
        bad[v[(t >= 0) & (t <= 1) & (w >= 0) & (w <= 1)]] = True
        used = np.unique(E[I])
        i, j = _flat(cKDTree(m).query_ball_point(P[used], r=1.4 * h[used], return_sorted=False))
        i, j = used[i], I[j]
        ok = (E[j] != i[:, None]).all(axis=1)
        i, j = i[ok], j[ok]
        v = P[E[j, 1]] - P[E[j, 0]]
        t = np.clip(((P[i] - P[E[j, 0]]) * v).sum(1) / np.maximum((v * v).sum(1), 1e-300), 0, 1)
        close = np.hypot(*(P[E[j, 0]] + t[:, None] * v - P[i]).T) < 0.5 * h[i]
        i, j = i[close], j[close]
        latest = np.zeros(len(P), np.int64)
        np.maximum.at(latest, E[I].ravel(), np.repeat(I, 2))
        bad[np.maximum(j, latest[i])] = True
        if not (bad & alive).any():
            break
        alive &= ~bad
    return alive
