"""A quick look at how element size grows away from a nest, before the size function is built.

Every nest's own sizes are made once on coarse grids (true h0, larger cells); they are then joined by the same code that
builds the size function (cones.py), and evaluated where they are looked at.  Changing a rate repeats only the joining.

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np

from . import domain as ED
from . import edgefx as EF
from .cancel import check as _stop_check
from .contour import contour_segments, link_segments
from .grid import Grid


class TransitionPreview:
    """Sizes of a set of nests on coarse grids, for looking at how they join."""

    def __init__(self, nests, invert=False, cells=500_000):
        from . import globe
        nests = [n for n in nests if n.enabled]
        kw = dict(invert=invert, max_cells=cells, need_dem=any(n.size and n.size.needs_dem() for n in nests))
        if nests and nests[0].globe:                       # each group of finer nests with a cut of the globe about it
            self.parts = [([0] + g["nests"], ED.Domain(globe.region_nests(nests, g), proj=globe.Stereographic(*g["at"]), **kw))
                          for g in globe.plan_regions(nests)]
        else:
            self.parts = [(list(range(len(nests))), ED.Domain(nests, **kw))]
        self.base = []
        for numbers, D in self.parts:
            self.base.append([])
            for k in range(len(numbers)):
                _stop_check()
                self.base[-1].append(EF.build_nest_size(D, k))

    @property
    def domain(self):
        return self.parts[0][1]

    def pair(self, k, transitions=None):
        """The surroundings of nest k (0 is the outer nest).  transitions: settings per nest, in place of the nests'."""
        i = next((i for i, (numbers, _) in enumerate(self.parts) if k in numbers[1:]), None)
        if i is None:
            raise ValueError("choose a nest that lies in another one")
        numbers, D = self.parts[i]
        V = PairView(EF.join(D, self.base[i], None if transitions is None else [transitions[j] for j in numbers]), numbers.index(k))
        V.parent = numbers[V.parent]
        return V


class PairView:
    """Sizes in and around nest k: sizes(P); before(P), as if the nest were not there; a line, contours and the region
    where the nest changes the sizes around it."""

    def __init__(self, J, k, cells=90_000):
        D = self.domain = J.domain
        self.J, self.k, self.nest = J, k, D.data[k]
        e = J.edges[k]
        self.rate = J.rates[k]
        self.parent = J.around[k]
        self.allowed = J.own[self.parent][1]
        hi = max(float(np.nanmax(J.A[q])) for q in J.parents[k])
        reach = max((hi - float(e.v.min())) / self.rate, 0) * 1.05
        far = [np.vstack(D.data[q].outline) for q in J.parents[k]]
        lo = np.maximum(e.Y.min(axis=0) - reach, np.min([f.min(axis=0) for f in far], axis=0))
        up = np.minimum(e.Y.max(axis=0) + reach, np.max([f.max(axis=0) for f in far], axis=0))
        G = None
        for _ in range(2):                                 # the second time closer round what the first one found
            if not (up > lo).all():
                break
            G = Grid.covering(D.proj, (*lo, *up), 1e-6 * float(max(up - lo)), max_cells=cells, pad=1)
            P = G.points()
            q = J.nest_of(P)
            around = (ED.inpoly(P, D.data[0].outline_edges)) & ~ED.inpoly(P, self.nest.outline_edges)
            self.h, self.h0 = np.full(len(P), np.nan), np.full(len(P), np.nan)
            self.h[around] = J(P[around], spacing=G.dx)
            self.h0[around] = J(P[around], spacing=G.dx, without=k)
            with np.errstate(invalid="ignore"):
                self.zone = (around & (q < k) & (self.h < 0.98 * self.h0)).reshape(G.shape)
            z = P[self.zone.ravel()]
            if not len(z):
                break
            lo = np.maximum(np.minimum(z.min(axis=0), e.Y.min(axis=0)) - 4 * G.dx, lo)
            up = np.minimum(np.maximum(z.max(axis=0), e.Y.max(axis=0)) + 4 * G.dx, up)
        if G is None or not around.any():
            raise ValueError("nothing lies around this nest: draw it inside an earlier, coarser one (the arrows on the cards change the order)")
        self.G, self.h, self.h0 = G, self.h.reshape(G.shape), self.h0.reshape(G.shape)

    def sizes(self, P):
        return self.J(P)

    def before(self, P):
        P = np.asarray(P, float)
        out = self.J(P)
        s = ~ED.inpoly(P, self.nest.outline_edges)
        out[s] = self.J(P[s], without=self.k)
        return out

    @property
    def flagged(self):
        """Whether sizes grow faster here than the nest around allows elsewhere."""
        return self.rate > 1.01 * self.allowed

    def edge_at(self, P=None):
        """A place on the nest's edge and the outward direction there: the nearest to P, or where the sizes change most
        across it (over water when there is any)."""
        e = self.J.edges[self.k]
        if P is not None:
            j = int(np.argmin(np.hypot(*(e.Y - np.asarray(P, float)).T)))
            return e.Y[j], e.normal[j]
        i = np.unique(np.linspace(0, len(e.Y) - 1, 60).astype(int))
        Q, n = e.Y[i], e.normal[i]
        off = 2 * self.nest.nest.h0
        water = self.domain.sdf(Q + off * n) < 0
        rise = np.log(np.maximum(self.before(Q + off * n), 1e-9) / np.maximum(e.v[i], 1e-9))
        j = int(np.argmax(rise + 0.5 * water - 1e-3 * np.abs(np.arange(len(i)) - len(i) / 2) / len(i)))
        return Q[j], n[j]

    def line(self, P=None, n=400):
        """Size against distance along a line across the nest's edge (0 at the edge, positive outside)."""
        Q, u = self.edge_at(P)
        far = 1.5 * max(np.ptp(self.G.xs), np.ptp(self.G.ys))
        s = np.linspace(0, far, 1200)
        X = Q + s[:, None] * u
        keep = ED.inpoly(X, self.domain.data[0].outline_edges) & ~ED.inpoly(X, self.nest.outline_edges)
        keep[0] = True
        end = max(2, int(np.argmin(keep)) if not keep.all() else len(s))
        s, X = s[:end], X[:end]
        z = np.flatnonzero(self.sizes(X) < 0.98 * self.before(X))
        reach = float(s[z[-1]]) if len(z) else 0.0
        out = float(np.clip(1.25 * reach, 12 * self.nest.nest.h0, s[-1]))
        s = np.linspace(-0.25 * out, out, n)
        X = Q + s[:, None] * u
        h, h0 = self.sizes(X), self.before(X)
        g = np.abs(np.gradient(h, s))
        j = int(np.argmax(np.where(s >= 0, g, 0)))
        return {"s": s, "h": h, "before": h0, "points": X, "reach": reach, "steepest": float(g[j]), "steepest_at": float(s[j]),
                "steepest_h": float(h[j]), "edge": Q}

    def map_lines(self, levels=None):
        """Contours of size around the nest [(size, [lines in projected metres])], the outer edge of the region where the
        nest changes the sizes (lines), and that region (cells of self.G)."""
        G = self.G
        lines = lambda Z, v: [np.asarray(q) for q in link_segments(contour_segments(Z, v, G.x0, G.y0, G.dx))]
        with np.errstate(invalid="ignore"):
            ratio = np.where(np.isfinite(self.h), self.h / self.h0, np.nan)
        inside = ED.inpoly(G.points(), self.nest.outline_edges).reshape(G.shape)
        edge = lines(np.where(inside, 0.0, ratio), 0.98)
        v = self.h[self.zone]
        if levels is None:                                  # not those that lie within a cell or so of the nest
            low = float(np.median(self.J.edges[self.k].v)) + 2 * self.rate * G.dx
            levels = nice_levels(max(low, float(v.min())), float(v.max())) if v.size else []
        H = np.where(inside, float(np.min(self.J.edges[self.k].v)), self.h)
        return [(lv, lines(H, lv)) for lv in levels], edge, self.zone


def nice_levels(lo, hi, most=9):
    """Round sizes between lo and hi, evenly spread on a logarithmic scale."""
    if not 0 < lo < hi:
        return []
    for steps in ([1, 1.5, 2, 3, 4, 5, 6, 8], [1, 1.5, 2, 3, 5, 7], [1, 2, 5], [1, 3], [1]):
        v = [m * 10.0 ** e for e in range(math.floor(math.log10(lo)) - 1, math.ceil(math.log10(hi)) + 1) for m in steps]
        v = [x for x in v if lo * 1.02 < x < hi * 0.98]
        if len(v) <= most:
            return v
    return v[::max(1, len(v) // most + 1)]
