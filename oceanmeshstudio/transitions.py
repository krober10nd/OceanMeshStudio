"""A quick look at how element size passes from one nest to the next, before the size function is built.

Every nest's sizes are made once on coarse grids (true h0, larger cells), then the transition around one nest is worked
out on a window at the coarser nest's own cell size, by the same code that builds the size function.  Changing a
transition repeats only that last step.

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np

from . import domain as ED
from . import edgefx as EF
from .cancel import check as _stop_check
from .contour import contour_segments, link_segments
from .grid import Grid, rasterize_rings

FULL_CELLS = 12_000_000                    # the cap of a nest's grid when the domain is built
TOLERANCE = 1.1                            # a growth rate is flagged above the gradation by more than this (grid effects)


class TransitionPreview:
    """Sizes of a set of nests on coarse grids, for looking at their transitions."""

    def __init__(self, nests, invert=False, cells=500_000, window_cells=400_000):
        nests = [n for n in nests if n.enabled]
        self.window_cells = window_cells
        self.domain = ED.Domain(nests, invert=invert, max_cells=cells, need_dem=any(n.size and n.size.needs_dem() for n in nests))
        self.base = []
        for k in range(len(nests)):
            _stop_check()
            self.base.append(EF.build_nest_size(self.domain, k).H.astype(float))

    def full_grid(self, p):
        """The grid nest p has when the domain is built (Domain._prepare)."""
        D = self.domain.data[p]
        P, buf = np.vstack(D.outline), 4 * D.nest.h0
        return Grid.covering(self.domain.proj, (*(P.min(axis=0) - buf), *(P.max(axis=0) + buf)), D.nest.h0 / 2.0, max_cells=FULL_CELLS)

    def window(self, p, box):
        """The part of that grid over a box, on the same cells, thinned when it would be too many."""
        F = self.full_grid(p)
        i0, j0 = max(0, math.floor((box[1] - F.y0) / F.dx)), max(0, math.floor((box[0] - F.x0) / F.dx))
        i1, j1 = min(F.ny - 1, math.ceil((box[3] - F.y0) / F.dx)), min(F.nx - 1, math.ceil((box[2] - F.x0) / F.dx))
        if i1 <= i0 or j1 <= j0:
            return None
        s = max(1, math.ceil(math.sqrt((i1 - i0 + 1) * (j1 - j0 + 1) / self.window_cells)))
        return Grid(F.proj, F.x0 + j0 * F.dx, F.y0 + i0 * F.dx, F.dx * s, (j1 - j0) // s + 1, (i1 - i0) // s + 1)

    def pair(self, k, transitions=None):
        """The transition around nest k (0 is the outer nest).  transitions: settings per nest, in place of the nests'."""
        D = self.domain
        if not 1 <= k < len(D.data):
            raise ValueError("choose a nest that lies in another one")
        trs = [EF.transition_of(d.nest if transitions is None else _With(transitions[i])) for i, d in enumerate(D.data)]
        H = [h.copy() for h in self.base]
        for j in range(len(H) - 1, k, -1):                  # what finer nests do to these two comes first, as in the build
            for p in range(j):
                G = D.data[p].grid
                reg, hf = EF.finer_on(D, j, H[j], G)
                if reg is not None:
                    H[p] = EF.merge_sizes(H[p], G.dx, reg, hf, EF.own_rate(D.data[p].nest), trs[j])
        return PairView(self, k, H, trs[k])


class _With:
    def __init__(self, transition):
        self.transition = transition


class PairView:
    """Sizes in and around nest k: sizes(P), before(P) (without the transition), growth rates, lines and outlines."""

    def __init__(self, owner, k, H, tr):
        D = self.domain = owner.domain
        self.owner = owner
        self.k, self.H, self.tr = k, H, tr
        self.nest = D.data[k]
        self.windows = {}
        out = np.vstack(self.nest.outline)
        lo, hi = out.min(axis=0), out.max(axis=0)
        inner = self.nest.grid.interp(H[k], out[:: max(1, len(out) // 400)])
        F = owner.full_grid(k)
        for p in range(k):
            Dp = D.data[p]
            own = EF.own_rate(Dp.nest)
            rise = max(float(np.nanmax(H[p])) - float(np.nanmin(inner)), 0.0)
            reach = rise / (tr["rate"] or own)
            if tr["mode"] == "blend" and tr["width"]:
                reach = max(tr["width"], rise / (1.5 * own))
            reach = 1.1 * reach + 3 * Dp.nest.h0
            G = owner.window(p, (*(lo - reach), *(hi + reach)))
            if G is None:
                continue
            P = G.points()
            h0 = Dp.grid.interp(H[p], P).reshape(G.shape)
            snap = np.c_[F.x0 + np.rint((P[:, 0] - F.x0) / F.dx) * F.dx, F.y0 + np.rint((P[:, 1] - F.y0) / F.dx) * F.dx]
            near = F.contains(P)                         # the nest's cells as the build marks them
            reg = np.zeros(len(P), bool)
            reg[near] = ED.inpoly(snap[near], self.nest.outline_edges)
            reg = reg.reshape(G.shape)
            if not reg.any() or not (rasterize_rings(G, Dp.outline, Dp.outline_edges) & ~reg).any():
                continue                                 # nothing of nest p lies around it
            hf = self.nest.grid.interp(H[k], P).reshape(G.shape)
            h1 = EF.merge_sizes(h0, G.dx, reg, hf, own, tr)
            self.windows[p] = (G, reg, h0, h1)
        if not self.windows:
            raise ValueError("nothing lies around this nest: draw it inside an earlier, coarser one (the arrows on the cards change the order)")
        self.parent = max(self.windows)
        self.allowed = EF.own_rate(D.data[self.parent].nest)

    def _eval(self, P, after):
        D = self.domain
        out = np.empty(len(P))
        own = ED.inpoly(P, self.nest.outline_edges)
        out[own] = self.nest.grid.interp(self.H[self.k], P[own])
        g = np.zeros(len(P), np.int64)
        for p in range(1, self.k):
            g[ED.inpoly(P, D.data[p].outline_edges)] = p
        for p in range(self.k):
            sel = np.flatnonzero(~own & (g == p))
            if not len(sel):
                continue
            out[sel] = D.data[p].grid.interp(self.H[p], P[sel])
            if p in self.windows:
                G, _, h0, h1 = self.windows[p]
                inw = sel[G.contains(P[sel])]
                out[inw] = G.interp(h1 if after else h0, P[inw])
        return out

    def sizes(self, P):
        return self._eval(np.asarray(P, float), True)

    def before(self, P):
        return self._eval(np.asarray(P, float), False)

    def steepest(self):
        """The largest growth rate in the blending region (metres of size per metre)."""
        G, reg, h0, h1 = self.windows[self.parent]
        gy, gx = np.gradient(h1, G.dx)
        near = reg.copy()
        for _ in range(2):                                # clear of the nest's stepped edge
            near[1:] |= near[:-1].copy(); near[:-1] |= near[1:].copy()
            near[:, 1:] |= near[:, :-1].copy(); near[:, :-1] |= near[:, 1:].copy()
        z = (h1 < 0.98 * h0) & ~near
        return float(np.percentile(np.hypot(gx, gy)[z], 99.5)) if z.any() else 0.0

    def edge_at(self, P=None):
        """A place on the nest's edge and the outward direction there: the nearest to P, or where the sizes change most
        across it (over water on both sides when there is any)."""
        E = self.nest.outline_edges
        A, B = E[:, 0], E[:, 1]
        d = B - A
        L = np.maximum(np.hypot(*d.T), 1e-9)
        n = np.c_[d[:, 1], -d[:, 0]] / L[:, None]
        if P is None:
            s = np.linspace(0, L.sum(), 62)[1:-1]
            c = np.r_[0, np.cumsum(L)]
            i = np.clip(np.searchsorted(c, s, side="right") - 1, 0, len(L) - 1)
            f = (s - c[i]) / L[i]
            Q = A[i] + f[:, None] * d[i]
        else:
            P = np.asarray(P, float)
            f = np.clip(((P - A) * d).sum(1) / L ** 2, 0, 1)
            i = np.array([int(np.argmin(np.hypot(*(A + f[:, None] * d - P).T)))])
            Q = (A + f[:, None] * d)[i]
        eps = 1e-3 * L.sum() / len(L) if len(L) > 200 else 1e-4 * L.max()
        nn = n[i]
        nn = np.where(ED.inpoly(Q + eps * nn, E)[:, None], -nn, nn)
        if P is None:
            G = self.windows[self.parent][0]
            off = 3 * G.dx
            wet = lambda X: self.domain.nest_of(X) >= 0
            ok = wet(Q + off * nn)
            rise = np.log(np.maximum(self.before(Q + off * nn), 1e-9) / np.maximum(self.sizes(Q - 0.01 * off * nn), 1e-9))
            water = self.domain.sdf(Q + off * nn) < 0
            j = int(np.argmax(np.where(ok, rise, -9) + 0.5 * water - 1e-3 * np.abs(np.arange(len(Q)) - len(Q) / 2) / len(Q)))
        else:
            j = 0
        return Q[j], nn[j]

    def line(self, P=None, n=320):
        """Size against distance along a line across the nest's edge (0 at the edge, positive outside)."""
        Q, u = self.edge_at(P)
        G = self.windows[self.parent][0]
        b = G.box
        far = math.hypot(b[2] - b[0], b[3] - b[1])
        s = np.linspace(0, far, 1500)
        X = Q + s[:, None] * u
        keep = G.contains(X) & ~ED.inpoly(X, self.nest.outline_edges) | (s == 0)
        end = int(np.argmin(keep)) if not keep.all() else len(s)      # as far as the line stays outside and on the window
        s, X = s[:max(end, 2)], X[:max(end, 2)]
        z = np.flatnonzero(self.sizes(X) < 0.98 * self.before(X))
        reach = float(s[z[-1]]) if len(z) else 0.0
        out = min(max(1.25 * reach, 12 * G.dx), float(s[-1]) if s[-1] > 0 else 12 * G.dx)
        s = np.linspace(-0.25 * out, out, n)
        X = Q + s[:, None] * u
        h, h0 = self.sizes(X), self.before(X)
        m = max(1, int(round(1.5 * G.dx / (s[1] - s[0]))))
        g = np.zeros(n)
        g[m:-m] = np.abs(h[2 * m:] - h[:-2 * m]) / (s[2 * m:] - s[:-2 * m])
        outside = np.where(s >= min(2 * G.dx, 0.2 * s[-1]), g, 0)      # clear of the nest's stepped edge
        j = int(np.argmax(outside))
        across = self.sizes(Q + np.array([[-0.02], [0.02]]) * G.dx * u)            # just inside and just outside the edge
        return {"step": across, "cell": G.dx, "s": s, "h": h, "before": h0, "points": X, "reach": reach, "steepest": float(outside[j]), "steepest_at": float(s[j]),
                "steepest_h": float(h[j]), "edge": Q}

    def flagged(self, rate):
        return bool(rate > self.allowed * TOLERANCE)

    def map_lines(self, levels=None):
        """Contours of size around the nest [(size, [lines in projected metres])], and the outer edge of the blending
        region (lines)."""
        G, reg, h0, h1 = self.windows[self.parent]
        z = np.where(reg, 0.0, h1 / np.maximum(h0, 1e-9))
        lines = lambda Z, v: [np.asarray(q) for q in link_segments(contour_segments(Z, v, G.x0, G.y0, G.dx))]
        edge = lines(z, 0.98)
        zone = ~reg & (z < 0.98)
        if levels is None:
            v = h1[zone]
            levels = nice_levels(float(v.min()), float(v.max())) if v.size else []
        return [(lv, lines(h1, lv)) for lv in levels], edge, zone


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
