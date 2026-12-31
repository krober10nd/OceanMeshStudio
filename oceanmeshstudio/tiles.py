"""Cutting a mesh or a cloud of points into tiles that helper programs work on at the same time (domain decomposition).

SeismicMesh (Roberts, Gioria and Pringle 2021) gave each process a strip of the domain and let neighbours exchange points after every
iteration.  Here the tiles are cut in two directions at medians, so each holds about as many nodes whatever the grading; a tile does
several iterations before anything is exchanged; the cuts lie elsewhere the next time, so what was at the edge of a tile is then inside
one; and there are more tiles than cores, handed out as cores become free.  How the tiles are cut depends on the mesh alone, not on the
number of cores, and neither does the result.

    for numbers, box, mine in cuts(points, 20_000, turn, margin):       # each tile's points, some of them its neighbours'
        ...

Author: Keith Roberts.
"""
from __future__ import annotations

import numpy as np

from . import parallel as par

SHIFT = 0.25                            # how far a cut may lie from its median, in widths of a tile


def cuts(P, per, turn=0, margin=None, own=None):
    """Tiles of about `per` points by cutting in two along the longer side again and again: [(numbers, box, mine)], the outer boxes open
    outwards.  Each turn shifts the cuts by chance (always the same for the same turn).  margin: how near a box each point also goes
    along with its tile as company (mine: False); mine is None without it.  own: only these points are counted, the others are
    company wherever they are (with margin)."""
    k = max(1, int(round((len(P) if own is None else int(own.sum())) / per)))
    parts = [(np.arange(len(P)), (-np.inf, -np.inf, np.inf, np.inf), None if margin is None else np.ones(len(P), bool) if own is None else own, k, 1)]
    while any(q[3] > 1 for q in parts):
        def halve(part):
            i, (x0, y0, x1, y1), mine, k, no = part
            if k == 1 or (len(i) if mine is None else int(mine.sum())) < 2:
                return [(i, (x0, y0, x1, y1), mine, 1, no)]
            q = P.take(i, axis=0)
            own = q if mine is None else q[mine]
            u = np.random.default_rng([turn, no]).uniform(-SHIFT, SHIFT) if turn else 0.0
            f = min(0.8, max(0.2, 0.5 + u / np.sqrt(k)))
            k1 = min(k - 1, max(1, int(round(f * k))))
            f = f if k == 2 or turn else k1 / k
            lo, hi = own.min(axis=0), own.max(axis=0)
            c = int(hi[1] - lo[1] > hi[0] - lo[0])
            n = min(len(own) - 1, max(1, int(f * len(own))))
            m = float(np.partition(own[:, c], n)[n])
            x = q[:, c]
            low = x < m
            a = (x0, y0, m, y1) if c == 0 else (x0, y0, x1, m)
            b = (m, y0, x1, y1) if c == 0 else (x0, m, x1, y1)
            if mine is None:
                return [(i[low], a, None, k1, 2 * no), (i[~low], b, None, k - k1, 2 * no + 1)]
            w = margin.take(i)
            s, t = x - w < m, x + w >= m
            return [(i[s], a, (mine & low)[s], k1, 2 * no), (i[t], b, (mine & ~low)[t], k - k1, 2 * no + 1)]
        parts = [h for two in par.over(halve, parts) for h in two]
    return [(i, box, mine) for i, box, mine, _, _ in parts if (len(i) if mine is None else mine.any())]


def away(P, box):
    """How far each point is from a box (0 inside; the larger of the two directions)."""
    x0, y0, x1, y1 = box
    return np.maximum.reduce([x0 - P[:, 0], P[:, 0] - x1, y0 - P[:, 1], P[:, 1] - y1, np.zeros(len(P))])
