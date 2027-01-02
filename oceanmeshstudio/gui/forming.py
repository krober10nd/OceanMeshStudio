"""The mesh as it forms: pictures of a generation while it runs (Show the mesh as it forms, in Generate mesh).

The mesher hands over its points after every round, without copying them, and goes on.  A picture is made only when the page asks for one, from the points on the part of the map
it shows: one in each of at most 250 x 160 places on the screen, so it costs about the same for any number of points, and where few enough are in view also their triangles.
Nothing here can change the mesh.

Author: Keith Roberts.
"""
from __future__ import annotations

from base64 import b64encode

import numpy as np
from scipy.spatial import Delaunay, QhullError

from ..crs import lonlat_to_merc, merc_to_lonlat

PLACES = (250, 160)                                    # places across and down the map that show one point each
CLOSE = 12_000                                          # with no more points than this on the map the triangles are drawn too
MOST = 400_000                                         # points whose place on the map is worked out
MARGIN = 0.08                                          # of the map's width and height, all round
LONG = 1.8                                             # times the size asked for: where an edge is longer the rows have not been yet


class Forming:
    """One generation: take() is given its points (an array the mesher does not change any more), picture() is what the page asks for."""

    def __init__(self, domain, size):
        self.domain, self.size = domain, size
        self.now = (0, None, 0, True)                  # round, points, how many there were a round before, whether rows are still laid

    def take(self, p, laying=False):
        k, q, _, _ = self.now
        self.now = (k + 1, p, 0 if q is None else len(q), laying)          # (one assignment: the page may be asking on another thread)

    def _near(self, p, box):
        """The numbers of the points that may be in a box of the map, without working out the place of each."""
        i = None
        if box[2] - box[0] < 0.05:                     # (18 degrees: wider, the box is no box on the plane)
            X, Y = np.meshgrid(np.linspace(box[0], box[2], 9), np.linspace(box[1], box[3], 9))
            q = self.domain.from_lonlat(merc_to_lonlat(X.ravel(), np.clip(Y.ravel(), 0, 1)))
            if np.isfinite(q).all():
                lo, hi = q.min(axis=0), q.max(axis=0)
                pad = 0.05 * (hi - lo)
                i = np.flatnonzero((p[:, 0] > lo[0] - pad[0]) & (p[:, 0] < hi[0] + pad[0]) & (p[:, 1] > lo[1] - pad[1]) & (p[:, 1] < hi[1] + pad[1]))
        if i is None:
            i = np.arange(len(p))
        return i[::len(i) // MOST + 1]

    def picture(self, box, have=None):
        """The points in `box` ([x0, y0, x1, y1] of the map, Web Mercator from 0 to 1) as the page draws them.  have: the round the page shows already."""
        k, p, was, laying = self.now
        if p is None or have == k:
            return {"ok": True, "same": True, "round": k}
        x0, y0, x1, y1 = (float(v) for v in box)
        mx, my = MARGIN * (x1 - x0), MARGIN * (y1 - y0)
        box = [x0 - mx, y0 - my, x1 + mx, y1 + my]
        lo, wide = np.array(box[:2]), np.array([box[2] - box[0], box[3] - box[1]])
        if not (wide > 0).all():
            return {"ok": False, "message": "The map has no extent."}
        i = self._near(p, box)
        ll = self.domain.to_lonlat(p.take(i, axis=0))
        m = lonlat_to_merc(ll[:, 0], ll[:, 1])
        m[:, 0] = lo[0] + np.mod(m[:, 0] - lo[0], 1.0)                      # the way round the globe the map shows
        at = (m - lo) / wide
        ok = np.isfinite(at).all(axis=1) & (at >= 0).all(axis=1) & (at <= 1).all(axis=1)
        i, at, tri = i[ok], at[ok], np.zeros((0, 3), np.int64)
        if 3 <= len(i) <= CLOSE:
            q = p.take(i, axis=0)
            try:
                tri = Delaunay(q).simplices
            except (QhullError, ValueError):           # (all in a line)
                pass
            if len(tri):
                c = q[tri].mean(axis=1)
                long = np.max([np.hypot(*(q[tri[:, a]] - q[tri[:, a - 1]]).T) for a in range(3)], axis=0)
                tri = tri[(long < LONG * np.maximum(self.size(c), self.size.h0)) & (self.domain.sdf(c) < 0)]
        else:
            cell = (at * (np.array(PLACES) - 1e-9)).astype(np.int64)
            cell = np.clip(cell[:, 0], 0, PLACES[0] - 1) * PLACES[1] + np.clip(cell[:, 1], 0, PLACES[1] - 1)
            first = np.full(PLACES[0] * PLACES[1], -1)
            first[cell[::-1]] = np.arange(len(i))[::-1]                     # the earliest in each place, so that what is shown stays as more come
            s = first[first >= 0]
            i, at = i[s], at[s]
        new = (i >= was) if laying else np.zeros(len(i), bool)
        send = lambda a, t: b64encode(np.ascontiguousarray(a).astype(t).tobytes()).decode()
        return {"ok": True, "round": k, "box": box, "points": len(p), "shown": len(i), "laying": laying, "at": send(np.round(at * 65535), "<u2"), "new": send(new, "u1"), "tri": send(tri, "<u2")}
