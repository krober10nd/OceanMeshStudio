"""Weirs as internal boundaries: geometry, checks and suggested repairs.

As OceanMesh2D (GenerateWeirGeometry), a weir is a thin artificial island: paired points on its two faces, the
weir's width apart, and one point at each tip (a knife edge), so that elements near the ends stay well shaped.  The
points are a set spacing apart along the crest line (the nest's h0 unless given).  The same ring is used for the
hole in the domain, for the edges the mesh must keep and for the node pairs of the type 24 boundary.

Author: Keith Roberts.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

BEND = np.radians(25.0)            # crest vertices that turn more than this stay points of the weir
MIN_PIECES = 3                     # a weir needs two pairs of nodes, so at least three spacings


@dataclass
class Weir:
    name: str
    crest: np.ndarray              # (n, 2) projected points along the crest line, tips included
    width: float
    height: float
    spacing: float
    front: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))
    back: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))
    layer: object = None           # the line layer it comes from, and which of its lines
    part: int = 0

    @property
    def ring(self):
        """Tip, front face, tip, back face reversed: the outline of the weir (not repeated at the end)."""
        return np.vstack([self.crest[:1], self.front, self.crest[-1:], self.back[::-1]])

    @property
    def ok(self):
        return len(self.front) >= 2

    def segments(self):
        """Ring edges as index pairs into ring."""
        n = 2 * len(self.front) + 2
        i = np.arange(n)
        return np.c_[i, (i + 1) % n]


def crest_points(q, spacing):
    """Points along a crest line about `spacing` apart: its ends, its sharp bends, and even steps between them."""
    q = np.asarray(q, float)
    q = q[np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 1e-9]] if len(q) > 1 else q
    if len(q) < 2:
        return q
    d = np.diff(q, axis=0)
    turn = np.abs((np.diff(np.arctan2(d[:, 1], d[:, 0])) + np.pi) % (2 * np.pi) - np.pi)
    s = np.r_[0, np.cumsum(np.hypot(*d.T))]
    stops = [0.0]
    for i in np.flatnonzero(turn > BEND) + 1:
        if s[i] - stops[-1] >= 0.75 * spacing and s[-1] - s[i] >= 0.75 * spacing:
            stops.append(s[i])
    stops.append(s[-1])
    at = np.concatenate([np.linspace(a, b, max(1, int(round((b - a) / spacing))) + 1)[:-1] for a, b in zip(stops[:-1], stops[1:])] + [[s[-1]]])
    return np.c_[np.interp(at, s, q[:, 0]), np.interp(at, s, q[:, 1])]


def make_weir(q, width, height, spacing, name="weir", layer=None, part=0):
    """The weir along the projected crest line q.  At a bend the faces keep the full width (a mitre), held to twice
    the half width where the bend is very sharp."""
    c = crest_points(q, spacing)
    w = Weir(name, c, float(width), float(height), float(spacing), layer=layer, part=part)
    if len(c) < 3:
        return w
    t = np.diff(c, axis=0)
    t /= np.maximum(np.hypot(*t.T), 1e-300)[:, None]
    n = np.c_[-t[:, 1], t[:, 0]]
    m = n[:-1] + n[1:]
    L = np.hypot(*m.T)
    m = np.where(L[:, None] > 1e-9, m / np.maximum(L, 1e-300)[:, None], n[:-1])
    off = 0.5 * width / np.maximum((m * n[:-1]).sum(1), 0.5)
    w.front, w.back = c[1:-1] + m * off[:, None], c[1:-1] - m * off[:, None]
    return w


def subdivide(ring, step):
    """A closed ring with its straight edges cut into pieces no longer than step (the same outline)."""
    ring = np.asarray(ring, float)
    out = []
    for a, b in zip(ring, np.roll(ring, -1, axis=0)):
        n = max(1, int(np.ceil(np.hypot(*(b - a)) / step)))
        out.append(a + np.arange(n)[:, None] / n * (b - a))
    return np.vstack(out)


def _seg_cross(A, B, C, D):
    """Crossing points of every segment A-B with every segment C-D: (i, j, points)."""
    from .vectors import _cross
    if not len(A) or not len(C):
        return np.zeros(0, int), np.zeros(0, int), np.zeros((0, 2))
    lo, hi = np.minimum(A, B), np.maximum(A, B)
    lo2, hi2 = np.minimum(C, D), np.maximum(C, D)
    near = np.flatnonzero((hi2 >= lo.min(0)).all(1) & (lo2 <= hi.max(0)).all(1))
    I, J, X = [], [], []
    for i in range(len(A)):
        j = near[(hi2[near] >= lo[i]).all(1) & (lo2[near] <= hi[i]).all(1)]
        if len(j):
            hit, x = _cross(np.repeat(A[i][None], len(j), 0), np.repeat(B[i][None], len(j), 0), C[j], D[j])
            I.append(np.full(hit.sum(), i)); J.append(j[hit]); X.append(x[hit])
    if not I:
        return np.zeros(0, int), np.zeros(0, int), np.zeros((0, 2))
    return np.concatenate(I), np.concatenate(J), np.vstack(X)


def distance_to_line(P, q):
    """Distance of every point P to the polyline q, and the nearest place on it."""
    P, q = np.asarray(P, float), np.asarray(q, float)
    best, at = np.full(len(P), np.inf), np.zeros((len(P), 2))
    for a, b in zip(q[:-1], q[1:]):
        ab = b - a
        t = np.clip(((P - a) @ ab) / max(ab @ ab, 1e-300), 0, 1)
        x = a + t[:, None] * ab
        d = np.hypot(*(P - x).T)
        k = d < best
        best[k], at[k] = d[k], x[k]
    return best, at


def _dense(q, step):
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    at = np.union1d(s, np.linspace(0, s[-1], max(2, int(s[-1] / step) + 2)))
    return np.c_[np.interp(at, s, q[:, 0]), np.interp(at, s, q[:, 1])], at


def check_weirs(domain):
    """Problems with the weirs of a Domain, as a list of dictionaries: severity ('error' stops generation), kind,
    weir (index into domain.all_weirs()), other, at (projected point), message, and repair (True where cut_back can
    offer one)."""
    if getattr(domain, "whole_globe", False):
        return domain.check_weirs()
    W = domain.all_weirs()
    out = []

    def add(sev, kind, i, at, msg, other=None, repair=False):
        out.append({"severity": sev, "kind": kind, "weir": i, "other": other, "at": np.asarray(at, float).tolist(),
                    "message": msg, "repair": repair})
    for i, w in enumerate(W):
        q = w.crest
        if not w.ok:
            add("error", "short", i, q[len(q) // 2], f"{w.name} is shorter than {MIN_PIECES} spacings of {w.spacing:g} m: "
                                                     "give it a smaller spacing or draw it longer")
        a, b = q[:-1], q[1:]
        I, J, X = _seg_cross(a, b, a, b)
        k = J > I + 1
        if k.any():
            add("error", "self", i, X[k][0], f"{w.name} crosses itself")
        elif w.ok:
            face = np.concatenate([(np.diff(f, axis=0) * np.diff(q[1:-1], axis=0)).sum(1) for f in (w.front, w.back)])
            if (face <= 0).any():
                add("error", "bend", i, q[1 + int(np.argmin(face)) % max(len(q) - 3, 1)],
                    f"{w.name} bends too sharply for its width of {w.width:g} m: its faces fold over")
            elif w.width > w.spacing:
                add("warning", "wide", i, q[len(q) // 2], f"{w.name} is wider ({w.width:g} m) than its spacing ({w.spacing:g} m)")
        # against the shoreline and the edges of the nests
        k = domain.weir_nest[i]
        rings = [(r, "shoreline", "the shoreline") for r in domain.data[k].coast]
        rings += [(r, "nest edge", f"the edge of nest {j + 1}") for j, D in enumerate(domain.data) for r in D.outline]
        for r, kind, label in rings:
            _, _, X = _seg_cross(a, b, r, np.roll(r, -1, axis=0))
            if len(X):
                add("error", kind, i, X[0], f"{w.name} crosses {label}", repair=True)
        if not any(p["weir"] == i and p["kind"] in ("shoreline", "nest edge") for p in out):
            dry = domain.dry_without_weirs(q)
            if dry.any():
                add("error", "outside", i, q[int(np.argmax(dry))], f"{w.name} lies outside the water", repair=not dry.all())
    for i in range(len(W)):
        for j in range(i + 1, len(W)):
            a, b = W[i], W[j]
            pad = min(a.spacing, b.spacing) + 0.5 * (a.width + b.width)
            if (a.crest.min(0) > b.crest.max(0) + pad).any() or (b.crest.min(0) > a.crest.max(0) + pad).any():
                continue
            _, _, X = _seg_cross(a.crest[:-1], a.crest[1:], b.crest[:-1], b.crest[1:])
            if len(X):
                add("error", "crossing", j, X[0], f"{b.name} crosses {a.name}", other=i, repair=True)
                continue
            d, _ = distance_to_line(_dense(b.crest, 0.1 * b.spacing)[0], a.crest)
            d2, _ = distance_to_line(_dense(a.crest, 0.1 * a.spacing)[0], b.crest)
            if min(d.min(), d2.min()) < pad * 0.999:
                p = _dense(b.crest, 0.1 * b.spacing)[0][int(np.argmin(d))]
                add("error", "close", j, p, f"{b.name} comes within one spacing of {a.name}", other=i, repair=True)
    return out


def cut_back(domain, issue):
    """The suggested repair of a problem: the weir's own line cut back so that it is clear by one spacing of what it
    meets.  Returns (kept pieces, removed pieces) as lists of longitude/latitude lines; pieces shorter than three
    spacings are left out of the kept ones."""
    if getattr(domain, "whole_globe", False):
        return domain.cut_back(issue)
    W = domain.all_weirs()
    w = W[issue["weir"]]
    q = domain.from_lonlat(np.asarray(w.layer.parts[w.part], float)[:, :2]) if w.layer is not None else w.crest
    P, s = _dense(q, 0.02 * w.spacing)
    if issue["other"] is not None:
        o = W[issue["other"]]
        bad = distance_to_line(P, o.crest)[0] < 1.05 * max(w.spacing, o.spacing) + 0.5 * (w.width + o.width)
    else:
        bad = domain.dry_without_weirs(P)
        k = domain.weir_nest[issue["weir"]]
        clear = 1.05 * w.spacing + 0.5 * w.width
        for r in list(domain.data[k].coast) + [r for D in domain.data for r in D.outline]:
            bad |= distance_to_line(P, np.vstack([r, r[:1]]))[0] < clear
    own = np.isin(np.round(s, 9), np.round(np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))], 9))
    keep, gone = [], []
    cuts = np.r_[0, np.flatnonzero(bad[1:] != bad[:-1]) + 1, len(P)]
    for a, b in zip(cuts[:-1], cuts[1:]):
        idx = np.arange(a, b)
        piece = P[idx[own[idx] | (idx == a) | (idx == b - 1)]]          # the user's points and the new ends
        long = len(piece) > 1 and s[b - 1] - s[a] >= (MIN_PIECES - 0.4) * w.spacing
        if bad[a] or not long:
            gone.append(domain.to_lonlat(P[max(a - 1, 0):min(b + 1, len(P))][:: max(1, (b - a) // 200)]))
        else:
            keep.append(domain.to_lonlat(piece))
    return keep, gone
