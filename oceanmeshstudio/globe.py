"""A meshing domain that covers the whole globe, with finer nests on top.

The mesh is generated on one plane, the North Pole's stereographic plane.  It shows every place but the South Pole, which is on
land, so there is no seam: not at 180 degrees, not at the North Pole.  Angles are true on it; lengths are stretched by a factor
that grows from 1 at the North Pole to 2 at the equator and about 60 at 75 degrees south, far too uneven for one grid.  So
the domain is held in pieces, each an ordinary domain.Domain on a plane of its own where lengths are nearly true:

* two halves, one per hemisphere, each on its own pole's plane (stretched by 1 to 2), reaching 5 degrees past the equator;
* a region for every group of finer nests that lie near one another, on the stereographic plane about its middle.  Its outermost nest is a cut of
  the global one, with the same shoreline and settings, wide enough that at the edge of what is used of it the finer nests
  no longer matter and the size is the global one: the pieces agree where they meet.

A place is looked up in the piece that owns it, and distances and sizes are multiplied by the ratio of the stretches.

Author: Keith Roberts.
"""
from __future__ import annotations

import dataclasses
import math
from types import SimpleNamespace as NS

import numpy as np

from . import parallel as par
from . import edgefx as EF
from .cancel import check as _stop_check
from .domain import (Domain, Nest, _NestData, clip_open, clip_ring, make_weir, part_boxes, resample, ring_area, ring_edges, without_narrow_water,
                     smooth, subdivide)
from .geodata import LineLayer
from .grid import Grid, elevation_on_grid
from .mesh import EARTH_RADIUS as R
from .mesh import PolarStereographic, Stereographic, TransverseMercator

RIM = 5.0                               # degrees a half reaches past the equator
SOUTH = -89.0                           # nothing is meshed south of here
PAUSE_H0 = 4000.0                       # below this smallest size the viewer asks before it builds
MESH_PLANE = PolarStereographic()


def largest_size(nest):
    """The largest size of the global nest: as set, else five times its smallest (without a limit, sizes in mid-ocean would only
    depend on how far the nearest coast is, and finer nests would matter half an ocean away)."""
    o = nest.size or EF.SizeOptions()
    hi = EF.size_range(nest.h0, o)[1]
    return hi if math.isfinite(hi) else 5.0 * float(o.h0 or nest.h0)


def _limited(nest):
    o = nest.size or EF.SizeOptions()
    if math.isfinite(EF.size_range(nest.h0, o)[1]):
        return nest
    return dataclasses.replace(nest, size=dataclasses.replace(o, max_el=largest_size(nest)))


def cost(h0):
    """{'cells', 'nodes', 'bytes', 'seconds'}: what a mesh of the globe with smallest size h0 (metres) needs, roughly, from the domain to
    the mesh.  Measured on made-up worlds at 4, 8 and 16 km: 45 bytes a cell while the sizes are built, 10 kept, 2.5 kB a node."""
    n = 2 * (2 * R * math.tan(math.radians(90 + RIM) / 2)) / float(h0)
    cells = 2 * n * n
    nodes = 2.0e6 * (4000.0 / float(h0)) ** 1.45
    return {"cells": cells, "nodes": nodes, "bytes": 0.1e9 + max(45 * cells, 10 * cells + 2500 * nodes), "seconds": 0.6e-6 * cells + 4.5e-4 * nodes}


# ----------------------------------------------------------------------------- the plane of an ordinary domain
FLAT = 1.15                                                    # transverse Mercator is used while it stretches lengths by less than this
FAR = 115.0                                                    # degrees round the globe from its middle that one plane can hold


class TooWide(ValueError):
    """An outline that goes round too much of the globe for one plane."""


def as_drawn(r, step=0.5):
    """A ring in longitude/latitude with points along its sides, where the sides are straight on the web map: that is how outlines are
    drawn.  A side that jumps more than half a turn goes on past 180 degrees, unless it is a side of a box over the whole map."""
    r = np.asarray(r, float)[:, :2]
    if len(r) > 1 and np.allclose(r[0], r[-1]):
        r = r[:-1]
    psi = lambda la: np.degrees(np.arcsinh(np.tan(np.radians(np.clip(la, -89.9, 89.9)))))
    q = np.c_[r[:, 0], psi(r[:, 1])]
    if len(q) <= 12:                                           # with points in between it is no jump
        out = []
        for a, b in zip(q, np.roll(q, -1, axis=0)):
            n = int(np.ceil(abs(b[0] - a[0]) / 90.0)) if abs(b[0] - a[0]) > 359 and abs(b[1] - a[1]) < 1e-6 else 1
            out += [a + (b - a) * i / n for i in range(n)]
        q = np.array(out)
    q = _dense(q, True, step)
    return np.c_[q[:, 0], np.degrees(np.arctan(np.sinh(np.radians(q[:, 1]))))]


def short_ways(layer):
    """The segments of a line layer for drawing: one that jumps more than half a turn goes on past 180 degrees, as in as_drawn."""
    s = layer.segments()
    d = s[:, 1, 0] - s[:, 0, 0]
    far = np.abs(d) > 180
    if far.any():
        i = 0                                                  # the sides of a box over the whole map are meant as they are
        for p, c in zip(layer.parts, layer.closed):
            n = len(p) if c and len(p) > 2 else max(len(p) - 1, 0)
            if n and c and len(p) <= 13:
                far[i:i + n] &= (np.abs(s[i:i + n, 1, 1] - s[i:i + n, 0, 1]) > 1e-6) | (np.abs(d[i:i + n]) <= 359)
            i += n
        s = s.copy()
        s[far, 1, 0] -= 360.0 * np.round(d[far] / 360.0)
    return s


def _winds(r):
    """Whether a ring goes round a pole."""
    t = np.unwrap(np.r_[r[:, 0], r[0, 0]], period=360.0)
    return abs(t[-1] - t[0]) > 180


def own_plane(nests):
    """(plane, nests as they are to be used on it) of an ordinary domain.  Transverse Mercator about its middle where it is good; for a
    large outline, one past 180 degrees or round a pole, the stereographic plane about its middle, with the shorelines cut to the
    outline there, so that neither 180 degrees nor a pole matters.  Longitudes run on evenly over the domain unless it holds a pole."""
    rings = [as_drawn(r) for r in nests[0].outline] if nests[0].outline else [as_drawn(_rings_of(nests[0])[0])]
    try:
        proj = plane_of(rings, Domain._extent_points(nests[0]), f"nest 1 '{nests[0].name}'")
    except TooWide:
        if nests[0].outline:
            raise
        raise TooWide(f"nest 1 '{nests[0].name}' has no outline of its own, so it would cover everything its shoreline does, which goes round the globe. "
                      "Draw an outline for it, or make it the whole globe") from None
    if isinstance(proj, TransverseMercator):
        return proj, nests
    Q = np.vstack([proj.forward(r[:, 0], r[:, 1]) for r in rings])
    m = 6 * float(proj.scale(Q).max()) * nests[0].h0
    box = (*(Q.min(axis=0) - m), *(Q.max(axis=0) + m))
    got = {}
    cut = lambda layers: [got.setdefault(id(L), _cut_out(L, proj, box, _least(nests))) for L in layers]
    out = [dataclasses.replace(n, outline=rings if i == 0 else _rings_of(n) if n.outline else None, shorelines=cut(n.shorelines)) for i, n in enumerate(nests)]
    return proj, out


def plane_of(rings, corners=None, what="the outline"):
    """The plane for what lies in `rings` (longitude/latitude, as from as_drawn); `corners` give the middle of a transverse Mercator plane."""
    A = np.vstack(rings)
    P = A if corners is None else corners
    pole = any(_winds(r) for r in rings)
    lo, hi = A.min(axis=0), A.max(axis=0)
    mid = 0.5 * (lo[0] + hi[0])
    east = np.cos(np.radians(A[:, 1])) * np.sin(np.radians(np.clip(A[:, 0] - mid, -90, 90)))
    k = 1 / math.sqrt(max(1e-9, 1 - float((east ** 2).max())))
    if not pole and k < FLAT and hi[0] - lo[0] < 180 and lo[0] >= -180 and hi[0] <= 180:
        return TransverseMercator(float((P[:, 0].min() + P[:, 0].max()) / 2))
    V = _unit(A)
    if pole:
        c = np.array([0.0, 0.0, 1.0 if A[:, 1].mean() > 0 else -1.0]) * 0.5 + V.mean(axis=0)
    else:                                                      # the middle of the box round it, in its own direction
        a, b = np.radians(mid), np.radians(np.degrees(np.arctan2(V[:, 2].mean(), np.hypot(V[:, 0], V[:, 1]).mean())))
        c = np.array([math.cos(b) * math.cos(a), math.cos(b) * math.sin(a), math.sin(b)])
    c = c / np.linalg.norm(c)
    far = math.degrees(float(np.arccos(np.clip(V @ c, -1, 1)).max()))
    if far > FAR:
        raise TooWide(f"{what} reaches {far:.0f} degrees round the globe from its middle, too far for one map plane. "
                      "Use a whole-globe nest instead (+ Nest: whole globe), with finer nests where you need them, or draw it smaller")
    return Stereographic(math.degrees(math.atan2(c[1], c[0])), math.degrees(math.asin(max(-1.0, min(1.0, c[2])))), 0.0 if pole else float(mid))


# ----------------------------------------------------------------------------- the halves
def _dense(r, closed, step=0.5):
    """A line in longitude/latitude with points at most `step` degrees apart, so that its straight stretches there stay where
    they are on a pole's plane.  A jump of more than half a turn is taken as going on past 180 degrees."""
    r = np.asarray(r, float)[:, :2].copy()
    r[:, 0] = np.unwrap(r[:, 0], period=360.0)
    q = np.vstack([r, r[:1]]) if closed else r
    d = np.abs(np.diff(q, axis=0))
    if closed:                                               # a ring round a pole ends a whole turn away from where it began
        d[-1, 0] = min(d[-1, 0], abs(360.0 - d[-1, 0]))
    n = np.maximum(1, np.ceil(d.max(axis=1) / step)).astype(int)
    if (n == 1).all():
        return r
    last = q[1:].copy()
    if closed and abs(q[-1, 0] - q[-2, 0]) > 180:
        last[-1, 0] += 360.0 * np.round((q[-2, 0] - q[-1, 0]) / 360.0)
    i = np.repeat(np.arange(len(n)), n)
    t = (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)) / n[i]
    out = q[i] + t[:, None] * (last[i] - q[i])
    return out if closed else np.vstack([out, r[-1:]])


class Half(Domain):
    """One hemisphere as a Domain on its pole's plane."""

    def __init__(self, nest, south, limit=SOUTH, **kw):
        self.is_south, self.limit = south, limit
        super().__init__([nest], proj=PolarStereographic(south), **kw)

    def _prepare(self, n, max_cells, need_dem):
        import time
        fwd = lambda a: self.proj.forward(a[:, 0], a[:, 1])
        sp = n.h0 / 2.0
        notes = []
        circle = lambda r: r * np.c_[np.cos(np.linspace(0, 2 * np.pi, 1440, endpoint=False)), np.sin(np.linspace(0, 2 * np.pi, 1440, endpoint=False))]
        rim = 2 * R * math.tan(math.radians(90 + RIM) / 2)
        outline = [circle(rim)]
        if self.is_south and self.limit > -90:
            outline.append(circle(2 * R * math.tan(math.radians(90 + self.limit) / 2))[::-1])
        grid = Grid.covering(self.proj, (-rim, -rim, rim, rim), float(n.h0), max_cells=max_cells)
        min_area = (4 * n.h0) ** 2 if n.min_area is None else float(n.min_area)
        cut = -(RIM + 5)
        t0 = time.time()
        land, lines, n_in, n_small, n_v = [], [], 0, 0, 0
        if n.source != "dem":
            for L in n.shorelines:
                PB = part_boxes(L)
                lat = (-PB[:, 3], -PB[:, 1]) if self.is_south else (PB[:, 1], PB[:, 3])          # towards this half's pole
                here, speck = lat[1] > cut, _specks(L, min_area)
                gone = np.flatnonzero(here & speck)
                n_in, n_small, n_v = n_in + len(gone), n_small + len(gone), n_v + sum(len(L.parts[j]) for j in gone)
                for jj, j in enumerate(np.flatnonzero(here & ~speck)):
                    if jj % 256 == 0:
                        _stop_check()
                    part, closed = np.asarray(L.parts[j], float)[:, :2], L.closed[j] and len(L.parts[j]) >= 3
                    if len(part) < 2:
                        continue
                    n_in += 1
                    n_v += len(part)
                    part = _dense(part, closed)
                    if lat[0][j] < cut:
                        box = (-1e4, -91.0, 1e4, -cut) if self.is_south else (-1e4, cut, 1e4, 91.0)
                        if closed:
                            part = clip_ring(part, box)
                            if len(part) < 3:
                                continue
                            part = _dense(part, True)
                        else:
                            lines += [smooth(resample(fwd(q), sp, False), n.window, False) for q in clip_open(part, box)]
                            continue
                    P = fwd(part)
                    if closed:
                        k = float(self.proj.scale(P.mean(axis=0)))
                        if abs(ring_area(P)) / k ** 2 < min_area:
                            n_small += 1
                            continue
                        land.append(smooth(resample(P, sp, True), n.window, True))
                    else:
                        lines.append(smooth(resample(P, sp, False), n.window, False))
            notes.append(f"{n_in:,} shoreline parts reach this half ({n_v:,} vertices); {n_small:,} smaller than {min_area / 1e6:.3g} km2 "
                         f"dropped; {len(land):,} land polygons kept")
            if n.narrow and n.narrow > 0 and land:
                land = [resample(q, sp, True) for q in without_narrow_water(grid, land, n.narrow * n.h0, self.proj.scale, min_area)]
                notes.append(f"water narrower than {n.narrow * n.h0:,.0f} m ({n.narrow:g} h0) left out")
        t_shore = time.time() - t0
        weirs = []
        for w in n.weirs:
            L, crest, width, spacing = (list(w) + [None, None, None])[:4]
            for j, part in enumerate(getattr(L, "parts", [L])):
                if len(part) >= 2:
                    P = fwd(np.asarray(part, float)[:, :2])
                    k = float(self.proj.scale(P.mean(axis=0)))
                    weirs.append(make_weir(P, k * float(width or n.h0 / 2), 1.0 if crest is None else crest, k * float(spacing or n.h0),
                                           str(getattr(L, "name", "weir")), L if hasattr(L, "parts") else None, j))
        rings = [subdivide(w.ring, min(sp, 0.5 * w.spacing)) for w in weirs if w.ok]
        z, t_dem = None, 0.0
        if n.dems and (need_dem or n.source == "dem" or n.floodplain is not None):
            t0 = time.time()
            z = elevation_on_grid(grid, n.dems).astype(np.float32)
            t_dem = time.time() - t0
            notes.append(f"elevation sampled on the grid ({100 * np.isfinite(z).mean():.0f}% of cells covered)")
        if n.source == "dem" and z is None:
            raise ValueError(f"nest '{n.name}': shoreline from the elevation model needs an elevation model")
        D = _NestData(n, grid, outline, land, lines, z, ring_edges(outline), ring_edges(land), notes=notes)
        D.weirs, D.weir_rings, D.coast = weirs, rings, land
        D.weir_edges = ring_edges(rings) if rings else None
        D.times = {"shorelines": t_shore, "elevation": t_dem}
        return D


# ----------------------------------------------------------------------------- the regions
def _rings_of(nest):
    if nest.outline:
        return [np.asarray(r, float)[:, :2] for r in nest.outline]
    P = Domain._extent_points(nest)
    lo, hi = P.min(axis=0), P.max(axis=0)
    return [np.array([[lo[0], lo[1]], [hi[0], lo[1]], [hi[0], hi[1]], [lo[0], hi[1]]])]


def _unit(ll):
    a, b = np.radians(ll[:, 0]), np.radians(ll[:, 1])
    return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]


def plan_regions(nests):
    """Which finer nests go together, and how wide a cut of the global one each group needs: a list of {nests (numbers), at, core
    (what is used of it) and cut (what is built), as boxes on its plane}."""
    G = nests[0]
    o = G.size or EF.SizeOptions()
    hi = largest_size(G)
    rate = EF.own_rates(G)[1]
    away = [0.0]
    for n in nests[1:]:                                      # how far from a nest sizes are back to the global ones, at most
        t = EF.transition_of(n)
        r = t["rate"] or max(EF.own_rates(n)[1], rate)
        away.append(1.15 * max(hi - n.h0, 0) / min(r, rate, 1.0) if not t["width"] else 1.2 * max(t["width"], (hi - n.h0) / 1.0))
    slowest = min([v for v in (o.dis if not o.fs else 0.2, rate) if v and v > 0] or [0.15])
    beyond = 1.1 * max((hi - G.h0) / slowest, 5 * hi)         # a coast farther off than this does not set the size here
    groups = []
    for k in range(1, len(nests)):
        V = _unit(np.vstack([_dense(r, True, 1.0) for r in _rings_of(nests[k])]))
        groups.append({"nests": [k], "V": V, "away": away[k]})
    while True:                                               # join those that come near one another
        for g in groups:
            c = g["V"].sum(axis=0)
            g["c"] = c / max(np.linalg.norm(c), 1e-12)
            g["r"] = float(np.arccos(np.clip(g["V"] @ g["c"], -1, 1)).max())
        pair = next(((a, b) for i, a in enumerate(groups) for b in groups[i + 1:]
                     if math.acos(max(-1.0, min(1.0, float(a["c"] @ b["c"])))) < 1.5 * (a["r"] + b["r"]) + (a["away"] + b["away"]) / R + 0.02), None)
        if pair is None:
            break
        a, b = pair
        a.update(nests=sorted(a["nests"] + b["nests"]), V=np.vstack([a["V"], b["V"]]), away=max(a["away"], b["away"]))
        groups = [g for g in groups if g is not b]
    out = []
    for g in groups:
        if g["r"] > math.radians(70):
            raise ValueError("the finer nests " + ", ".join(str(k + 1) for k in g["nests"]) + " together reach round too much of the globe: "
                             "make them smaller, or give this refinement to the whole-globe nest")
        at = (math.degrees(math.atan2(g["c"][1], g["c"][0])), math.degrees(math.asin(max(-1.0, min(1.0, g["c"][2])))))
        V = g["V"]
        P = Stereographic(*at).forward(np.degrees(np.arctan2(V[:, 1], V[:, 0])), np.degrees(np.arcsin(np.clip(V[:, 2], -1, 1))))
        s = float(Stereographic(*at).scale(P).max())
        lo, up = P.min(axis=0), P.max(axis=0)
        m = s * g["away"] + 4 * G.h0
        out.append({"nests": g["nests"], "at": at, "core": (*(lo - m), *(up + m)), "cut": (*(lo - m - s * beyond), *(up + m + s * beyond))})
    return out


def _box_ring(b, n=60):
    t = np.linspace(0, 1, n, endpoint=False)
    c = np.array([[b[0], b[1]], [b[2], b[1]], [b[2], b[3]], [b[0], b[3]]])
    return np.vstack([c[i] + t[:, None] * (c[(i + 1) % 4] - c[i]) for i in range(4)])


def _least(nests):
    """The smallest land area (m2) any of the nests keeps."""
    return min((4 * n.h0) ** 2 if n.min_area is None else float(n.min_area) for n in nests)


def _specks(L, least):
    """Rings of a line layer too small to be kept, told from the boxes round them alone: world shorelines have a hundred thousand."""
    B = part_boxes(L)
    ring = np.fromiter((bool(c) and len(p) >= 3 for p, c in zip(L.parts, L.closed)), bool, len(L.parts))
    near = np.where(B[:, 1] * B[:, 3] <= 0, 0.0, np.minimum(np.abs(B[:, 1]), np.abs(B[:, 3])))
    return ring & ((B[:, 2] - B[:, 0]) * np.cos(np.radians(near)) * (B[:, 3] - B[:, 1]) * 111.4e3 ** 2 < least)


def _cut_out(L, proj, box, least=0.0):
    """What a region needs of a line layer: the parts that reach a box on its plane, cut to it.  Works on the region's plane, so
    neither 180 degrees nor a pole is special.  Rings that hold less than `least` square metres are left out."""
    B = part_boxes(L)
    pad = 0.03 * max(box[2] - box[0], box[3] - box[1])
    box = (box[0] - pad, box[1] - pad, box[2] + pad, box[3] + pad)
    q = _box_ring(box)
    c = _unit(np.array([[proj.lon0, proj.lat0]]))[0]
    far = float(np.arccos(np.clip(_unit(proj.inverse(q[:, 0], q[:, 1])) @ c, -1, 1)).max())
    mid = _unit(np.c_[0.5 * (B[:, 0] + B[:, 2]), 0.5 * (B[:, 1] + B[:, 3])])
    size = np.radians(np.hypot(B[:, 2] - B[:, 0], B[:, 3] - B[:, 1]))
    parts, closed = [], []
    opposite = Stereographic((proj.lon0 + 360.0) % 360.0 - 180.0, -proj.lat0)
    away = np.arccos(np.clip(mid @ c, -1, 1))
    for jj, j in enumerate(np.flatnonzero((away <= far + size) & ~_specks(L, least))):
        if jj % 256 == 0:
            _stop_check()
        ring = L.closed[j] and len(L.parts[j]) >= 3
        r = _dense(L.parts[j], ring)
        P = proj.forward(r[:, 0], r[:, 1])
        near = ((P >= (box[0], box[1])) & (P <= (box[2], box[3]))).all(axis=1)
        if ring and near.any() and size[j] > 0.9 * (math.pi - far) and _around(r, opposite):    # land that holds the place opposite the middle: on this plane it lies outside its ring
            w = clip_ring(P, box)
            for P in [_box_ring(box)] + ([w] if len(w) >= 3 else []):
                parts.append(proj.inverse(P[:, 0], P[:, 1]))
                closed.append(True)
            continue
        if near.all():
            parts.append(r)
        elif near.any():
            if not ring:
                got = clip_open(P, box)
            else:
                P = clip_ring(P, box)
                got = [P] if len(P) >= 3 else []
            for P in got:
                parts.append(proj.inverse(P[:, 0], P[:, 1]))
                closed.append(ring)
            continue
        elif ring and size[j] >= away[j] and _around(r, proj):                    # all of the region is on this land
            parts.append(proj.inverse(q[:, 0], q[:, 1]))
        else:
            continue
        closed.append(ring)
    return LineLayer(L.name, L.path, L.crs, parts, closed, L.notes)


def _around(ring, proj):
    """Whether a ring holds the middle of a region, seen from the pole nearer to it."""
    p = PolarStereographic(proj.lat0 < 0)
    e = p.forward(ring[:, 0], ring[:, 1])
    from .domain import inpoly
    hit = bool(inpoly(p.forward(np.array([proj.lon0]), np.array([proj.lat0])), ring_edges([e]))[0])
    turn = np.unwrap(np.r_[ring[:, 0], ring[0, 0]], period=360.0)
    if abs(turn[-1] - turn[0]) > 180 and (ring[:, 1].mean() < 0) != p.south:       # land about the other pole looks inside out here
        return not hit
    return hit


def region_nests(nests, plan):
    """The nests of a region's own domain: the cut of the global one, then the finer ones."""
    proj = Stereographic(*plan["at"])
    q = _box_ring(plan["cut"])
    ring = proj.inverse(q[:, 0], q[:, 1])
    got, least = {}, _least([nests[0]] + [nests[k] for k in plan["nests"]])
    cut = lambda layers: [got.setdefault(id(L), _cut_out(L, proj, plan["cut"], least)) for L in layers]
    first = dataclasses.replace(_limited(nests[0]), globe=False, outline=[ring], transition=None, shorelines=cut(nests[0].shorelines))
    return [first] + [dataclasses.replace(nests[k], outline=_rings_of(nests[k]), shorelines=cut(nests[k].shorelines)) for k in plan["nests"]]


# ----------------------------------------------------------------------------- the whole
class Piece:
    """A domain on its own plane, and which of the numbers of all nests its nests have."""

    def __init__(self, domain, numbers, core=None):
        self.domain, self.numbers, self.core, self.size = domain, np.asarray(numbers), core, None
        self.proj = domain.proj
        if core is not None:                                  # the core lies within this circle on the mesh's plane
            q = _box_ring(core)
            ll = self.proj.inverse(q[:, 0], q[:, 1])
            P = MESH_PLANE.forward(ll[:, 0], ll[:, 1])
            self.lo, self.up = P.min(axis=0), P.max(axis=0)      # the region may hold the North Pole: a box still holds it

    def there(self, P):
        """Points of the mesh's plane on this one, and how much more the mesh's plane stretches there."""
        if isinstance(self.proj, PolarStereographic):
            if not self.proj.south:
                return P, 1.0
            q = 4 * R * R / np.maximum((P * P).sum(axis=1), 1e-9)
            Q = np.c_[P[:, 0] * q, -P[:, 1] * q]
        else:
            ll = MESH_PLANE.inverse(P[:, 0], P[:, 1])
            Q = self.proj.forward(ll[:, 0], ll[:, 1])
        return Q, MESH_PLANE.scale(P) / self.proj.scale(Q)

    def back(self, Q):
        if isinstance(self.proj, PolarStereographic):
            if not self.proj.south:
                return Q
            q = 4 * R * R / np.maximum((Q * Q).sum(axis=1), 1e-9)
            return np.c_[Q[:, 0] * q, -Q[:, 1] * q]
        ll = self.proj.inverse(Q[:, 0], Q[:, 1])
        return MESH_PLANE.forward(ll[:, 0], ll[:, 1])

    def holds(self, P):
        """Which points of the mesh's plane lie in the core of a region."""
        near = np.flatnonzero((P >= self.lo).all(axis=1) & (P <= self.up).all(axis=1))
        out = np.zeros(len(P), bool)
        if len(near):
            Q, _ = self.there(P[near])
            c = self.core
            out[near] = (Q[:, 0] >= c[0]) & (Q[:, 0] <= c[2]) & (Q[:, 1] >= c[1]) & (Q[:, 1] <= c[3])
        return out


class GlobalDomain:
    """Stands in for domain.Domain where the first nest covers the globe.  Points are on the North Pole's plane."""

    whole_globe = True

    def __init__(self, nests, invert=False, progress=None, max_cells=None, need_dem=False):
        import time
        t0 = time.time()
        nests = [n for n in nests if n.enabled]
        if any(n.globe for n in nests[1:]):
            raise ValueError("only the first nest can cover the whole globe")
        G = nests[0]
        self.nests, self.invert, self.need_dem = nests, bool(invert), need_dem
        self.proj = MESH_PLANE
        self.h0 = min(n.h0 for n in nests)
        self.limit = float(SOUTH if G.south is None else G.south)
        say = progress or (lambda m: None)
        self._kw = dict(invert=invert, progress=progress, need_dem=need_dem)
        half = dataclasses.replace(_limited(G), outline=None)
        self.pieces = []
        for south in (False, True):
            say(f"the {'southern' if south else 'northern'} half of the globe")
            self.pieces.append(Piece(Half(half, south, self.limit, max_cells=max_cells or np.inf, **self._kw), [0]))
        self._make_regions()
        a = self.pieces[0].domain.data[0]
        ring = 2 * R * math.tan(math.radians(90 - self.limit) / 2) * np.c_[np.cos(np.linspace(0, 2 * np.pi, 1440, endpoint=False)),
                                                                            np.sin(np.linspace(0, 2 * np.pi, 1440, endpoint=False))]
        face = lambda g, halves: NS(dx=g.dx, nx=g.nx * halves, ny=g.ny, shape=(g.ny, g.nx * halves), scale_factor=lambda P: MESH_PLANE.scale(P))
        self.data = [NS(nest=G, grid=face(a.grid, 2), outline=[ring], outline_edges=ring_edges([ring]), land=[], coast=[], open_lines=[], z=None,
                        weirs=[], times={}, notes=["the whole globe, in two halves"] + [f"{w}: " + "; ".join(p.domain.data[0].notes)
                                                                                     for w, p in zip(("north", "south"), self.pieces)])]
        for k in range(1, len(nests)):
            p, d = self._data_of(k)
            rings = [p.back(np.asarray(r)) for r in d.outline]
            self.data.append(NS(nest=nests[k], grid=face(d.grid, 1), outline=rings, outline_edges=ring_edges(rings), land=[], coast=[], open_lines=[],
                                z=None, weirs=d.weirs, times=d.times, notes=list(d.notes)))
        self.notes = [f"the whole globe with {len(nests) - 1} finer nest{'s' if len(nests) != 2 else ''} in {len(self.pieces) - 2} "
                      f"region{'s' if len(self.pieces) != 3 else ''}; {len(self.A):,} boundary segments; {time.time() - t0:.1f} s"]
        o = G.size or EF.SizeOptions()
        if not math.isfinite(EF.size_range(G.h0, o)[1]):
            self.notes.append(f"no largest size set for the whole globe: {largest_size(G) / 1000:g} km is used (five times its smallest)")
        if self.open_south:
            self.notes.append("warning: there is water at the southern limit: the shoreline has no Antarctica, or it stops short of the "
                              "South Pole; the mesh gets an open boundary there")

    def _data_of(self, k):
        for p in self.pieces[2:]:
            i = np.flatnonzero(p.numbers == k)
            if len(i):
                return p, p.domain.data[int(i[0])]
        raise KeyError(k)

    def _make_regions(self):
        del self.pieces[2:]
        self.plans = plan_regions(self.nests)
        for g in self.plans:
            _stop_check()
            self.pieces.append(Piece(Domain(region_nests(self.nests, g), proj=Stereographic(*g["at"]), **self._kw), [0] + g["nests"], g["core"]))
        self._A = None

    @property
    def open_south(self):
        """Whether water reaches the southern limit."""
        d = self.pieces[1].domain
        t = np.linspace(0, 2 * np.pi, 360, endpoint=False)
        r = 2 * R * math.tan(math.radians(90 + self.limit) / 2) + 2 * d.data[0].grid.dx
        return bool((d.sdf(r * np.c_[np.cos(t), np.sin(t)]) < 0).any())

    # -- which piece
    def owner(self, P):
        P = np.asarray(P, float).reshape(-1, 2)
        w = ((P * P).sum(axis=1) > 4 * R * R).astype(int)
        for i, p in enumerate(self.pieces[2:], start=2):
            w[p.holds(P)] = i
        return w

    def each(self, P):
        """(piece, which points, those points on its plane, ratio of the stretches) for every piece that owns some."""
        P = np.asarray(P, float).reshape(-1, 2)
        w = self.owner(P)
        for i, p in enumerate(self.pieces):
            s = np.flatnonzero(w == i)
            if len(s):
                Q, k = p.there(P[s])
                yield p, s, Q, k

    # -- as Domain
    def sdf(self, P, exact_band=2.0):
        if len(P) > par.GRAIN:
            return par.rows(lambda s: self.sdf(P[s], exact_band), len(P))
        out = np.empty(len(P))
        for p, s, Q, k in self.each(P):
            out[s] = p.domain.sdf(Q, exact_band) * k
        return out

    def inside(self, P):
        out = np.zeros(len(P), bool)
        for p, s, Q, _ in self.each(P):
            out[s] = p.domain.inside(Q)
        return out

    def project(self, P):
        out = np.array(P, float)
        for p, s, Q, _ in self.each(P):
            out[s] = p.back(p.domain.project(Q))
        return out

    def _numbered(self, name, P):
        out = np.full(len(P), -1)
        for p, s, Q, _ in self.each(P):
            g = getattr(p.domain, name)(Q)
            out[s] = np.where(g >= 0, p.numbers[np.maximum(g, 0)], -1)
        return out

    def nest_of(self, P):
        return self._numbered("nest_of", P)

    def grid_of(self, P):
        return self._numbered("grid_of", P)

    def to_lonlat(self, P):
        return self.proj.inverse(P[:, 0], P[:, 1])

    def from_lonlat(self, ll):
        return self.proj.forward(ll[:, 0], ll[:, 1])

    def lonlat_box(self):
        """What a picture of the domain shows (Mercator cannot reach the poles)."""
        return np.array([-180.0, max(self.limit, -89.0)]), np.array([180.0, 89.0])

    def _segments(self):
        if self._A is None:
            A, B, F, own = [], [], [], []
            for i, p in enumerate(self.pieces):
                a, b = p.domain.A, p.domain.B
                m = p.back(0.5 * (a + b)) if len(a) else np.zeros((0, 2))
                s = self.owner(m) == i
                A.append(p.back(a[s])); B.append(p.back(b[s])); F.append(p.domain.outline_flag[s]); own.append(np.full(int(s.sum()), i))
            self._A = [np.concatenate(v) for v in (A, B, F, own)]
        return self._A

    A = property(lambda self: self._segments()[0])
    B = property(lambda self: self._segments()[1])
    outline_flag = property(lambda self: self._segments()[2])

    def boundary_lines_lonlat(self):
        from .domain import link_segments
        A, B, _, own = self._segments()
        out = []
        for i, p in enumerate(self.pieces):
            s = own == i
            if not s.any():
                continue
            Q, _ = p.there(np.vstack([A[s], B[s]]))
            n = int(s.sum())
            for l in link_segments(np.stack([Q[:n], Q[n:]], axis=1), tol=1e-5 * self.h0):
                out += cut_at_180(self.pieces[i].proj.inverse(l[:, 0], l[:, 1]))
        return out

    def on_outline(self, ll):
        P = self.from_lonlat(np.asarray(ll, float))
        out = np.zeros(len(P), bool)
        for p, s, Q, _ in self.each(P):
            out[s] = p.domain.on_outline(p.proj.inverse(Q[:, 0], Q[:, 1]))
        return out

    def area(self):
        total = 0.0
        for p in self.pieces[:2]:
            d = p.domain.data[0]
            k = d.grid.scale_factor()
            total += float((1.0 / np.square(k[d.region & d.mask & (k <= 2.0)], dtype=float)).sum()) * d.grid.dx ** 2
        return total

    # -- weirs: made on their piece's plane, where their width and spacing are true, and carried over
    def _weir_list(self):
        out = []
        for i, p in enumerate(self.pieces):
            for j, w in enumerate(p.domain.all_weirs()):
                mid = p.back(w.crest[len(w.crest) // 2][None])
                if self.owner(mid)[0] != i:
                    continue
                k = float(MESH_PLANE.scale(mid)[0] / p.proj.scale(p.there(mid)[0])[0])
                go = lambda q: p.back(q) if len(q) else q
                out.append((dataclasses.replace(w, crest=go(w.crest), front=go(w.front), back=go(w.back), width=w.width * k, spacing=w.spacing * k),
                            i, j, int(p.numbers[p.domain.weir_nest[j]]), k))
        return out

    def all_weirs(self):
        return [w[0] for w in self._weir_list()]

    @property
    def weir_nest(self):
        return [w[3] for w in self._weir_list()]

    @property
    def weir_stretch(self):
        """How much each weir's width and spacing are stretched on the mesh's plane."""
        return [float(MESH_PLANE.scale(w[0].crest[len(w[0].crest) // 2][None])[0]) for w in self._weir_list()]

    def check_weirs(self):
        from .weirs import check_weirs
        W = self._weir_list()
        number = {(i, j): n for n, (_, i, j, _, _) in enumerate(W)}
        out = []
        for i, p in enumerate(self.pieces):
            if p.domain.all_weirs():
                for q in check_weirs(p.domain):
                    if (i, q["weir"]) in number:
                        out.append({**q, "weir": number[(i, q["weir"])], "other": number.get((i, q["other"])), "inner": (i, q),
                                    "at": p.back(np.atleast_2d(np.asarray(q["at"], float)))[0].tolist()})
        return out

    def cut_back(self, issue):
        from .weirs import cut_back
        i, q = issue["inner"]
        return cut_back(self.pieces[i].domain, q)

    # -- the first points of a mesh
    def first_points(self, size, rng, init="lattice", max_nodes=8_000_000):
        from .meshgen import first_points
        out, n = [], 0
        for i, p in enumerate(self.pieces):
            q = p.back(first_points(p.domain, p.size, rng, init, max_nodes - n))
            q = q[self.owner(q) == i]
            n += len(q)
            out.append(q)
        return np.vstack(out)


def cut_at_180(l):
    """The pieces of a longitude/latitude line that do not jump from one side of the map to the other."""
    l = l.copy()
    l[:, 0] = (l[:, 0] + 180.0) % 360.0 - 180.0
    j = np.flatnonzero(np.abs(np.diff(l[:, 0])) > 180) + 1
    return [q for q in np.split(l, j) if len(q) > 1]


class GlobalSize:
    """Stands in for edgefx.SizeField over a GlobalDomain."""

    def __init__(self, domain, rate=None, width=None, progress=None):
        D = self.domain = domain
        for p in D.pieces:                                   # settings may have changed since the domain was built
            first = _limited(D.data[0].nest)
            for d, k in zip(p.domain.data, p.numbers):
                src = first if k == 0 else D.data[k].nest
                dems = [id(x) for x in d.nest.dems]
                d.nest.size, d.nest.features, d.nest.channels, d.nest.dems = src.size, src.features, src.channels, src.dems
                d.nest.transition = None if k == 0 else src.transition
                if dems != [id(x) for x in src.dems]:
                    d.z = None
        D.nests = [d.nest for d in D.data]
        need = plan_regions(D.nests)
        wider = lambda a, b: any(x < y - 1 for x, y in zip((a["cut"][0], a["cut"][1], -a["cut"][2], -a["cut"][3]), (b["cut"][0], b["cut"][1], -b["cut"][2], -b["cut"][3])))
        if [g["nests"] for g in need] != [g["nests"] for g in D.plans] or any(wider(a, b) for a, b in zip(need, D.plans)):
            D._make_regions()                                # sizes now reach farther from the finer nests than allowed for
        for p in D.pieces[:2]:
            _stop_check()
            if progress:
                progress("sizes over " + ("the southern half" if p.proj.south else "the northern half"))
            p.size = None
            N = EF.build_nest_size(p.domain, 0)
            N.parts = {k: None for k in N.parts}              # only the names: each is as large as the grid
            p.size = EF.SizeField(p.domain, [N])
        for p in D.pieces[2:]:
            p.size = EF.build_size(p.domain, rate=rate, width=width, progress=progress)
        n = len(D.data)
        self.nests, self.rates, self.tiles, self.notes = [None] * n, [None] * n, [], []
        S = [p.size.nests[0] for p in D.pieces[:2]]
        lo = [float(np.nanmin(N.H[p.domain.data[0].region])) for N, p in zip(S, D.pieces)]
        up = [float(np.nanmax(N.H[p.domain.data[0].region])) for N, p in zip(S, D.pieces)]
        self.nests[0] = EF.NestSize(None, np.array([min(lo), max(up)]), S[0].parts, S[0].dt, sorted(set(S[0].notes + S[1].notes)))
        for p in D.pieces[2:]:
            for i, k in enumerate(p.numbers):
                if k:
                    self.nests[k], self.rates[k] = p.size.nests[i], (p.size.rates or [None] * len(p.numbers))[i]
            for t in p.size.notes:                            # "around nest 2 ...": with the numbers of all nests
                for i in range(len(p.numbers) - 1, 0, -1):
                    t = t.replace(f"nest {i + 1} ", f"nest <{p.numbers[i] + 1}> ")
                self.notes.append(t.replace("<", "").replace(">", ""))
        self.h0 = float(min(p.size.h0 for p in D.pieces))

    def __call__(self, P):
        P = np.asarray(P, float).reshape(-1, 2)
        if len(P) > par.GRAIN:
            return par.rows(lambda s: self(P[s]), len(P))
        out = np.empty(len(P))
        for p, s, Q, k in self.domain.each(P):
            out[s] = p.size(Q) / p.domain.data[0].grid.scale_factor(Q) * MESH_PLANE.scale(P[s])
        return out

    def estimate_nodes(self, per_nest=False):
        shares = np.zeros(len(self.domain.data))
        for i, p in enumerate(self.domain.pieces):
            D = p.domain
            for j, (d, N) in enumerate(zip(D.data, p.size.nests)):
                own = d.region & d.mask
                G = d.grid
                if i < 2:
                    own &= G.scale_factor() <= 2.0
                y, x = np.nonzero(own)
                for a in range(0, len(y), 4_000_000):
                    yy, xx = y[a:a + 4_000_000], x[a:a + 4_000_000]
                    Q = np.c_[G.xs[xx], G.ys[yy]]
                    keep = np.ones(len(Q), bool)
                    if j + 1 < len(D.data):
                        keep &= D.nest_of(Q) <= j
                    if len(self.domain.pieces) > 2:
                        keep &= self.domain.owner(p.back(Q)) == i
                    h = N.H[yy[keep], xx[keep]].astype(float)
                    shares[p.numbers[j]] += float((1.0 / (h ** 2 * math.sqrt(3) / 2 * G.scale_factor(Q[keep]) ** 2)).sum()) * G.dx ** 2
        return [int(v) for v in shares] if per_nest else int(shares.sum())


def make_domain(nests, **kw):
    """The meshing domain of some nests: a Domain, or a GlobalDomain when the first covers the whole globe."""
    on = [n for n in nests if n.enabled]
    return (GlobalDomain if any(n.globe for n in on[1:]) or on and on[0].globe else Domain)(nests, **kw)
