"""Meshing domains with nests (OceanMesh2D geodata, multiscale).

A Nest is a region (outline polygon or box) with its own shoreline, elevation models, smallest element size
h0 and sizing options.  Nests are listed coarse to fine; inside a nest the finest nest containing a point
decides whether it is water.  The Domain combines them in one local transverse Mercator projection and
answers two questions fast enough for mesh generation:

* sdf(P):     signed distance to the domain boundary (negative inside).  Each nest keeps the distance on a
              grid of h0/2 cells (a distance transform of its rasterised water mask), so most points cost one
              bilinear lookup; points within about two cells of the boundary get the exact distance to the
              boundary segments and an exact inside test.
* project(P): the nearest point on the boundary (for points that leave the domain).

Shoreline sources: closed land polygons from vector files, a contour of the elevation model (level, usually
0 m), or both with a floodplain level (water where the vector data says water or the ground is below that
elevation).  Outlines are resampled every h0/2 and smoothed with an n-point moving average; land polygons
smaller than (p*h0)^2 are dropped (p = 4), as in the paper.

Author: Keith Roberts.
"""
from __future__ import annotations

import math
import time
from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from .contour import contour_segments, link_segments
from .grid import Grid, edt, elevation_on_grid, rasterize_rings, ring_edges
from .mesh import TransverseMercator
from .cancel import check as _stop_check
from .weirs import make_weir, subdivide
from . import parallel as par
from . import progress as _progress


# ----------------------------------------------------------------------------- polygon helpers (planar)
def ring_area(r):
    x, y = r[:, 0], r[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def resample(part, spacing, closed):
    q = np.vstack([part, part[:1]]) if closed else part
    seg = np.hypot(*np.diff(q, axis=0).T)
    s = np.r_[0, np.cumsum(seg)]
    total = s[-1]
    if total <= 0:
        return part[:1]
    n = max(int(math.ceil(total / spacing)), 3 if closed else 1)
    t = np.linspace(0, total, n + (0 if closed else 1), endpoint=not closed)
    return np.c_[np.interp(t, s, q[:, 0]), np.interp(t, s, q[:, 1])]


def smooth(part, window, closed):
    """n-point moving average (OceanMesh2D geodata 'window'); the ends of open lines stay put."""
    if window is None or window < 3 or len(part) < window + 2:
        return part
    k = np.ones(window) / window
    h = window // 2
    if closed:
        q = np.vstack([part[-h:], part, part[:h]])
        return np.c_[np.convolve(q[:, 0], k, "valid"), np.convolve(q[:, 1], k, "valid")]
    out = part.copy()
    out[h:-h] = np.c_[np.convolve(part[:, 0], k, "valid"), np.convolve(part[:, 1], k, "valid")]
    return out


def chaikin(part, iterations=3, closed=True):
    """Chaikin corner cutting: each pass replaces every corner by two points at 1/4 and 3/4 of its edges, so a
    jagged outline converges to a smooth (quadratic B-spline) curve inside it; open lines keep their ends."""
    q = np.asarray(part, float)
    for _ in range(max(0, int(iterations))):
        if len(q) < 3:
            break
        a = q if closed else q[:-1]
        b = np.roll(q, -1, axis=0) if closed else q[1:]
        new = np.empty((2 * len(a), 2))
        new[0::2] = 0.75 * a + 0.25 * b
        new[1::2] = 0.25 * a + 0.75 * b
        q = new if closed else np.vstack([q[:1], new, q[-1:]])
    return q


def spline_ring(part, closed=True, samples=None):
    """A smooth curve through the given points: periodic cubic spline for closed rings, natural cubic
    spline for open lines, parameterised by chord length."""
    from scipy.interpolate import CubicSpline
    q = np.asarray(part, float)
    if closed and len(q) > 1 and np.allclose(q[0], q[-1]):
        q = q[:-1]
    if len(q) < 3:
        return q
    qq = np.vstack([q, q[:1]]) if closed else q
    d = np.hypot(*np.diff(qq, axis=0).T)
    keep = np.r_[True, d > 1e-12 * max(d.max(), 1e-30)]
    qq, t = qq[keep], np.r_[0, np.cumsum(d[keep[1:]])]
    if closed:
        qq[-1] = qq[0]
    cs = CubicSpline(t, qq, bc_type="periodic" if closed else "natural")
    n = samples or max(64, 16 * len(q))
    tt = np.linspace(0, t[-1], n, endpoint=not closed)
    return cs(tt)


def smooth_outline(part, closed=True, method="spline", iterations=3, spacing=None, to_xy=None, from_xy=None):
    """Smooth and resample an outline.  method 'spline' passes a smooth curve through the corners (best for a
    few clicked points), 'chaikin' cuts corners (best for dense, jagged outlines), 'none' only resamples.
    spacing: distance between the new points, in the units of to_xy (metres for a local projection)."""
    q = np.asarray(part, float)
    if closed and len(q) > 1 and np.allclose(q[0], q[-1]):
        q = q[:-1]
    xy = to_xy(q) if to_xy else q
    if method == "spline":
        xy = spline_ring(xy, closed)
    elif method == "chaikin":
        xy = chaikin(xy, iterations, closed)
    if spacing:
        xy = resample(xy, float(spacing), closed)
    out = from_xy(xy) if from_xy else xy
    return np.vstack([out, out[:1]]) if closed else out


def clip_ring(r, box):
    """Sutherland-Hodgman clipping of a closed ring to a rectangle."""
    x0, y0, x1, y1 = box
    P = r
    for axis, v, sgn in [(0, x0, 1), (0, x1, -1), (1, y0, 1), (1, y1, -1)]:
        if len(P) == 0:
            break
        Q = np.roll(P, -1, axis=0)
        a = sgn * (P[:, axis] - v) >= 0
        b = sgn * (Q[:, axis] - v) >= 0
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            den = Q[:, axis] - P[:, axis]
            t = np.where(den == 0, 0.0, (v - P[:, axis]) / np.where(den == 0, 1.0, den))
            X = P + t[:, None] * (Q - P)
        P = np.stack([X, Q], axis=1)[np.stack([a != b, b], axis=1)]
    return P


def without_narrow_water(grid, land, width, scale=None, min_area=0.0):
    """Land rings with the water taken out that is narrower than `width` (metres): what a disc of that width cannot reach.  Inlets,
    creeks and gaps between islands that one element could not cross close up; everywhere else the shoreline stays where it was.
    scale(P): how much the plane stretches lengths at P, where it does.  Rings smaller than min_area are dropped."""
    if not land or width <= 0:
        return land
    dx, rad = grid.dx, 0.5 * width
    lines = [np.vstack([a, a[:1]]) for a in land]
    coast = [resample(a, 0.12 * dx, False) for a in lines]
    whose = np.repeat(np.arange(len(coast)), [len(a) for a in coast])
    coast = np.vstack(coast)
    x0, y0, x1, y1 = grid.box
    e = 1e-6 * dx
    rim = (coast[:, 0] < x0 + e) | (coast[:, 1] < y0 + e) | (coast[:, 0] > x1 - e) | (coast[:, 1] > y1 - e)
    coast, whose = coast[~rim], whose[~rim]
    wet = ~rasterize_rings(grid, land, ring_edges(land))
    if not len(coast) or wet.all():
        return land
    P = grid.points()
    k = np.ones(len(P)) if scale is None else np.asarray(scale(P), float)
    most = rad * float(k.max()) + 3 * dx

    def reach(points):                                             # true distance to the nearest of the points, as far as it matters
        T, hit = cKDTree(points), np.zeros(grid.shape, bool)
        j, i = np.rint((points[:, 0] - x0) / dx).astype(np.int64), np.rint((points[:, 1] - y0) / dx).astype(np.int64)
        ok = (i >= 0) & (j >= 0) & (i < grid.ny) & (j < grid.nx)
        hit[i[ok], j[ok]] = True
        out = most / k
        c = np.flatnonzero(edt(grid, hit).ravel() < most + 1.5 * dx)
        if len(c):
            out[c] = par.rows(lambda s: np.minimum(T.query(P[c[s]], distance_upper_bound=most)[0], most) / k[c[s]], len(c))
        return out
    d = reach(coast)
    w = wet.ravel()
    disc = contour_segments((rad - np.where(w, d, -d)).reshape(grid.shape), 0.0, grid.x0, grid.y0, dx)    # where a disc's middle can go
    if not len(disc):
        return [np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]])]
    a, b = disc[:, 0], disc[:, 1]
    d2 = reach(np.vstack([a + t * (b - a) for t in (0.0, 0.2, 0.4, 0.6, 0.8)]))
    f = np.where(w & (d >= rad), -np.minimum(d2, rad) - rad, d2 - rad)
    Z = f.reshape(grid.shape).copy()
    for edge in (Z[0], Z[-1], Z[:, 0], Z[:, -1]):                  # land that runs off the grid ends at its rim
        np.minimum(edge, -1e-6 * rad, out=edge)
    segs = contour_segments(Z, 0.0, grid.x0, grid.y0, dx)
    T, out = cKDTree(coast), []
    for q in link_segments(segs):
        if len(q) < 4 or np.hypot(*(q[0] - q[-1])) > 1e-3 * dx:
            continue
        q = q[:-1]
        c = float(scale(q.mean(axis=0)[None])[0]) if scale is not None else 1.0
        if abs(ring_area(q)) / c ** 2 < min_area:
            continue
        near, i = T.query(q)                                       # onto the shoreline itself where it is still the edge
        inside = (q[:, 0] > x0 + dx) & (q[:, 1] > y0 + dx) & (q[:, 0] < x1 - dx) & (q[:, 1] < y1 - dx)
        on = (near < 0.45 * dx) & inside
        q = np.where(on[:, None], coast[i], q)
        j = np.roll(i, -1)                                         # and along it between two such places: a headland keeps its corner
        n = np.where(on & np.roll(on, -1) & (whose[i] == whose[j]) & (np.abs(j - i) * 0.12 < 4), np.maximum(np.abs(j - i) - 1, 0), 0)
        at = np.repeat(np.arange(len(q)), n + 1)
        step = np.arange(len(at)) - np.repeat(np.cumsum(n + 1) - n - 1, n + 1)
        q = np.where((step == 0)[:, None], q[at], coast[np.clip(i[at] + np.sign(j - i)[at] * step, 0, len(coast) - 1)])
        q = q[np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 1e-9 * dx]]
        if len(q) >= 3:
            out.append(q)
    return out


def part_boxes(L):
    """Bounding boxes (lon0, lat0, lon1, lat1) of every part of a line layer, computed once and kept on it,
    so that choosing the parts near a nest does not visit every vertex of a large file each time."""
    B = getattr(L, "_part_boxes", None)
    if B is not None and len(B) == len(L.parts):
        return B
    B = np.full((len(L.parts), 4), np.nan)
    step = 20000
    for s0 in range(0, len(L.parts), step):
        _stop_check()
        chunk = L.parts[s0:s0 + step]
        lens = np.array([len(p) for p in chunk])
        k = np.flatnonzero(lens > 0)
        if not len(k):
            continue
        allp = np.concatenate([np.asarray(chunk[i], float)[:, :2] for i in k])
        starts = np.r_[0, np.cumsum(lens[k])[:-1]]
        B[s0 + k, 0] = np.minimum.reduceat(allp[:, 0], starts)
        B[s0 + k, 1] = np.minimum.reduceat(allp[:, 1], starts)
        B[s0 + k, 2] = np.maximum.reduceat(allp[:, 0], starts)
        B[s0 + k, 3] = np.maximum.reduceat(allp[:, 1], starts)
    try:
        L._part_boxes = B
    except AttributeError:
        pass
    return B


def clip_open(line, box):
    """The pieces of an open line inside a rectangle, each with one vertex beyond the edge where it leaves
    (so that the clipped piece still reaches the rectangle's border)."""
    x0, y0, x1, y1 = box
    inside = (line[:, 0] >= x0) & (line[:, 0] <= x1) & (line[:, 1] >= y0) & (line[:, 1] <= y1)
    if inside.all():
        return [line]
    keep = inside.copy()
    keep[1:] |= inside[:-1]
    keep[:-1] |= inside[1:]
    out, idx = [], np.flatnonzero(keep)
    if not len(idx):
        return out
    breaks = np.flatnonzero(np.diff(idx) > 1)
    for run in np.split(idx, breaks + 1):
        if len(run) >= 2:
            out.append(line[run])
    return out


def inpoly(pts, edges, bands=None):
    """Even-odd point-in-polygon for many points against many edges ((m, 2, 2)), exact, using horizontal
    bands so each point meets only the edges crossing its band."""
    n = len(pts)
    inside = np.zeros(n, bool)
    if n == 0 or len(edges) == 0:
        return inside
    ya, yb = np.minimum(edges[:, 0, 1], edges[:, 1, 1]), np.maximum(edges[:, 0, 1], edges[:, 1, 1])
    lo, hi = min(pts[:, 1].min(), ya.min()), max(pts[:, 1].max(), yb.max())
    K = bands or int(min(8192, max(16, math.sqrt(len(edges)) * 4)))
    h = (hi - lo) / K if hi > lo else 1.0
    pb = np.clip(((pts[:, 1] - lo) / h).astype(np.int64), 0, K - 1)
    e0 = np.clip(((ya - lo) / h).astype(np.int64), 0, K - 1)
    e1 = np.clip(((yb - lo) / h).astype(np.int64), 0, K - 1)
    cnt = e1 - e0 + 1
    eid = np.repeat(np.arange(len(edges)), cnt)
    band = np.repeat(e0, cnt) + (np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt))
    order = np.argsort(band, kind="stable")
    eid, band = eid[order], band[order]
    bstart = np.searchsorted(band, np.arange(K + 1))
    porder = np.argsort(pb, kind="stable")
    pstart = np.searchsorted(pb[porder], np.arange(K + 1))
    x1, y1, x2, y2 = edges[:, 0, 0], edges[:, 0, 1], edges[:, 1, 0], edges[:, 1, 1]

    def band_of(k):
        pi = porder[pstart[k]:pstart[k + 1]]
        ei = eid[bstart[k]:bstart[k + 1]]
        if len(pi) == 0 or len(ei) == 0:
            return
        X1, Y1, X2, Y2 = x1[ei], y1[ei], x2[ei], y2[ei]
        run, rise = X2 - X1, np.where(Y2 == Y1, 1e-300, Y2 - Y1)
        step = max(1, 250_000 // max(len(ei), 1))
        for c in range(0, len(pi), step):
            p = pi[c:c + step]
            px, py = pts[p, 0][:, None], pts[p, 1][:, None]
            cross = (Y1 > py) != (Y2 > py)
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                xint = X1 + (py - Y1) * run / rise
            inside[p] = (np.count_nonzero(cross & (px < xint), axis=1) % 2) == 1
    bands_in = np.unique(pb)
    if n < 20_000:
        for k in bands_in:
            band_of(k)
    else:
        par.each(lambda s: [band_of(k) for k in bands_in[s]], len(bands_in), 16)
    return inside


def segment_project(P, A, B, tree, k=6, full=False):
    """Nearest point on a set of segments A-B (whose midpoints are in `tree`) and the distance to it
    (with full=True also the segment index and the position t along it)."""
    k = min(k, len(A))
    if len(P) > par.GRAIN:                                # in pieces: they fit in a core's cache, and several go at a time
        return par.rows(lambda s: segment_project(P[s], A, B, tree, k, full), len(P))
    _, idx = tree.query(P, k=k, workers=1)
    idx = idx.reshape(len(P), k)
    a, b = A[idx], B[idx]
    ab = b - a
    t = np.clip(((P[:, None, :] - a) * ab).sum(-1) / np.maximum((ab * ab).sum(-1), 1e-300), 0, 1)
    q = a + t[..., None] * ab
    d = np.hypot(*(P[:, None, :] - q).transpose(2, 0, 1))
    m = np.argmin(d, axis=1)
    r = np.arange(len(P))
    if full:
        return q[r, m], d[r, m], idx[r, m], t[r, m]
    return q[r, m], d[r, m]


# ----------------------------------------------------------------------------- nests
@dataclass
class Nest:
    """One region of a (possibly multiscale) domain.  Geometry is given in longitude/latitude."""
    name: str = "domain"
    outline: list | None = None            # closed rings (n, 2) lon/lat; None: the extent of the data
    shorelines: list = field(default_factory=list)     # LineLayers (closed parts are land polygons)
    dems: list = field(default_factory=list)           # RasterLayers, later ones take precedence (coarsest to finest)
    h0: float = 1000.0
    min_area: float | None = None          # m^2; default (4 h0)^2
    window: int = 0                        # moving average of shoreline vertices (OceanMesh2D 'window'); off by default
                                           # because it moves the meshing boundary off the shoreline
    narrow: float = 0.0                    # water narrower than this many times h0 is left out (0: every inlet is kept)
    source: str = "vector"                 # 'vector' | 'dem' (shoreline = contour of the elevation model)
    level: float = 0.0                     # contour level for source='dem' (metres, positive up)
    floodplain: float | None = None        # also mesh ground below this elevation (vector source) that water can reach: see seeds
    seeds: list | None = None              # (lon, lat) more places water comes from, besides the open water and both sides of every weir
    flood_area: list = field(default_factory=list)     # LineLayers with closed areas over land that are meshed too: a floodplain drawn already
    size: object = None                    # SizeOptions (oceanmeshstudio.edgefx); None: defaults
    features: list = field(default_factory=list)       # (LineLayer, h, rate, max) lines that attract refinement
    channels: list = field(default_factory=list)       # LineLayers of thalwegs (channel sizing)
    constraints: list = field(default_factory=list)    # LineLayers kept as mesh edges (fixed points)
    weirs: list = field(default_factory=list)          # (LineLayer, crest elevation, width m[, spacing m])
    enabled: bool = True
    globe: bool = False                    # the whole globe (first nest only; oceanmeshstudio.globe)
    south: float | None = None             # with globe: nothing is meshed south of this latitude (default -89)
    transition: dict | None = None         # into the coarser nests: mode, width, power, rate (edgefx.transition_of)


@dataclass
class _NestData:  # noqa: D101
    nest: Nest
    grid: Grid
    outline: list               # projected rings
    land: list                  # projected closed land rings (resampled, smoothed, filtered)
    open_lines: list            # projected open shoreline lines
    z: np.ndarray | None        # elevation on the grid (positive up) or None
    outline_edges: np.ndarray
    land_edges: np.ndarray
    region: np.ndarray | None = None      # grid cells inside the outline
    flood: list = field(default_factory=list)          # projected rings of the drawn floodplain
    flood_edges: np.ndarray | None = None
    zw: np.ndarray | None = None          # z for telling water from land: low ground that water does not reach is raised
    wet: np.ndarray | None = None         # cells the water reaches (with a floodplain level)
    shut: np.ndarray | None = None        # water inside the land that it does not reach (lakes)
    sdf: np.ndarray | None = None
    notes: list = field(default_factory=list)




class Domain:
    """The combined meshing domain of one or more nests, in a local transverse Mercator projection."""

    def __init__(self, nests, invert=False, progress=None, max_cells=12_000_000, need_dem=False, proj=None):
        t0 = time.time()
        say_cb = progress or (lambda msg: None)
        self._weir_tree = None                            # made at the first use of sdf
        nests = [n for n in nests if n.enabled]
        if not nests:
            raise ValueError("no nests to mesh")
        _progress.stage("Building the domain", 2 * len(nests) + 1)

        def say(msg):
            say_cb(msg)
            if msg.startswith("nest") or msg.startswith("boundary"):
                _progress.note("Building the domain: " + msg)
                if not msg.endswith("preparing shoreline and grid") or not msg.startswith("nest 1/"):
                    _progress.advance()
        self.invert = bool(invert)
        self.notes = []
        # the plane to work on, about the middle of the outermost nest
        self.proj = proj
        if proj is None:
            from .globe import own_plane
            self.proj, nests = own_plane(nests)
        self.h0 = min(n.h0 for n in nests)
        self.data = []
        for k, n in enumerate(nests):
            say(f"nest {k + 1}/{len(nests)} '{n.name}': preparing shoreline and grid")
            _stop_check()
            self.data.append(self._prepare(n, max_cells, need_dem))
        self._flood()
        # each nest's own region and combined water mask, then its signed distance grid
        def distances(kD):
            k, D = kD
            say(f"nest {k + 1}/{len(nests)}: signed distance on {D.grid.nx:,} x {D.grid.ny:,} cells")
            _stop_check()
            t_sdf = time.time()
            D.region = rasterize_rings(D.grid, D.outline, D.outline_edges)
            mask = self.mask_on(D.grid)
            bnd = np.zeros_like(mask)
            bnd[:-1, :] |= mask[:-1, :] != mask[1:, :]
            bnd[1:, :] |= mask[:-1, :] != mask[1:, :]
            bnd[:, :-1] |= mask[:, :-1] != mask[:, 1:]
            bnd[:, 1:] |= mask[:, :-1] != mask[:, 1:]
            dist = edt(D.grid, bnd) + 0.5 * D.grid.dx * bnd      # a boundary cell is about half a cell away
            D.sdf = np.where(mask, -dist, dist).astype(np.float32)
            D.mask = mask
            D.times["signed distance"] = time.time() - t_sdf
            D.notes.append("time: " + ", ".join(f"{k2} {v:.1f} s" for k2, v in D.times.items()))
        par.over(distances, enumerate(self.data), most=par.room([60 * D.grid.nx * D.grid.ny for D in self.data]))
        say("boundary segments")
        _stop_check()
        self._build_boundary()
        self.notes.append(f"{len(self.data)} nest(s); {len(self.A):,} boundary segments; {time.time() - t0:.1f} s")

    # -- preparation
    @staticmethod
    def _extent_points(n: Nest):
        if n.globe:
            return np.array([[-180.0, -89.0], [180.0, 89.0]])
        if n.outline:
            return np.vstack(n.outline)
        pts = [p for L in n.shorelines for p in L.parts if len(p)]
        if pts:
            return np.vstack(pts)
        if n.dems:
            bb = np.array([L.lonlat_bbox() for L in n.dems])           # all of the stack
            return np.array([[bb[:, 0].min(), bb[:, 1].min()], [bb[:, 2].max(), bb[:, 3].max()]])
        raise ValueError(f"nest '{n.name}' has no outline, shoreline or elevation model")

    def _prepare(self, n: Nest, max_cells, need_dem):
        fwd = lambda a: self.proj.forward(a[:, 0], a[:, 1])
        sp = n.h0 / 2.0
        notes = []
        if n.outline:
            from .globe import as_drawn                       # sides as they are drawn on the map
            outline = [resample(fwd(as_drawn(r)), sp, True) for r in n.outline if len(r) >= 3]
        else:
            P = fwd(self._extent_points(n))
            b = np.r_[P.min(0), P.max(0)]
            outline = [resample(np.array([[b[0], b[1]], [b[2], b[1]], [b[2], b[3]], [b[0], b[3]]]), sp, True)]
            notes.append("no outline: the extent of the data is used")
        Po = np.vstack(outline)
        buf = 4 * n.h0
        box = (Po[:, 0].min() - buf, Po[:, 1].min() - buf, Po[:, 0].max() + buf, Po[:, 1].max() + buf)
        grid = Grid.covering(self.proj, box, sp, max_cells=max_cells)
        if grid.dx > sp * 1.01:
            notes.append(f"grid limited to {max_cells:,} cells: {grid.dx:,.0f} m cells (h0/2 = {sp:g} m)")
        min_area = (4 * n.h0) ** 2 if n.min_area is None else float(n.min_area)
        land, open_lines = [], []
        n_in = n_small = n_v = 0
        spacings = []
        # the box in lon/lat: its edges are curved there, so take points all along them, plus a margin
        t = np.linspace(0, 1, 65)
        ex = np.r_[box[0] + t * (box[2] - box[0]), np.full(65, box[2]), box[2] - t * (box[2] - box[0]), np.full(65, box[0])]
        ey = np.r_[np.full(65, box[1]), box[1] + t * (box[3] - box[1]), np.full(65, box[3]), box[3] - t * (box[3] - box[1])]
        llb = self.proj.inverse(ex, ey)
        lbox = (llb[:, 0].min() - 0.25, llb[:, 1].min() - 0.25, llb[:, 0].max() + 0.25, llb[:, 1].max() + 0.25)
        if not isinstance(self.proj, TransverseMercator):     # part of a whole-globe domain: its shorelines are cut to it already
            lbox = (-1e4, -91.0, 1e4, 91.0)
        t_shore = time.time()
        n_clipped = 0
        if n.source != "dem":
            for L in n.shorelines:
                PB = part_boxes(L)
                hit = np.flatnonzero(~((PB[:, 2] < lbox[0]) | (PB[:, 0] > lbox[2]) | (PB[:, 3] < lbox[1]) | (PB[:, 1] > lbox[3])))
                for jj, j in enumerate(hit):
                    if jj % 256 == 0:
                        _stop_check()
                    part, closed = L.parts[j], L.closed[j]
                    if len(part) < 2:
                        continue
                    b = PB[j]
                    if b[0] < lbox[0] or b[2] > lbox[2] or b[1] < lbox[1] or b[3] > lbox[3]:
                        # reaches beyond the nest's surroundings (a continent): cut it to them in lon/lat first,
                        # so only the part near the nest is projected (a ring stays a closed ring; the cut runs
                        # along the margin, outside the nest, where it does not shape the domain)
                        n_clipped += 1
                        if closed and len(part) >= 3:
                            part = clip_ring(np.asarray(part, float)[:, :2], lbox)
                            if len(part) < 3:
                                continue
                        else:
                            for piece in clip_open(np.asarray(part, float)[:, :2], lbox):
                                Pp = fwd(piece)
                                n_in += 1; n_v += len(piece)
                                open_lines.append(smooth(resample(Pp, sp, False), n.window, False))
                            continue
                    P = fwd(part)
                    pl, ph = P.min(axis=0), P.max(axis=0)
                    if ph[0] < box[0] or pl[0] > box[2] or ph[1] < box[1] or pl[1] > box[3]:
                        continue
                    n_in += 1
                    n_v += len(part)
                    if len(spacings) < 200:
                        st = max(1, len(P) // 2000)
                        spacings.append(np.hypot(*np.diff(P[::st], axis=0).T) / st)
                    if closed and len(P) >= 3:
                        if abs(ring_area(P)) < min_area:
                            n_small += 1
                            continue
                        C = clip_ring(P, box)
                        if len(C) >= 3 and abs(ring_area(C)) >= min_area:
                            land.append(smooth(resample(C, sp, True), n.window, True))
                    else:
                        open_lines.append(smooth(resample(P, sp, False), n.window, False))
            notes.append(f"{n_in:,} shoreline parts reach the nest ({n_v:,} vertices"
                         + (f"; {n_clipped:,} large ones cut to the nest's surroundings first" if n_clipped else "") + f"); {n_small:,} smaller than "
                         f"{min_area / 1e6:.3g} km2 dropped; {len(land):,} land polygons kept, resampled every {sp:g} m"
                         + (f" and smoothed over {n.window} points" if n.window and n.window >= 3 else ""))
            if spacings:
                s_all = np.concatenate(spacings)
                s_all = s_all[s_all > 0]
                if len(s_all):
                    notes.append(f"shoreline vertices about {np.median(s_all):,.0f} m apart (median)")
            if n.narrow and n.narrow > 0 and land:
                _stop_check()
                scale = None if isinstance(self.proj, TransverseMercator) else self.proj.scale
                land = [resample(q, sp, True) for q in without_narrow_water(grid, land, n.narrow * n.h0, scale, min_area)]
                notes.append(f"water narrower than {n.narrow * n.h0:,.0f} m ({n.narrow:g} h0) left out")
        t_shore = time.time() - t_shore
        weirs = []
        for w in n.weirs:
            L, crest, width, spacing = (list(w) + [None, None, None])[:4]
            width, spacing = float(width or n.h0 / 2), float(spacing or n.h0)
            if width <= 0 or spacing <= 0:
                raise ValueError(f"nest '{n.name}': a weir's width and spacing must be more than zero")
            lines = getattr(L, "parts", [L])
            for j, part in enumerate(lines):
                if len(part) < 2:
                    continue
                name = str(getattr(L, "name", "weir")) + (f", line {j + 1}" if len(lines) > 1 else "")
                W = fwd(np.asarray(part, float)[:, :2])
                k = 1.0 if isinstance(self.proj, TransverseMercator) else float(self.proj.scale(W.mean(axis=0)))      # metres on the plane
                weirs.append(make_weir(W, k * width, 1.0 if crest is None else crest, k * spacing,
                                       name, L if hasattr(L, "parts") else None, j))
        # cut out like islands, with edges short enough for the search by midpoints used by the signed distance
        weir_rings = [subdivide(w.ring, min(sp, 0.5 * w.spacing)) for w in weirs if w.ok]
        if weirs:
            notes.append(f"{len(weirs)} weir(s) cut into the domain")
        z = None
        t_dem = 0.0
        if n.dems and (need_dem or n.source == "dem" or n.floodplain is not None):
            _stop_check()
            t_dem = time.time()
            z = elevation_on_grid(grid, n.dems).astype(np.float32)
            t_dem = time.time() - t_dem
            have = np.isfinite(z).mean()
            notes.append(f"elevation sampled on the grid ({100 * have:.0f}% of cells covered)")
        if n.source == "dem":
            if z is None:
                raise ValueError(f"nest '{n.name}': shoreline from the elevation model needs an elevation model")
            notes.append(f"shoreline: the {n.level:g} m contour of the elevation model")
        D = _NestData(n, grid, outline, land, open_lines, z, ring_edges(outline), ring_edges(land), notes=notes)
        D.weirs, D.weir_rings, D.coast = weirs, weir_rings, land
        D.weir_edges = ring_edges(weir_rings) if weir_rings else None
        D.times = {"shorelines": t_shore, "elevation": t_dem}
        if n.flood_area and n.source != "dem":
            self._drawn_floodplain(D, sp)
        return D

    def _drawn_floodplain(self, D, sp):
        """The closed areas of a floodplain drawn already.  An open line is closed straight across when that stays on the water."""
        rings = []
        for L in D.nest.flood_area:
            parts = getattr(L, "parts", [L])
            closed = list(getattr(L, "closed", None) or [True] * len(parts))
            for p, shut in zip(parts, closed):
                if len(p) < 3:
                    continue
                q = self.from_lonlat(np.asarray(p, float)[:, :2])
                if not shut and np.hypot(*(q[0] - q[-1])) > 2 * sp:
                    t = np.linspace(0, 1, 200)[1:-1, None]
                    P = q[-1] + t * (q[0] - q[-1])
                    if (inpoly(P, D.land_edges) & inpoly(P, D.outline_edges)).any():
                        raise ValueError(f"nest '{D.nest.name}': the floodplain '{getattr(L, 'name', 'line')}' is an open line, and joining its ends crosses land. Draw it as a closed area round "
                                         "the land that may flood; its seaward side can lie anywhere in the water")
                rings.append(resample(q, sp, True))
        if rings:
            D.flood, D.flood_edges = rings, ring_edges(rings)
            D.notes.append(f"over land: {len(rings)} area{'s' if len(rings) != 1 else ''} of the drawn floodplain")

    # -- the floodplain by elevation: only what water can reach
    def _flood(self):
        """Like water let into a bathtub: from the open water, both sides of every weir and any seeds given, the flood spreads from cell to neighbouring cell over water and ground below the floodplain level.  Low ground behind
        higher ground stays out, and so do lakes it does not reach.  A finer nest is filled from the coarser ones along its edge, and from the seeds in it."""
        for k, D in enumerate(self.data):
            n, G = D.nest, D.grid
            if n.floodplain is None or D.z is None or n.source == "dem":
                continue
            _stop_check()
            region = rasterize_rings(G, D.outline, D.outline_edges)
            sea = ~rasterize_rings(G, D.land, D.land_edges) if D.land else np.zeros(G.shape, bool)
            low = np.isfinite(D.z) & (D.z < n.floodplain)
            can = (low | sea) & region
            lab, count = ndimage.label(can)
            start = np.zeros(G.shape, bool)
            seeds = [s for m in self.data for s in (m.nest.seeds or [])]
            if seeds:
                P = self.from_lonlat(np.asarray(seeds, float).reshape(-1, 2))
                ok, i, j = self._cells(G, P)
                start[i[ok], j[ok]] = True
                dry = int((~can[i[ok], j[ok]] & region[i[ok], j[ok]]).sum())
                if dry:
                    D.notes.append(f"{dry} seed{'s' if dry != 1 else ''} of the flood on ground above {n.floodplain:g} m: nothing starts there")
            for w in D.weirs:                              # both sides of a weir are wanted
                if w.ok:
                    out = w.front - w.back
                    out *= 1.5 * G.dx / np.maximum(np.hypot(*out.T), 1e-9)[:, None]
                    ok, i, j = self._cells(G, np.vstack([w.front + out, w.back - out]))
                    start[i[ok], j[ok]] = True
            if k == 0:
                if (sea & region).any():                   # the largest water of the shoreline
                    ls, _ = ndimage.label(sea & region)
                    size = np.bincount(ls.ravel())
                    size[0] = 0
                    start |= ls == int(size.argmax())
                elif can.any():
                    start[np.unravel_index(int(np.where(can, D.z, np.inf).argmin()), G.shape)] = True
            if k > 0:                                          # along its edge, where the coarser nests are wet
                rim = np.flatnonzero((region & ~ndimage.binary_erosion(region, iterations=2) & can).ravel())
                P = np.c_[G.xs[rim % G.nx], G.ys[rim // G.nx]]
                wet, open_ = np.zeros(len(P), bool), np.ones(len(P), bool)
                for E in self.data[k - 1::-1] if k else []:
                    q = np.flatnonzero(open_)
                    q = q[inpoly(P[q], E.outline_edges)]
                    if not len(q):
                        continue
                    if E.wet is not None:
                        ok, i, j = self._cells(E.grid, P[q])
                        wet[q[ok]] = E.wet[i[ok], j[ok]]
                    else:
                        wet[q] = self._water_at(E, P[q], weirs=False)
                    open_[q] = False
                start.ravel()[rim[wet]] = True
            hit = np.zeros(count + 1, bool)
            hit[lab[start & can]] = True
            hit[0] = False
            D.wet = hit[lab]
            left = low & region & ~sea & ~D.wet
            D.zw = np.where(low & ~D.wet & ~sea, np.float32(n.floodplain + 0.1), D.z)
            lakes = sea & region & ~D.wet
            D.shut = (ndimage.binary_dilation(lakes, np.ones((3, 3), bool)) & ~D.wet) if lakes.any() else None
            km2 = lambda m: float(m.sum()) * G.dx ** 2 / 1e6
            D.notes.append(f"over land up to {n.floodplain:g} m: {km2(D.wet & ~sea):,.2f} km2 that water reaches from "
                           + "the open water" + (f" and {len(seeds)} seed{'s' if len(seeds) != 1 else ''}" if seeds else "") + (f"; {km2(left):,.2f} km2 as low but not connected to it left out" if left.any() else "")
                           + (f"; {km2(lakes):,.2f} km2 of water inside the land left out" if lakes.any() else ""))

    @staticmethod
    def _cells(G, P):
        """The cells points lie in: (on the grid, rows, columns)."""
        fx, fy = G.fractional(P)
        j, i = np.round(fx).astype(np.int64), np.round(fy).astype(np.int64)
        ok = (i >= 0) & (j >= 0) & (i < G.ny) & (j < G.nx)
        return ok, i, j

    def _over_land(self, D, water, G=None, P=None):
        """What is water by the shoreline, without what the flood does not reach, and with the ground it does and the drawn floodplain."""
        n = D.nest
        if D.shut is not None:
            if P is None and G is D.grid:
                water &= ~D.shut
            else:
                Q = G.points() if P is None else P
                ok, i, j = self._cells(D.grid, Q)
                off = np.zeros(len(Q), bool)
                off[ok] = D.shut[i[ok], j[ok]]
                water &= ~off.reshape(water.shape)
        if n.floodplain is not None and D.z is not None:
            z = (D.z if D.zw is None else D.zw) if P is None and G is D.grid else self._z_at(D, G.points() if P is None else P).reshape(water.shape)
            water |= np.isfinite(z) & (z < n.floodplain)
        if D.flood_edges is not None:
            water |= rasterize_rings(G, D.flood, D.flood_edges) if P is None else inpoly(P, D.flood_edges)
        return water

    # -- water tests
    def _water_on_grid(self, D: _NestData, G: Grid):
        n = D.nest
        if n.source == "dem":
            z = D.z if G is D.grid else self._z_at(D, G.points()).reshape(G.shape)
            return self._cut_weirs(D, np.isfinite(z) & (z < n.level), G=G)
        water = self._over_land(D, ~rasterize_rings(G, D.land, D.land_edges), G=G)
        return self._cut_weirs(D, water, G=G)

    @staticmethod
    def _cut_weirs(D, water, G=None, P=None):
        """Water with the weirs taken out, on a grid or at points (whatever the water comes from)."""
        if D.weir_edges is None:
            return water
        return water & ~(rasterize_rings(G, D.weir_rings, D.weir_edges) if P is None else inpoly(P, D.weir_edges))

    def _z_at(self, D, P):
        z = D.z if D.zw is None else D.zw
        return D.grid.interp(np.where(np.isfinite(z), z, np.nan), P, outside=np.nan)

    def _water_at(self, D: _NestData, P, weirs=True):
        n = D.nest
        if n.source == "dem":
            z = self._z_at(D, P)
            water = np.isfinite(z) & (z < n.level)
            return self._cut_weirs(D, water, P=P) if weirs else water
        water = self._over_land(D, ~inpoly(P, D.land_edges), P=P)
        return self._cut_weirs(D, water, P=P) if weirs else water

    # -- weirs
    def all_weirs(self):
        """Every nest's weirs, nest by nest (weir_nest gives the nest of each)."""
        return [w for D in self.data for w in D.weirs]

    @property
    def weir_nest(self):
        return [k for k, D in enumerate(self.data) for _ in D.weirs]

    def dry_without_weirs(self, P):
        """Points that would be outside the water even with no weirs."""
        k_of = self.nest_of(P)
        dry = k_of < 0
        for k, D in enumerate(self.data):
            sel = np.flatnonzero(k_of == k)
            if len(sel):
                w = self._water_at(D, P[sel], weirs=False)
                dry[sel] = w if self.invert else ~w
        return dry

    def _weir_index(self):
        """Points along every crest line (for the distance to the weirs), with the half width there."""
        W = [w for w in self.all_weirs() if w.ok]
        if not W:
            return None
        P, H = [], []
        for w in W:
            step = max(0.1 * w.spacing, 1e-6)
            for a, b in zip(w.crest[:-1], w.crest[1:]):
                n = max(1, int(np.ceil(np.hypot(*(b - a)) / step)))
                P.append(a + np.arange(n + 1)[:, None] / n * (b - a)); H.append(np.full(n + 1, w.width))
        return cKDTree(np.vstack(P)), np.concatenate(H)

    def mask_on(self, G: Grid):
        """Combined inside mask of the domain on any grid (finest nest decides)."""
        M = np.zeros(G.shape, bool)
        covered = np.zeros(G.shape, bool)
        for D in self.data:
            R = D.region if (G is D.grid and D.region is not None) else rasterize_rings(G, D.outline, D.outline_edges)
            if not R.any():
                continue
            W = self._water_on_grid(D, G)
            M[R] = W[R]
            covered |= R
        return covered & ~M if self.invert else M

    def nest_of(self, P):
        """Index of the finest nest whose outline contains each point (-1: none)."""
        k_of = np.full(len(P), -1)
        for k, D in enumerate(self.data):
            ins = D.grid.contains(P)
            if ins.any():
                sub = np.flatnonzero(ins)
                ins2 = inpoly(P[sub], D.outline_edges)
                k_of[sub[ins2]] = k
        return k_of

    def inside(self, P):
        """Exact inside test (point-in-polygon on the outlines and land polygons, contours of elevation)."""
        k_of = self.nest_of(P)
        res = np.zeros(len(P), bool)
        for k, D in enumerate(self.data):
            sel = np.flatnonzero(k_of == k)
            if len(sel):
                res[sel] = self._water_at(D, P[sel])
        return ((k_of >= 0) & ~res) if self.invert else res

    # -- boundary
    def _build_boundary(self):
        """Segments of every outline, land polygon and contour that lie on the combined boundary."""
        A, B, F = [], [], []
        thin = []                                          # how far to look to either side of each group's segments
        for D in self.data:
            for r in D.outline:
                A.append(r)
                B.append(np.roll(r, -1, axis=0))
                F.append(np.ones(len(r), bool))
            for r in D.land:
                A.append(r)
                B.append(np.roll(r, -1, axis=0))
                F.append(np.zeros(len(r), bool))
            thin += [np.inf] * (len(A) - len(thin))
            for r in D.weir_rings:
                A.append(r)
                B.append(np.roll(r, -1, axis=0))
                F.append(np.zeros(len(r), bool))
            wd = [w.width for w in D.weirs if w.ok]
            thin += [x / 10.0 for x in wd]
            for l in D.open_lines:
                A.append(l[:-1])
                B.append(l[1:])
                F.append(np.zeros(len(l) - 1, bool))
            levels = []
            if D.nest.source == "dem":
                levels.append(D.nest.level)
            if D.nest.floodplain is not None and D.z is not None:
                levels.append(D.nest.floodplain)
            for r in D.flood:
                A.append(r)
                B.append(np.roll(r, -1, axis=0))
                F.append(np.zeros(len(r), bool))
            for lv in levels:
                s = contour_segments(D.z if D.zw is None else D.zw, lv, D.grid.x0, D.grid.y0, D.grid.dx)
                if len(s):
                    A.append(s[:, 0])
                    B.append(s[:, 1])
                    F.append(np.zeros(len(s), bool))
        thin += [np.inf] * (len(A) - len(thin))
        thin = np.repeat(np.asarray(thin, float), [len(a) for a in A])
        A, B, F = np.vstack(A), np.vstack(B), np.concatenate(F)
        L = np.hypot(*(B - A).T)
        keep = L > 1e-9
        A, B, L, F, thin = A[keep], B[keep], L[keep], F[keep], thin[keep]
        # keep a segment when the two sides of its midpoint differ (inside / outside)
        M = 0.5 * (A + B)
        nrm = np.c_[-(B - A)[:, 1], (B - A)[:, 0]] / L[:, None]
        eps = np.minimum(np.minimum(0.25 * L, 0.05 * self.h0), thin)[:, None]       # stay inside a thin weir
        s1, s2 = self.inside(M + eps * nrm), self.inside(M - eps * nrm)
        on = s1 != s2
        self.A, self.B = A[on], B[on]
        self.outline_flag = F[on]
        # inward unit normal of each boundary segment (the side that is inside the domain)
        self.inward = np.where(s1[on][:, None], nrm[on], -nrm[on])
        self.tree = cKDTree(0.5 * (self.A + self.B)) if len(self.A) else None
        self.seg_len = float(np.max(L[on])) if on.any() else self.h0

    def on_outline(self, ll):
        """For points (lon/lat) on the boundary: whether the nearest boundary segment is part of an outline
        (open water) rather than a shoreline."""
        P = self.from_lonlat(np.asarray(ll, float))
        q, d, seg, t = segment_project(P, self.A, self.B, self.tree, full=True)
        return self.outline_flag[seg]

    def boundary_lines_lonlat(self):
        """The boundary as polylines in longitude/latitude (for display)."""
        segs = np.stack([self.A, self.B], axis=1)
        lines = [self.proj.inverse(l[:, 0], l[:, 1]) for l in link_segments(segs, tol=1e-6 * self.h0)]
        from .globe import _winds, cut_at_180
        if isinstance(self.proj, TransverseMercator) or not any(_winds(self.proj.inverse(r[:, 0], r[:, 1])) for r in self.data[0].outline):
            return lines                                       # (longitudes run on evenly over it, past 180 too)
        return [q for l in lines for q in cut_at_180(l)]

    def lonlat_box(self):
        """Corners of what a picture of the domain shows: its outlines, or all longitudes when it holds a pole."""
        from .globe import _winds
        R = [self.proj.inverse(r[:, 0], r[:, 1]) for D in self.data[:1] for r in D.outline]
        P = np.vstack(R)
        lo, hi = P.min(axis=0), P.max(axis=0)
        if any(_winds(r) for r in R):
            north = P[:, 1].mean() > 0
            return np.array([-180.0, lo[1] if north else -89.0]), np.array([180.0, 89.0 if north else hi[1]])
        m = 0.02 * (hi - lo)
        return np.maximum(lo - m, [-1e3, -89]), np.minimum(hi + m, [1e3, 89])

    @property
    def weir_stretch(self):
        return [1.0 if isinstance(self.proj, TransverseMercator) else float(self.proj.scale(w.crest.mean(axis=0))) for w in self.all_weirs()]

    # -- queries
    def grid_of(self, P):
        """Finest nest grid whose region contains each point (by its rasterised outline); -1 if none."""
        g = np.full(len(P), -1)
        for k, D in enumerate(self.data):
            fx, fy = D.grid.fractional(P)
            j, i = np.rint(fx).astype(np.int64), np.rint(fy).astype(np.int64)
            ok = (i >= 0) & (j >= 0) & (i < D.grid.ny) & (j < D.grid.nx)
            r = np.zeros(len(P), bool)
            r[ok] = D.region[i[ok], j[ok]]
            if k == 0:
                r = ok                       # anywhere on the outermost grid (its distances hold there)
            g[r] = k
        return g

    def sdf(self, P, exact_band=2.0):
        """Signed distance (metres, projected) to the domain boundary, negative inside."""
        if self._weir_tree is None:
            self._weir_tree = self._weir_index() or False
        if len(P) > par.GRAIN:                            # in pieces, several at a time
            return par.rows(lambda s: self.sdf(P[s], exact_band), len(P))
        d = np.empty(len(P))
        g = self.grid_of(P)
        band = np.zeros(len(P))
        for k, D in enumerate(self.data):
            sel = np.flatnonzero(g == k)
            if len(sel):
                d[sel] = D.grid.interp(D.sdf, P[sel])
                band[sel] = exact_band * D.grid.dx + self.seg_len
        out = g < 0
        if out.any():
            d[out] = np.inf
            band[out] = np.inf
        near = np.abs(d) < band
        if self._weir_tree:
            # a weir can be narrower than a grid cell: the grid then does not know it is there, so points near a
            # crest line always get the exact distance, and no point is deeper inside than its distance to a weir
            tree, wide = self._weir_tree
            dw, i = tree.query(P)
            near |= dw < band + wide[i]
            ins = d < 0
            d[ins] = np.maximum(d[ins], -np.maximum(dw[ins] - wide[i[ins]], 1e-9))
        if near.any() and self.tree is not None:
            idx = np.flatnonzero(near)
            ins, dist = self._band_sign(P[idx])
            d[idx] = np.where(ins, -dist, dist)
        return d

    def _band_sign(self, P, k=4):
        """Exact distance to the boundary segments and the side, from the pseudo-normal (the sum of the
        inward normals of every nearest segment, so corners shared by two segments are decided correctly)."""
        k = min(k, len(self.A))
        _, idx = self.tree.query(P, k=k)
        idx = idx.reshape(len(P), k)
        a, b = self.A[idx], self.B[idx]
        ab = b - a
        t = np.clip(((P[:, None, :] - a) * ab).sum(-1) / np.maximum((ab * ab).sum(-1), 1e-300), 0, 1)
        q = a + t[..., None] * ab
        dd = np.hypot(*(P[:, None, :] - q).transpose(2, 0, 1))
        dmin = dd.min(axis=1)
        tie = dd <= dmin[:, None] * (1 + 1e-9) + 1e-12
        m = np.argmin(dd, axis=1)
        r = np.arange(len(P))
        qn = q[r, m]
        normal = (self.inward[idx] * tie[..., None]).sum(1)
        side = ((P - qn) * normal).sum(1)
        ins = side > 0
        amb = (np.abs(side) <= 1e-12 * (dmin + 1)) & (dmin > 1e-9 * self.h0)
        if amb.any():
            ins[amb] = self.inside(P[amb])
        return ins, dmin

    def project(self, P):
        """Nearest boundary points."""
        q, _ = segment_project(P, self.A, self.B, self.tree)
        return q

    def to_lonlat(self, P):
        return self.proj.inverse(P[:, 0], P[:, 1])

    def from_lonlat(self, ll):
        return self.proj.forward(ll[:, 0], ll[:, 1])

    def area(self):
        """Area of the meshing region (m^2), from the grids (each nest counts its own region only)."""
        total = 0.0
        for k, D in enumerate(self.data):
            own = D.region & D.mask
            for j in range(k + 1, len(self.data)):        # a finer nest takes over inside its outline
                E = self.data[j]
                x0, y0, x1, y1 = E.grid.box
                ix = np.flatnonzero((D.grid.xs >= x0) & (D.grid.xs <= x1))
                iy = np.flatnonzero((D.grid.ys >= y0) & (D.grid.ys <= y1))
                if not len(ix) or not len(iy):
                    continue
                sub = own[np.ix_(iy, ix)]
                if not sub.any():
                    continue
                yy, xx = np.nonzero(sub)
                P = np.c_[D.grid.xs[ix[xx]], D.grid.ys[iy[yy]]]
                inn = inpoly(P, E.outline_edges)
                own[iy[yy[inn]], ix[xx[inn]]] = False
            total += (float(own.sum()) if isinstance(self.proj, TransverseMercator) else float((own / D.grid.scale_factor() ** 2).sum())) * D.grid.dx ** 2
        return total

    def island_classes(self):
        """Land polygons of each nest labelled 'island' (inside the outline) or 'mainland' (reaching it)."""
        out = []
        for D in self.data:
            for r in D.land:
                inside_all = inpoly(r, D.outline_edges).all()
                out.append(("island" if inside_all else "mainland", r))
        return out
