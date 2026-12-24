"""How much of the flow each channel keeps in the mesh: cross-sections of the elevation model against the mesh, placed by themselves.

A cross-section goes wherever the water of the elevation model has two banks opposite each other, from bank to bank, the narrowest places first
(or square across lines that follow the channels, if given).  In each the mesh and the elevation model are read at the same points, and two
things are compared below the water level:

* flow area, and
* conveyance, the sum of depth to the power 5/3 over the width: what the flow is proportional to for a given slope and roughness (Manning).  It drops
  faster than the area when a channel is made shallower and wider, as elements too coarse for it do.

    from oceanmeshstudio import read_mesh, load_layer
    from oceanmeshstudio.conveyance import check
    C = check(read_mesh("fort.14"), [load_layer("dem.tif")])
    C.worst(20)                               # rows of the channels that lose more than 20%, worst first
    C.write("channels.csv")

Author: Keith Roberts.
"""
from __future__ import annotations

import csv
import io
from dataclasses import dataclass, field, fields
from pathlib import Path

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from .cancel import check as _stop_check
from .crs import lonlat_to_merc, merc_to_lonlat
from .mesh import Mesh
from .transect import elevations, weights

CELLS = 4_000_000                                    # grid on which banks are looked for: no more cells than this
POINTS = 161                                         # places read along each section
MOST = 3000                                          # sections
WIDEST = 2000.0                                      # metres: water with banks farther apart is no channel
LIMIT = 20.0                                         # percent of the conveyance: a loss (or gain) above this is flagged
ROUND = 2 * np.pi * 6371000.0                        # metres round the equator: the width of the map plane (0 to 1)


@dataclass
class Conveyance:
    """One entry for each section, in no special order (see worst)."""
    a: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))        # its ends in longitude and latitude, a little past the banks
    b: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))
    width: np.ndarray = field(default_factory=lambda: np.zeros(0))         # metres of water in the elevation model
    area_model: np.ndarray = field(default_factory=lambda: np.zeros(0))    # square metres below the level
    area_mesh: np.ndarray = field(default_factory=lambda: np.zeros(0))
    conv_model: np.ndarray = field(default_factory=lambda: np.zeros(0))    # sum of depth^(5/3) over the width
    conv_mesh: np.ndarray = field(default_factory=lambda: np.zeros(0))
    deep_model: np.ndarray = field(default_factory=lambda: np.zeros(0))    # deepest point, metres below the level
    deep_mesh: np.ndarray = field(default_factory=lambda: np.zeros(0))
    across: np.ndarray = field(default_factory=lambda: np.zeros(0))        # elements across the water
    outside: np.ndarray = field(default_factory=lambda: np.zeros(0))       # percent of the model's area where there is no mesh
    level: float = 0.0
    cell: float = 0.0                                                      # metres: the grid the banks were found on
    source: str = ""                                                       # what the mesh's depths are from
    more: bool = False                                                     # there were more places than MOST

    def __len__(self):
        return len(self.width)

    @property
    def area_change(self):
        return 100 * (self.area_mesh / np.maximum(self.area_model, 1e-12) - 1)

    @property
    def change(self):
        """The mesh's conveyance against the elevation model's, percent."""
        return 100 * (self.conv_mesh / np.maximum(self.conv_model, 1e-12) - 1)

    def worst(self, limit=LIMIT):
        """Rows that lose more than `limit` percent of the conveyance, worst first."""
        c = self.change
        k = np.flatnonzero(c < -limit)
        return k[np.argsort(c[k], kind="stable")]

    def gains(self, limit=LIMIT):
        c = self.change
        k = np.flatnonzero(c > limit)
        return k[np.argsort(-c[k], kind="stable")]

    def rows(self):
        k = np.argsort(self.change, kind="stable")
        head = ["lon_a", "lat_a", "lon_b", "lat_b", "width_m", "area_model_m2", "area_mesh_m2", "area_change_percent", "conveyance_change_percent",
                "deepest_model_m", "deepest_mesh_m", "elements_across", "outside_mesh_percent"]
        cols = [self.a[k, 0], self.a[k, 1], self.b[k, 0], self.b[k, 1], self.width[k], self.area_model[k], self.area_mesh[k], self.area_change[k], self.change[k],
                self.deep_model[k], self.deep_mesh[k], self.across[k], self.outside[k]]
        fmt = ["%.7f"] * 4 + ["%.1f"] * 5 + ["%.2f"] * 2 + ["%.1f"] * 2
        return [head] + [[f % v for f, v in zip(fmt, r)] for r in zip(*cols)]

    def write(self, path, overwrite=False):
        """A table (.csv), or the sections as lines with the numbers (.geojson, .shp)."""
        path = Path(path)
        if path.suffix.lower() in (".geojson", ".json", ".shp"):
            from .geodata import write_features
            R = self.rows()
            feats = [([np.array([[float(r[0]), float(r[1])], [float(r[2]), float(r[3])]])], {h[:10] if path.suffix.lower() == ".shp" else h: float(v) for h, v in zip(R[0][4:], r[4:])})
                     for r in R[1:]]
            write_features(path, feats, polygons=False, overwrite=overwrite)
            return path
        if path.exists() and not overwrite:
            raise FileExistsError(f"{path} exists; pass overwrite=True")
        out = io.StringIO()
        csv.writer(out, lineterminator="\n").writerows(self.rows())
        path.write_text(out.getvalue(), encoding="utf-8")
        return path


class Locator:
    """Which triangle (corners (m, 3, 2) in a plane) holds each point, and its weights there."""

    def __init__(self, T):
        self.T = np.asarray(T, float)
        self.tree = cKDTree(self.T.mean(axis=1)) if len(self.T) else None

    def __call__(self, p, k=12):
        p = np.asarray(p, float).reshape(-1, 2)
        e, W = np.full(len(p), -1), np.zeros((len(p), 3))
        if self.tree is None:
            return e, W
        lo, hi = self.T.min(axis=(0, 1)), self.T.max(axis=(0, 1))
        todo = np.flatnonzero(((p >= lo) & (p <= hi)).all(axis=1))
        for k in (k, 8 * k):                         # beside much smaller elements the nearest centres are not enough
            left = []
            for s in range(0, len(todo), 50_000):
                _stop_check()
                i = todo[s:s + 50_000]
                near = np.asarray(self.tree.query(p[i], min(k, len(self.T)), workers=-1)[1]).reshape(len(i), -1)
                w = weights(self.T[near].reshape(-1, 3, 2), np.repeat(p[i], near.shape[1], axis=0)).reshape(len(i), -1, 3)
                ok = np.nan_to_num(w.min(axis=2), nan=-1.0) >= -1e-9
                j, r = ok.argmax(axis=1), np.arange(len(i))
                hit = ok[r, j]
                e[i[hit]], W[i[hit]] = near[r, j][hit], w[r, j][hit]
                left.append(i[~hit])
            todo = np.concatenate(left) if left else todo
            if not len(todo) or k >= len(self.T):
                break
        return e, W


def _place(xy):
    return merc_to_lonlat(xy[:, 0], xy[:, 1])


def _metres(xy):
    """Metres for one unit of the map plane at places."""
    return ROUND * np.cos(np.radians(_place(np.asarray(xy, float).reshape(-1, 2))[:, 1]))


def banks(z, level, cell, widest):
    """Pairs of opposite banks of the water in a grid of elevations: (row, column) of each bank, and the distance between them, in cells.

    Every wet cell has a nearest dry cell.  Down the middle of a channel that jumps from one bank to the other: where two neighbouring cells have
    their nearest dry cells on opposite sides, those two are a pair."""
    dry = z >= level                                 # cells without a value are neither: no bank is seen there
    lab, n = ndimage.label(dry, structure=np.ones((3, 3)))
    if n:
        size = np.bincount(lab.ravel())
        dry &= size[lab] >= 4                        # a speck is no bank
    none = np.zeros((0, 2), int), np.zeros((0, 2), int), np.zeros(0)
    if not dry.any() or dry.all():
        return none
    I = ndimage.distance_transform_edt(~dry, return_distances=False, return_indices=True).astype(np.int32)
    H, Wd = z.shape
    A, B, D = [], [], []
    for dr, dc in ((0, 1), (1, 0)):
        p = (slice(0, H - dr), slice(0, Wd - dc))
        q = (slice(dr, H), slice(dc, Wd))
        r, c = np.nonzero(~dry[p] & ~dry[q] & ((np.abs(I[0][p] - I[0][q]) + np.abs(I[1][p] - I[1][q])) > 1))
        a, b = np.c_[I[0][r, c], I[1][r, c]], np.c_[I[0][r + dr, c + dc], I[1][r + dr, c + dc]]
        u, v = a - np.c_[r, c], b - np.c_[r + dr, c + dc]
        opposite = (u * v).sum(axis=1) < -0.6 * np.hypot(*u.T) * np.hypot(*v.T)
        d = np.hypot(*(a - b).T) - 1
        k = opposite & (d >= 2) & (d * cell <= widest)
        A.append(a[k]); B.append(b[k]); D.append(d[k])
    return np.vstack(A), np.vstack(B), np.concatenate(D)


def spread(xy, reach, order):
    """Rows of xy to keep, taken in order, so that none lies within its predecessor's reach."""
    tree, gone, keep = cKDTree(xy), np.zeros(len(xy), bool), []
    for i in order:
        if gone[i]:
            continue
        keep.append(i)
        gone[tree.query_ball_point(xy[i], reach[i])] = True
        if len(keep) > MOST:
            break
    return np.array(keep, int)


def _found(dems, box, level, widest, cell, inside):
    """Sections found from the banks in a box of the map plane: their ends there, and the size of the grid's cells in metres."""
    x0, y0, x1, y1 = box
    m = float(_metres([[(x0 + x1) / 2, (y0 + y1) / 2]])[0])
    c = max(cell, np.sqrt((x1 - x0) * (y1 - y0) / CELLS) * m)
    nx, ny = max(int((x1 - x0) * m / c), 2), max(int((y1 - y0) * m / c), 2)
    X, Y = x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx, y0 + (np.arange(ny) + 0.5) * (y1 - y0) / ny
    z = np.empty((ny, nx), np.float32)
    rows = max(1, 1_000_000 // nx)
    for r in range(0, ny, rows):
        _stop_check()
        yy = Y[r:r + rows]
        z[r:r + rows] = elevations(dems, _place(np.c_[np.tile(X, len(yy)), np.repeat(yy, nx)])).reshape(-1, nx)
    a, b, d = banks(z, level, c, widest)
    if not len(d):
        return np.zeros((0, 2)), np.zeros((0, 2)), c, False
    A, B = np.c_[X[a[:, 1]], Y[a[:, 0]]], np.c_[X[b[:, 1]], Y[b[:, 0]]]
    mid = (A + B) / 2
    # one in every few cells is enough to choose from
    key = np.floor(mid / (3 * c / m)).astype(np.int64)
    o = np.lexsort((d, key[:, 1], key[:, 0]))
    o = o[np.r_[True, (np.diff(key[o], axis=0) != 0).any(axis=1)]]
    o = o[inside(mid[o])]
    if not len(o):
        return np.zeros((0, 2)), np.zeros((0, 2)), c, False
    keep = spread(mid[o], np.clip(d[o] * c, 8 * c, 1000.0) / m, np.argsort(d[o], kind="stable"))
    more = len(keep) > MOST
    o = o[keep[:MOST]]
    # a little past the banks, so that a mesh whose bank lies farther back is seen too
    e = B[o] - A[o]
    out = np.maximum(0.1, 2 * c / np.maximum(d[o] * c, c))[:, None] * e
    return A[o] - out, B[o] + out, c, more


def _across(lines, dems, box, level, widest, cell, inside):
    """Sections square across lines (map plane) that follow channels, out to the banks or half the widest."""
    A, B = [], []
    for q in lines:
        q = np.asarray(q, float)
        k = float(_metres(q.mean(axis=0)[None])[0])
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))] * k
        if s[-1] <= 0:
            continue
        gap = max(min(widest / 10, s[-1] / 3), 4 * cell)
        at = np.arange(0.5 * gap, s[-1], gap)
        p = np.c_[np.interp(at, s, q[:, 0]), np.interp(at, s, q[:, 1])]
        f, g = np.clip(at - gap / 2, 0, s[-1]), np.clip(at + gap / 2, 0, s[-1])
        t = np.c_[np.interp(g, s, q[:, 0]) - np.interp(f, s, q[:, 0]), np.interp(g, s, q[:, 1]) - np.interp(f, s, q[:, 1])]
        t /= np.maximum(np.hypot(*t.T), 1e-300)[:, None]
        n = np.c_[-t[:, 1], t[:, 0]]
        ok = (p >= box[:2]).all(axis=1) & (p <= box[2:]).all(axis=1)
        p, n = p[ok], n[ok]
        if not len(p):
            continue
        r = np.arange(0, widest / 2 + cell, cell)
        ends = []
        for sign in (1, -1):
            P = p[:, None] + sign * r[None, :, None] / k * n[:, None]
            z = elevations(dems, _place(P.reshape(-1, 2))).reshape(len(p), -1)
            land = z >= level
            land[:, 0] = False
            j = np.where(land.any(axis=1), land.argmax(axis=1), len(r) - 1)
            ends.append(p + sign * (r[j] * 1.1 + cell)[:, None] / k * n)
        A.append(ends[1]); B.append(ends[0])
    if not A:
        return np.zeros((0, 2)), np.zeros((0, 2)), cell, False
    A, B = np.vstack(A), np.vstack(B)
    k = inside((A + B) / 2)
    A, B = A[k], B[k]
    return A[:MOST], B[:MOST], cell, len(A) > MOST


def compare(A, B, dems, node_z, corners, tri, sizes, level=0.0):
    """Read mesh and elevation model along sections A-B (map plane) and compare them.  corners: (m, 3, 2) of the elements tri near them; node_z(nodes): the
    mesh's elevation; sizes: metres, of the same elements."""
    n = len(A)
    t = np.linspace(0, 1, POINTS)
    P = (A[:, None] + t[None, :, None] * (B - A)[:, None]).reshape(-1, 2)
    zd = elevations(dems, _place(P)).reshape(n, POINTS)
    e, w = Locator(corners)(P)
    zm = np.full(len(P), np.nan)
    ok = e >= 0
    used, inv = np.unique(tri[e[ok]], return_inverse=True)
    zm[ok] = (np.asarray(node_z(used), float)[inv.reshape(-1, 3)] * w[ok]).sum(axis=1)
    zm, e = zm.reshape(n, POINTS), e.reshape(n, POINTS)
    step = np.hypot(*(B - A).T) * _metres((A + B) / 2) / (POINTS - 1)
    hd, hm = np.maximum(level - zd, 0), np.nan_to_num(np.maximum(level - zm, 0))
    known = np.isfinite(zd)
    good = known.all(axis=1) & (hd > 0).any(axis=1)
    hd = np.nan_to_num(hd)
    add = lambda v: (v.sum(axis=1) - 0.5 * (v[:, 0] + v[:, -1])) * step
    h = np.where(e >= 0, sizes[np.maximum(e, 0)] if len(sizes) else 1.0, np.inf)
    C = Conveyance(_place(A), _place(B), add((hd > 0).astype(float)), add(hd), add(hm), add(hd ** (5 / 3)), add(hm ** (5 / 3)), hd.max(axis=1), hm.max(axis=1),
                   add((hd > 0) / h), 100 * add(hd * (e < 0)) / np.maximum(add(hd), 1e-12), float(level))
    for f in fields(C):
        v = getattr(C, f.name)
        if isinstance(v, np.ndarray):
            setattr(C, f.name, v[good])
    return C


def check(mesh: Mesh, dems, box=None, lines=None, level=0.0, widest=WIDEST, lonlat=None, wanted=None):
    """Cross-sections of the channels of a mesh against elevation models (load_layer; later ones win).

    box: west, south, east, north to stay in (the whole mesh); lines: arrays of longitude and latitude that follow the channels, instead of finding them;
    level: water level, metres; widest: banks farther apart than this (metres) make no channel; lonlat: the nodes' positions, for a mesh that is not in
    longitude and latitude; wanted(points): which places (longitude, latitude) to look at.  Returns a Conveyance."""
    from .geodata import cell_size_m
    from .quality import element_size
    dems = list(dems)
    if not dems:
        raise ValueError("the channels are compared with an elevation model: give one or more")
    if lonlat is None:
        if not mesh.geographic:
            raise ValueError("comparing with an elevation model needs the mesh in longitude and latitude: project it first")
        lonlat = mesh.xy
    if not mesh.n_elems:
        raise ValueError("the mesh has no elements")
    M = lonlat_to_merc(lonlat[:, 0], np.clip(lonlat[:, 1], -84, 84))
    lo, hi = M.min(axis=0), M.max(axis=0)
    if box is not None:
        c = lonlat_to_merc(np.array([box[0], box[2]]), np.clip([box[1], box[3]], -84, 84))
        lo, hi = np.maximum(lo, c.min(axis=0)), np.minimum(hi, c.max(axis=0))
    if (hi <= lo).any():
        raise ValueError("the area lies outside the mesh")
    if not any(L.crs is None or _overlap(L.lonlat_bbox(), _place(np.array([lo, hi]))) for L in dems):
        raise ValueError("the elevation models do not reach this area")
    m = float(_metres([(lo + hi) / 2])[0])
    pad = 0.6 * min(widest, 5000) / m
    T = M[mesh.tri]
    near = np.flatnonzero(((T.min(axis=1) <= hi + pad) & (T.max(axis=1) >= lo - pad)).all(axis=1) & (np.ptp(T[:, :, 0], axis=1) < 0.5))
    T = T[near]
    where = Locator(T)

    def inside(p):
        k = where(p)[0] >= 0
        return k & np.asarray(wanted(_place(p)), bool) if wanted is not None and len(p) else k
    cell = min(cell_size_m(L) for L in dems if L.crs is None or _overlap(L.lonlat_bbox(), _place(np.array([lo, hi]))))
    bx = (lo[0], lo[1], hi[0], hi[1])
    if lines is not None:
        A, B, c, more = _across([lonlat_to_merc(np.asarray(q)[:, 0], np.asarray(q)[:, 1]) for q in lines if len(q) > 1], dems, bx, level, widest, cell, inside)
    else:
        A, B, c, more = _found(dems, bx, level, widest, cell, inside)
    deep = mesh.depth if mesh.depth is not None and np.any(mesh.depth) else None
    out = compare(A, B, dems, (lambda v: -np.asarray(deep, float)[v]) if deep is not None else (lambda v: elevations(dems, lonlat[v])), T, mesh.tri[near],
                  element_size(mesh)[near], level) if len(A) else Conveyance(level=float(level))
    out.cell, out.more, out.source = float(c), more, "the mesh's depths" if deep is not None else "the elevation models at its nodes"
    return out


def _overlap(b, corners):
    lo, hi = corners.min(axis=0), corners.max(axis=0)
    return b[0] <= hi[0] and b[2] >= lo[0] and b[1] <= hi[1] and b[3] >= lo[1]


def summary(C, limit=LIMIT):
    """The outcome in a sentence."""
    if not len(C):
        return f"No channels with two banks were found (the grid's cells are {C.cell:,.0f} m, and narrower than about {3 * C.cell:,.0f} m is not seen)."
    w, g = C.worst(limit), C.gains(limit)
    s = f"{len(C):,} cross-sections. " + (f"{len(w):,} {'loses' if len(w) == 1 else 'lose'} more than {limit:g}% of the conveyance, the worst {-C.change[w[0]]:.0f}% of it." if len(w) else f"None loses more than {limit:g}% of the conveyance.")
    return s + (f" {len(g):,} gain{'s' if len(g) == 1 else ''} more than {limit:g}%." if len(g) else "") + (f" Only the {MOST:,} narrowest places were looked at: choose a smaller area for the rest." if C.more else "")
