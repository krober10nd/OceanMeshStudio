"""How much of the flow each channel keeps in the mesh: cross-sections of the elevation model against the mesh, placed by themselves.

A cross-section goes wherever the water of the elevation model has two banks opposite each other, from bank to bank, the narrowest places first
(or square across lines that follow the channels, if given).  In each the mesh and the elevation model are read at the same points, and two
things are compared below the water level:

* flow area, and
* conveyance, the sum of depth to the power 5/3 over the width: what the flow is proportional to for a given slope and roughness (Manning).  It drops
  faster than the area when a channel is made shallower and wider, as elements too coarse for it do.

The elevation model is not always right: a road over a culvert, a bridge left in, or a gap in the soundings filled from its banks closes a channel that is open.
Such places are listed too (Doubt), and a Doubt can be turned into a Cut, a correction laid over the elevation models.  carry.py makes the mesh carry
what the elevation model says.

    from oceanmeshstudio import read_mesh, load_layer
    from oceanmeshstudio.conveyance import check
    C = check(read_mesh("fort.14"), [load_layer("dem.tif")])
    C.worst(20)                               # rows of the channels that lose more than 20%, worst first
    C.doubts                                  # where the elevation model itself seems to close a channel
    C.write("channels.csv")

Author: Keith Roberts.
"""
from __future__ import annotations

import csv
import io
from dataclasses import dataclass, field, fields, replace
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
CLOSED = 0.35                                        # a section that carries less than this share of the channel on both its sides is doubted
GAP = 200.0                                          # metres: dry ground across a channel that is longer than this is taken for land
ROUND = 2 * np.pi * 6371000.0                        # metres round the equator: the width of the map plane (0 to 1)


@dataclass
class Doubt:
    """A place where the elevation model itself seems to close a channel."""
    kind: str                                         # "closed": dry ground right across it; "pinched": water, but far less than on both sides
    path: np.ndarray                                  # along the channel, from good water to good water, (k, 2) longitude and latitude
    width: float                                      # of the channel on either side (the narrower one), metres
    depth: float                                      # of a channel of that width, rounded like a parabola, that carries what the lesser side does, metres
    length: float                                     # of the closed part (closed), or between the good sections (pinched), metres
    share: float = 0.0                                # percent of what the lesser side carries that gets through
    level: float = 0.0

    @property
    def at(self):
        """Its middle: of the dry ground, or the pinch itself."""
        if self.kind == "pinched":
            return self.path[1]
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(self.path, axis=0).T))]
        return np.array([np.interp(s[-1] / 2, s, self.path[:, k]) for k in (0, 1)])

    def words(self):
        if self.kind == "closed":
            return f"{self.length:,.0f} m of dry ground across a channel {self.width:,.0f} m wide"
        return f"a channel {self.width:,.0f} m wide that carries only {self.share:.0f}% here of what it does on both sides"

    def cut(self):
        return Cut(self.path, self.width, self.depth, self.level)


@dataclass
class Cut:
    """A correction: a channel along a path, laid over the elevation models where they are higher.  Its bottom is rounded like a parabola."""
    path: np.ndarray                                  # (k, 2) longitude and latitude
    width: float                                      # metres
    depth: float                                      # metres below the level, in the middle
    level: float = 0.0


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
    doubts: list = field(default_factory=list)                             # where the elevation model seems wrong
    doubt: np.ndarray = field(default_factory=lambda: np.zeros(0, int))    # for each section the row of doubts it lies in, or -1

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
        """Rows that lose more than `limit` percent of the conveyance, worst first (also where the elevation model seems wrong)."""
        c = self.change
        k = np.flatnonzero(c < -limit)
        return k[np.argsort(c[k], kind="stable")]

    def gains(self, limit=LIMIT):
        c = self.change
        k = np.flatnonzero(c > limit)
        return k[np.argsort(-c[k], kind="stable")]

    def pick(self, keep):
        """With only some of its sections."""
        n, out = len(self), replace(self)
        for f in fields(self):
            v = getattr(self, f.name)
            if isinstance(v, np.ndarray) and len(v) == n:
                setattr(out, f.name, v[keep])
        return out

    def with_lines(self, lines, mesh, dems, lonlat=None):
        """And with sections of a mesh along given lines, (k, 2, 2) longitude and latitude of their ends; those that lie nearly where a line does make way for it."""
        from .quality import element_size
        lonlat = mesh.xy if lonlat is None else lonlat
        A, B = (lonlat_to_merc(lines[:, k, 0], lines[:, k, 1]) for k in (0, 1))
        new = compare(A, B, dems, lambda v: -np.asarray(mesh.depth, float)[v], lonlat_to_merc(lonlat[:, 0], lonlat[:, 1])[mesh.tri], mesh.tri, element_size(mesh), self.level)
        new.doubt = np.full(len(new), -1)
        old = self
        if len(self) and len(new):
            p, q = (lonlat_to_merc(*((c.a + c.b) / 2).T) for c in (self, new))
            d, i = cKDTree(q).query(p)
            old = self.pick(d * _metres(p) > 0.25 * new.width[i])
        out = replace(old)
        for f in fields(self):
            v = getattr(new, f.name)
            if isinstance(v, np.ndarray):
                setattr(out, f.name, np.concatenate([getattr(old, f.name), v]))
        return out

    @property
    def doubted(self):
        """Which sections lie where the elevation model seems wrong."""
        return self.doubt >= 0 if len(self.doubt) == len(self) else np.zeros(len(self), bool)

    def rows(self):
        k = np.argsort(self.change, kind="stable")
        head = ["lon_a", "lat_a", "lon_b", "lat_b", "width_m", "area_model_m2", "area_mesh_m2", "area_change_percent", "conveyance_change_percent",
                "deepest_model_m", "deepest_mesh_m", "elements_across", "outside_mesh_percent", "elevation_model_doubtful"]
        cols = [self.a[k, 0], self.a[k, 1], self.b[k, 0], self.b[k, 1], self.width[k], self.area_model[k], self.area_mesh[k], self.area_change[k], self.change[k],
                self.deep_model[k], self.deep_mesh[k], self.across[k], self.outside[k], self.doubted[k]]
        fmt = ["%.7f"] * 4 + ["%.1f"] * 5 + ["%.2f"] * 2 + ["%.1f"] * 2 + ["%d"]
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


def spread(xy, reach, order, most=MOST):
    """Rows of xy to keep, taken in order, so that none lies within its predecessor's reach."""
    tree, gone, keep = cKDTree(xy), np.zeros(len(xy), bool), []
    for i in order:
        if gone[i]:
            continue
        keep.append(i)
        gone[tree.query_ball_point(xy[i], reach[i])] = True
        if len(keep) > most:
            break
    return np.array(keep, int)


def _found(dems, box, level, widest, cell, inside, closer=1.0, gap=GAP, most=MOST):
    """Sections found from the banks in a box of the map plane: their ends there, the size of the grid's cells in metres, whether there were more, and the
    places where dry ground closes a channel."""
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
    shut = closed(z, X, Y, level, c, m, widest, gap, inside) if gap > 0 else []
    a, b, d = banks(z, level, c, widest)
    if not len(d):
        return np.zeros((0, 2)), np.zeros((0, 2)), c, False, shut
    A, B = np.c_[X[a[:, 1]], Y[a[:, 0]]], np.c_[X[b[:, 1]], Y[b[:, 0]]]
    mid = (A + B) / 2
    # one in every few cells is enough to choose from
    key = np.floor(mid / (3 * c / m)).astype(np.int64)
    o = np.lexsort((d, key[:, 1], key[:, 0]))
    o = o[np.r_[True, (np.diff(key[o], axis=0) != 0).any(axis=1)]]
    o = o[inside(mid[o])]
    if not len(o):
        return np.zeros((0, 2)), np.zeros((0, 2)), c, False, shut
    keep = spread(mid[o], closer * np.clip(d[o] * c, 8 * c, 1000.0) / m, np.argsort(d[o], kind="stable"), most)
    more = len(keep) > most
    keep = keep[:most]
    if gap > 0 and len(o) > 8:                         # and where the water is far shallower or narrower than along the rest of its channel, however short that place is
        r = ((a[o] + b[o]) // 2).T
        tight = d[o] * np.maximum(level - z[r[0], r[1]], 0) ** (5 / 3)
        tree = cKDTree(mid[o])
        near = np.asarray(tree.query(mid[o], min(48, len(o)), distance_upper_bound=20 * widest / m, workers=-1)[1])
        usual = np.nanmedian(np.where(near < len(o), np.r_[tight, np.nan][near], np.nan), axis=1)
        q = np.flatnonzero(tight < CLOSED * usual)
        q = q[cKDTree(mid[o[keep]]).query(mid[o[q]])[0] > 2.5 * c / m]
        if len(q):
            q = q[spread(mid[o[q]], np.maximum(d[o[q]] * c, 8 * c) / m, np.argsort(tight[q] / usual[q], kind="stable"))]
            keep = np.r_[keep, q[:most // 4]]
    o = o[keep]
    # a little past the banks, so that a mesh whose bank lies farther back is seen too
    e = B[o] - A[o]
    out = np.maximum(0.1, 2 * c / np.maximum(d[o] * c, c))[:, None] * e
    return A[o] - out, B[o] + out, c, more, shut


def _carries(width, depth):
    """Conveyance of a channel whose bottom is a parabola."""
    return PARABOLA * width * depth ** (5 / 3)


def _depth_for(conv, width):
    return (conv / (PARABOLA * np.maximum(width, 1e-9))) ** 0.6


_u = np.linspace(-1, 1, 20001)
PARABOLA = float(((1 - _u ** 2) ** (5 / 3)).mean())   # of that of a box as wide and deep


def _aside(z, r, c, dr, dc, level, most):
    """From a wet cell to both sides of a direction (row, column; one cell long): how many cells of water, its conveyance in cells, and how far its middle lies to the first side."""
    H, W = z.shape
    t = np.arange(1, most + 1)
    wide, off, conv = 1.0, 0.0, max(level - float(z[r, c]), 0.0) ** (5 / 3)
    for sign in (1, -1):
        i, j = np.rint(r - sign * dc * t).astype(int), np.rint(c + sign * dr * t).astype(int)
        ok = (i >= 0) & (i < H) & (j >= 0) & (j < W)
        h = np.where(ok, level - z[np.clip(i, 0, H - 1), np.clip(j, 0, W - 1)], np.nan)
        stop = np.flatnonzero(~(h > 0))
        k = stop[0] if len(stop) else len(h)
        wide += k
        off += sign * k / 2
        conv += float((h[:k] ** (5 / 3)).sum())
    return wide, conv, off


def closed(z, X, Y, level, c, m, widest, gap, inside):
    """Where dry ground closes a channel: two waters that are not joined, a short way apart (gap metres), at least one of them a channel that ends there.  A levee,
    a spit or a road along the shore is none: there the two waters go on side by side."""
    a, b, d = banks(-z, -level, c, gap)                # the same search, for land between two waters
    if not len(d):
        return []
    lab, n = ndimage.label(z < level, structure=np.ones((3, 3)))
    size = np.bincount(lab.ravel(), minlength=n + 1)
    k = lab[a[:, 0], a[:, 1]] != lab[b[:, 0], b[:, 1]]
    a, b, d = a[k], b[k], d[k]
    if not len(d):
        return []
    A, B = np.c_[X[a[:, 1]], Y[a[:, 0]]], np.c_[X[b[:, 1]], Y[b[:, 0]]]
    k = inside((A + B) / 2)
    a, b, d, A, B = a[k], b[k], d[k], A[k], B[k]
    if not len(d):
        return []
    most, H, W, out = int(widest / c) + 1, *z.shape, []
    wet = lambda p: 0 <= int(round(p[0])) < H and 0 <= int(round(p[1])) < W and z[int(round(p[0])), int(round(p[1]))] < level
    todo = spread((A + B) / 2, np.maximum(d * c, 3 * c) / m, np.argsort(d, kind="stable"))
    for i in todo.tolist():
        u = (b[i] - a[i]) / np.hypot(*(b[i] - a[i]))   # across the dry ground, from a to b
        side = []
        for p, s in ((a[i], -1), (b[i], 1)):
            got = []
            for back in (2, 4, 6, 8):                  # a little way into the water, where it has its full width
                r, q = np.rint(p + s * back * u).astype(int)
                if 0 <= r < H and 0 <= q < W and z[r, q] < level:
                    got.append((*_aside(z, r, q, *u, level, most), r, q))
            if not got:
                break
            got.sort(key=lambda g: g[1])
            side.append(got[len(got) // 2] + (size[lab[tuple(p)]],))
        if len(side) < 2:
            continue
        channel = [w * c <= widest and w >= 2 and s >= 4 * w * w for w, _, _, _, _, s in side]      # longer than wide: not a pond
        water = [ok or w * c > widest or s >= 4 * w * w for ok, (w, _, _, _, _, s) in zip(channel, side)]
        if not any(channel) or not all(water):
            continue
        w = min(g[0] for g, ok in zip(side, channel) if ok)
        if d[i] > max(3 * w, 4):                       # a long way for so small a channel
            continue
        v, off, mid = np.array([-u[1], u[0]]), 0.75 * w + 2, (a[i] + b[i]) / 2
        if any(all(wet(mid + s * off * v + e * (d[i] / 2 + 2) * u) for e in (1, -1)) for s in (1, -1)):
            continue                                   # beside the channel too: ground between two waters
        conv = min(g[1] for g, ok in zip(side, channel) if ok) * c
        ends = np.array([np.array(g[3:5], float) + (g[2] * np.array([-u[1], u[0]]) if ok else 0) for g, ok in zip(side, channel)])       # from the middle of the water to the middle
        lean = abs(float((ends[1] - ends[0]) @ u)) / max(np.hypot(*(ends[1] - ends[0])), 1e-9)       # the channel may cross the dry ground at an angle
        w, conv = w * lean, conv * lean
        path = np.c_[np.interp(ends[:, 1], np.arange(W), X), np.interp(ends[:, 0], np.arange(H), Y)]
        if any(np.hypot(*(q["mid"] - path.mean(axis=0))) * m < 1.5 * max(w, q["w"]) * c for q in out):
            continue                                   # the same one again
        out.append({"mid": path.mean(axis=0), "w": w, "doubt": Doubt("closed", _place(path), w * c, float(_depth_for(conv, w * c)), d[i] * c)})
    return [q["doubt"] for q in out]


def pinched(C, M, normal, share=CLOSED):
    """Sections of the elevation model that carry far less than the channel does on both sides, close by: places in the map plane M (metres), unit vectors along the sections."""
    n, out = len(C), []
    if n < 3:
        return out
    tree = cKDTree(M)
    cand = [[] for _ in range(n)]
    for i in range(n):
        reach = 6 * max(C.width[i], 4 * C.cell)
        for _ in range(3):                             # the pinch may be much narrower than the channel: look as far as its own width asks for
            j = np.array([q for q in tree.query_ball_point(M[i], reach) if q != i], int)
            if not len(j):
                break
            more = 4 * float(np.median(C.width[j]))
            if more <= reach:
                break
            reach = min(more, 4000.0)
        if not len(j):
            continue
        q = M[j] - M[i]
        r = np.hypot(*q.T)
        along = (q @ np.array([-normal[i, 1], normal[i, 0]])) / np.maximum(r, 1e-9)
        alike = np.abs(normal[j] @ normal[i]) > 0.5     # the same way across
        sides = []
        for s in (1, -1):
            k = np.flatnonzero((s * along > 0.7) & alike)
            sides.append(j[k[np.argsort(r[k])[:3]]])
        if not all(len(x) for x in sides):
            continue
        K = [float(np.median(C.conv_model[x])) for x in sides]
        D = [float(np.median(C.deep_model[x])) for x in sides]
        if C.conv_model[i] < share * min(K) and C.deep_model[i] < 0.75 * min(D):       # a natural narrows is deeper, not shallower
            cand[i] = (C.conv_model[i] / min(K), sides, min(K))
    for i in sorted((i for i in range(n) if cand[i]), key=lambda i: cand[i][0]):
        part, sides, K = cand[i]
        ends = [x[np.argmax(C.conv_model[x] >= 0.7 * K)] for x in sides]                 # the nearest that is good
        w = float(min(C.width[ends]))
        path = M[[ends[0], i, ends[1]]]
        if any(np.hypot(*(M[i] - q)) < 1.5 * max(w, v) for q, v, _ in out):
            continue
        out.append((M[i], w, Doubt("pinched", path, w, float(_depth_for(K, w)), float(np.hypot(*np.diff(path, axis=0).T).sum()), 100 * part)))
    return [q[2] for q in out]


def cut_layer(cut, cell, dems=()):
    """A Cut as an elevation model of its own, to lay over the others (as the last of the list): cells of `cell` metres, without a value outside it, and never above what dems have."""
    from .crs import CRS
    from .geodata import RasterLayer
    p = np.asarray(cut.path, float)
    kx = np.cos(np.radians(p[:, 1].mean())) * ROUND / 360
    ky = ROUND / 360
    q = (p - p[0]) * [kx, ky]
    c = max(min(cell, cut.width / 12), 0.25)
    lo, hi = q.min(axis=0) - cut.width / 2 - c, q.max(axis=0) + cut.width / 2 + c
    if (hi - lo).prod() / c ** 2 > CELLS:
        c = float(np.sqrt((hi - lo).prod() / CELLS))
    x, y = np.arange(lo[0], hi[0] + c, c), np.arange(hi[1], lo[1] - c, -c)
    G = np.c_[np.tile(x, len(y)), np.repeat(y, len(x))]
    d = np.full(len(G), np.inf)
    for a, b in zip(q[:-1], q[1:]):
        e = b - a
        t = np.clip((G - a) @ e / max(float(e @ e), 1e-12), 0, 1)
        d = np.minimum(d, np.hypot(*(G - a - t[:, None] * e).T))
    z = np.where(d < cut.width / 2, cut.level - cut.depth * (1 - (2 * d / cut.width) ** 2), np.nan)
    if len(dems):
        z = np.where(np.isfinite(z), np.fmin(z, elevations(dems, G / [kx, ky] + p[0])), np.nan)
    z = z.reshape(len(y), len(x)).astype(np.float32)
    L = RasterLayer("channel correction", "", CRS.geographic(), len(x), len(y), p[0, 0] + x[0] / kx, p[0, 1] + y[0] / ky, c / kx, -c / ky, lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])
    L.correction = True                                # its cells say nothing about how fine the elevation models are, and nodes read it where they lie, not averaged
    return L


def corrected(dems, cuts):
    """Elevation models with corrections laid over them."""
    from .geodata import cell_size_m
    dems = list(dems)
    if not dems or not cuts:
        return dems
    cell = min(cell_size_m(L) for L in dems)
    out = list(dems)
    for c in cuts:                                     # one after the other: where two overlap the deeper one stays
        out.append(cut_layer(c, cell / 2, out))
    return out


def lay(mesh, cuts, place=None):
    """The nodes that lie in corrections made as deep as these are there: (mesh, how many).  Weirs keep theirs.  place(xy): longitude and latitude of positions."""
    ll = mesh.xy if place is None else place(mesh.xy)
    d, was = np.array(mesh.depth, float), np.asarray(mesh.depth, float)
    for c in cuts:
        L = cut_layer(c, c.width / 12)
        b = L.lonlat_bbox()
        k = np.flatnonzero((ll[:, 0] >= b[0]) & (ll[:, 0] <= b[2]) & (ll[:, 1] >= b[1]) & (ll[:, 1] <= b[3]))
        z = elevations([L], ll[k])
        ok = np.isfinite(z)
        d[k[ok]] = np.maximum(d[k[ok]], -z[ok])
    for b in mesh.boundaries:
        if b.back is not None or b.ibtype in (3, 13, 23):
            d[b.all_nodes()] = was[b.all_nodes()]
    n = int((d != was).sum())
    return (mesh.with_positions(mesh.xy, {**mesh.node_attrs, "depth": d}) if n else mesh), n


def _across(lines, dems, box, level, widest, cell, inside, closer=1.0, longest=GAP, most=MOST):
    """Sections square across lines (map plane) that follow channels, out to the banks or half the widest; and where the lines cross dry ground (rows of map places)."""
    A, B, shut = [], [], []
    for q in lines:
        q = np.asarray(q, float)
        k = float(_metres(q.mean(axis=0)[None])[0])
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))] * k
        if s[-1] <= 0:
            continue
        at = np.linspace(0, s[-1], max(int(s[-1] / max(cell / 2, s[-1] / 200_000)), 2) + 1)
        p = np.c_[np.interp(at, s, q[:, 0]), np.interp(at, s, q[:, 1])]
        wet = elevations(dems, _place(p)) < level
        turn = np.flatnonzero(np.diff(wet.astype(int)))
        for i, j in zip(turn[:-1], turn[1:]):          # dry from i + 1 to j
            if wet[i] and at[j] - at[i] <= longest and (inside(p[[(i + j) // 2]])).all() and ((p[i] >= box[:2]) & (p[i] <= box[2:])).all():
                out = max(int(round(4 * cell / max(at[1], 1e-9))), 1)
                k0, k1 = max(i - out, 0), min(j + 1 + out, len(at) - 1)
                shut.append((p[np.unique(np.linspace(k0, k1, 6).astype(int))], at[j] - at[i]))
        gap = max(closer * min(widest / 10, s[-1] / 3), 4 * cell)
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
        return np.zeros((0, 2)), np.zeros((0, 2)), cell, False, shut
    A, B = np.vstack(A), np.vstack(B)
    k = inside((A + B) / 2)
    A, B = A[k], B[k]
    return A[:most], B[:most], cell, len(A) > most, shut


def read(A, B, dems, corners):
    """Sections A-B (map plane) at POINTS places each: the elevation model there (NaN: none), the element (row of corners, or -1), its weights, and the metres between places."""
    n = len(A)
    t = np.linspace(0, 1, POINTS)
    P = (A[:, None] + t[None, :, None] * (B - A)[:, None]).reshape(-1, 2)
    zd = elevations(dems, _place(P)).reshape(n, POINTS)
    e, w = Locator(corners)(P)
    return zd, e, w, np.hypot(*(B - A).T) * _metres((A + B) / 2) / (POINTS - 1)


def compare(A, B, dems, node_z, corners, tri, sizes, level=0.0):
    """Read mesh and elevation model along sections A-B (map plane) and compare them.  corners: (m, 3, 2) of the elements tri near them; node_z(nodes): the
    mesh's elevation; sizes: metres, of the same elements."""
    n = len(A)
    zd, e, w, step = read(A, B, dems, corners)
    zm = np.full(len(e), np.nan)
    ok = e >= 0
    used, inv = np.unique(tri[e[ok]], return_inverse=True)
    zm[ok] = (np.asarray(node_z(used), float)[inv.reshape(-1, 3)] * w[ok]).sum(axis=1)
    zm, e = zm.reshape(n, POINTS), e.reshape(n, POINTS)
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
        if isinstance(v, np.ndarray) and len(v) == n:
            setattr(C, f.name, v[good])
    return C


def check(mesh: Mesh, dems, box=None, lines=None, level=0.0, widest=WIDEST, lonlat=None, wanted=None, closer=1.0, gap=GAP, right=(), most=MOST):
    """Cross-sections of the channels of a mesh against elevation models (load_layer; later ones win).

    box: west, south, east, north to stay in (the whole mesh); lines: arrays of longitude and latitude that follow the channels, instead of finding them;
    level: water level, metres; widest: banks farther apart than this (metres) make no channel; lonlat: the nodes' positions, for a mesh that is not in
    longitude and latitude; wanted(points): which places (longitude, latitude) to look at; closer: less than 1 puts the sections closer together; gap: dry ground across a
    channel no longer than this (metres) is doubted (0: do not look for doubtful places); right: places (longitude, latitude) where the elevation model is right after all; most: sections.  Returns a Conveyance."""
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
    here = [L for L in dems if L.crs is None or _overlap(L.lonlat_bbox(), _place(np.array([lo, hi])))]
    cell = min(cell_size_m(L) for L in [L for L in here if not getattr(L, "correction", False)] or here)
    bx = (lo[0], lo[1], hi[0], hi[1])
    if lines is not None:
        A, B, c, more, shut = _across([lonlat_to_merc(np.asarray(q)[:, 0], np.asarray(q)[:, 1]) for q in lines if len(q) > 1], dems, bx, level, widest, cell, inside, closer, gap, most)
    else:
        A, B, c, more, shut = _found(dems, bx, level, widest, cell, inside, closer, gap, most)
    deep = mesh.depth if mesh.depth is not None and np.any(mesh.depth) else None
    out = compare(A, B, dems, (lambda v: -np.asarray(deep, float)[v]) if deep is not None else (lambda v: elevations(dems, lonlat[v])), T, mesh.tri[near],
                  element_size(mesh)[near], level) if len(A) else Conveyance(level=float(level))
    out.cell, out.more, out.source = float(c), more, "the mesh's depths" if deep is not None else "the elevation models at its nodes"
    out.doubt = np.full(len(out), -1)
    if gap > 0:
        _doubt(out, shut, lines is not None, right)
    return out


def _doubt(C, shut, along, right):
    """Fill in where the elevation model seems wrong, and which sections lie there."""
    ends = [lonlat_to_merc(q[:, 0], q[:, 1]) for q in (C.a, C.b)] if len(C) else [np.zeros((0, 2))] * 2
    mid = (ends[0] + ends[1]) / 2
    o = mid.mean(axis=0) if len(mid) else np.zeros(2)
    k = float(_metres(o[None])[0]) if len(mid) else 1.0
    M, e = (mid - o) * k, ends[1] - ends[0]
    found = []
    if along:                                         # dry ground along a line that follows a channel: its size from the sections nearest to it
        for path, length in shut:
            if not len(C):
                break
            near = np.argsort(np.hypot(*(M - (path.mean(axis=0) - o) * k).T), kind="stable")[:4]
            near = near[C.conv_model[near] >= 0.5 * np.median(C.conv_model[near])]
            w = float(np.median(C.width[near]))
            found.append(Doubt("closed", _place(path), w, float(_depth_for(np.median(C.conv_model[near]), w)), float(length)))
    else:
        found += shut
    for q in pinched(C, M, e / np.maximum(np.hypot(*e.T), 1e-300)[:, None]):
        q.path = _place(q.path / k + o)
        found.append(q)
    keep, place = [], []
    fine = np.asarray(right, float).reshape(-1, 2)
    fine = lonlat_to_merc(fine[:, 0], fine[:, 1])
    for q in found:                                   # the closed ones first: a pinch beside one is the same place
        at = lonlat_to_merc(*q.at[None].T)[0]
        s = float(_metres(at[None])[0])
        if any(np.hypot(*(at - p)) * s < 1.5 * max(q.width, w) for p, w in place) or (len(fine) and (np.hypot(*(fine - at).T) * s).min() < 3 * q.width):
            continue
        q.level = C.level
        keep.append(q)
        place.append((at, q.width))
    for i, q in enumerate(keep):
        if not len(C):
            break
        p = lonlat_to_merc(q.path[:, 0], q.path[:, 1])
        p = np.vstack([a + t * (b - a) for a, b in zip(p[:-1], p[1:]) for t in np.linspace(0, 1, 9)])
        good = C.conv_model >= 0.7 * _carries(q.width, q.depth)
        C.doubt[(cKDTree(p).query(mid)[0] * _metres(mid) < 0.75 * q.width) & (C.doubt < 0) & ~good] = i
    C.doubts = keep


def _overlap(b, corners):
    lo, hi = corners.min(axis=0), corners.max(axis=0)
    return b[0] <= hi[0] and b[2] >= lo[0] and b[1] <= hi[1] and b[3] >= lo[1]


def summary(C, limit=LIMIT):
    """The outcome in a sentence."""
    d = f" In {len(C.doubts):,} place{'s' if len(C.doubts) != 1 else ''} the elevation model itself seems to close a channel." if C.doubts else ""
    if not len(C):
        return f"No channels with two banks were found (the grid's cells are {C.cell:,.0f} m, and narrower than about {3 * C.cell:,.0f} m is not seen)." + d
    w, g = C.worst(limit), C.gains(limit)
    s = f"{len(C):,} cross-sections. " + (f"{len(w):,} {'loses' if len(w) == 1 else 'lose'} more than {limit:g}% of the conveyance, the worst {-C.change[w[0]]:.0f}% of it." if len(w) else f"None loses more than {limit:g}% of the conveyance.")
    return s + (f" {len(g):,} gain{'s' if len(g) == 1 else ''} more than {limit:g}%." if len(g) else "") + (f" Only the {MOST:,} narrowest places were looked at: choose a smaller area for the rest." if C.more else "") + d
