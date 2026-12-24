"""A section along a line: the elevation model against the depths of a mesh, the element sizes below, and how much of the flow area the mesh keeps.

The line is cut with every element it crosses, so the mesh's profile has a point at each element edge and is straight between them, exactly
what a model on that mesh sees.

    from oceanmeshstudio import read_mesh, load_layer
    from oceanmeshstudio.transect import transect
    T = transect(read_mesh("fort.14"), [(-60.02, 35.01), (-59.98, 35.01)], [load_layer("dem.tif")])
    T.area_model, T.area_mesh                 # below 0 m, over the part both cover
    T.write("section.csv")

Author: Keith Roberts.
"""
from __future__ import annotations

import csv
import io
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .mesh import Mesh, across, haversine
from .weirs import _seg_cross

MOST = 4000                                          # places along a line at which the elevation model is read


def crossed(T, a, b):
    """Which triangles T (m, 3, 2) the segment a-b goes through, and where: (rows, t0, t1), in order along it, t from 0 to 1.
    Triangles only touched at a point are left out."""
    T, a, b = np.asarray(T, float), np.asarray(a, float), np.asarray(b, float)
    d = b - a
    area = (T[:, 1, 0] - T[:, 0, 0]) * (T[:, 2, 1] - T[:, 0, 1]) - (T[:, 1, 1] - T[:, 0, 1]) * (T[:, 2, 0] - T[:, 0, 0])
    sign = np.where(area < 0, -1.0, 1.0)
    t0, t1 = np.zeros(len(T)), np.ones(len(T))
    for i in range(3):                                # inside is to the left of each edge
        p, e = T[:, i], T[:, (i + 1) % 3] - T[:, i]
        f = sign * (e[:, 0] * (a[1] - p[:, 1]) - e[:, 1] * (a[0] - p[:, 0]))
        g = sign * (e[:, 0] * d[1] - e[:, 1] * d[0])
        with np.errstate(divide="ignore", invalid="ignore"):
            t = -f / g
        t0 = np.where(g > 0, np.maximum(t0, t), t0)
        t1 = np.where(g < 0, np.minimum(t1, t), t1)
        t1 = np.where((g == 0) & (f < 0), -1.0, t1)
    k = np.flatnonzero((t1 - t0 > 1e-12) & (area != 0))
    k = k[np.lexsort((k, t0[k]))]
    t0, t1 = t0[k], t1[k]
    if len(k) > 1:                                    # a segment along an edge lies in the elements on both its sides: one is enough
        keep = np.r_[True, t1[1:] > np.maximum.accumulate(t1)[:-1] + 1e-12]
        k, t0, t1 = k[keep], t0[keep], t1[keep]
    return k, t0, t1


def weights(T, p):
    """Barycentric weights of points p (m, 2) in triangles T (m, 3, 2)."""
    a, u, v, q = T[:, 0], T[:, 1] - T[:, 0], T[:, 2] - T[:, 0], p - T[:, 0]
    D = u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
    s, t = (q[:, 0] * v[:, 1] - q[:, 1] * v[:, 0]) / D, (u[:, 0] * q[:, 1] - u[:, 1] * q[:, 0]) / D
    return np.c_[1 - s - t, s, t]


def area_below(s, z, level=0.0):
    """Area between a water level and a profile that is straight between its points (gaps are NaN), where the profile is lower."""
    s, h = np.asarray(s, float), level - np.asarray(z, float)
    w, a, b = np.diff(s), h[:-1], h[1:]
    with np.errstate(divide="ignore", invalid="ignore"):
        one = np.maximum(a, b) ** 2 / np.abs(b - a) / 2             # the wet triangle where the profile goes through the level
    out = np.where((a >= 0) & (b >= 0), (a + b) / 2, np.where((a <= 0) & (b <= 0), 0.0, one)) * w
    return float(np.nansum(np.where(np.isfinite(a + b), out, 0.0)))


@dataclass
class Transect:
    line: np.ndarray                                  # the corners of the line (k, 2), longitude and latitude (or the mesh's own coordinates)
    corners: np.ndarray                               # their distances along it, metres
    s: np.ndarray                                     # places where the elevation model was read: distance ...
    at: np.ndarray                                    # ... and position
    model: np.ndarray                                 # elevation there, metres, positive up (NaN: no data)
    size: np.ndarray | None                           # the size function there, metres
    element: np.ndarray                               # elements crossed, in order (from 0)
    s0: np.ndarray                                    # where each is entered and left
    s1: np.ndarray
    z0: np.ndarray                                    # the mesh's elevation there
    z1: np.ndarray
    h: np.ndarray                                     # size of each element, metres
    level: float
    area_model: float                                 # below the level, where the mesh is
    area_mesh: float
    area_outside: float                               # the model's, where there is no mesh
    source: str = ""                                  # what the mesh's elevations are from
    weirs: list = field(default_factory=list)         # (where a weir's one face is met, the other, crest elevation), metres

    @property
    def change(self):
        """The mesh's flow area against the model's, in percent."""
        return 100 * (self.area_mesh / self.area_model - 1) if self.area_model > 0 else None

    def mesh_at(self, s):
        """The mesh's elevation, element (or -1) and element size at distances along the line."""
        k = np.searchsorted(self.s0, s, side="right") - 1
        ok = (k >= 0) & (len(self.s0) > 0)
        ok[ok] = s[ok] <= self.s1[k[ok]] + 1e-9
        z, e, h = np.full(len(s), np.nan), np.full(len(s), -1), np.full(len(s), np.nan)
        j = k[ok]
        f = (s[ok] - self.s0[j]) / np.maximum(self.s1[j] - self.s0[j], 1e-12)
        z[ok], e[ok], h[ok] = self.z0[j] + np.clip(f, 0, 1) * (self.z1[j] - self.z0[j]), self.element[j], self.h[j]
        return z, e, h

    def rows(self):
        """A table: a header and one row for each place read and each element edge crossed."""
        s = np.unique(np.round(np.r_[self.s, self.s0, self.s1], 6))
        x, y = np.interp(s, self.s, self.at[:, 0]), np.interp(s, self.s, self.at[:, 1])
        z, e, h = self.mesh_at(s)
        cols = [s, x, y, np.interp(s, self.s, self.model), z, e + 1, h] + ([np.interp(s, self.s, self.size)] if self.size is not None else [])
        head = ["distance_m", "x", "y", "elevation_model_m", "mesh_m", "element", "element_size_m"] + (["size_function_m"] if self.size is not None else [])
        fmt = ["%.3f", "%.8f", "%.8f", "%.3f", "%.3f", "%d", "%.2f"] + ["%.2f"] * (self.size is not None) + ["%.3f"] * bool(self.weirs)
        if self.weirs:
            crest = np.full(len(s), np.nan)
            for a, b, c in self.weirs:
                crest[(s >= a - 1e-5) & (s <= b + 1e-5)] = c
            cols, head = cols + [crest], head + ["weir_crest_m"]
        return [head] + [["" if not np.isfinite(v) or (f == "%d" and v < 1) else f % v for v, f in zip(r, fmt)] for r in zip(*cols)]

    def write(self, path, overwrite=False):
        path = Path(path)
        if path.exists() and not overwrite:
            raise FileExistsError(f"{path} exists; pass overwrite=True")
        out = io.StringIO()
        csv.writer(out, lineterminator="\n").writerows(self.rows())
        path.write_text(out.getvalue(), encoding="utf-8")
        return path


def elevations(layers, lonlat):
    """Elevation at places from a stack of elevation models (later ones win; earlier ones fill what they lack)."""
    from .geodata import _bilinear_bands
    z = np.full(len(lonlat), np.nan)
    for L in reversed(list(layers)):
        miss = np.flatnonzero(~np.isfinite(z))
        if not len(miss):
            break
        xy = L.crs.from_lonlat(lonlat[miss, 0], lonlat[miss, 1])
        c, r = L.colrow(xy[:, 0], xy[:, 1])
        z[miss] = _bilinear_bands(L, c, r, 40_000_000)
    return z


def weir_faces(mesh, plane):
    """The faces of a mesh's weirs in a plane (plane(nodes) gives positions), with their crest elevations, for section()."""
    out = []
    for b in mesh.boundaries:
        if b.back is None or len(b.back) != len(b.nodes) or len(b.nodes) < 2:
            continue
        crest = np.full(len(b.nodes), np.nan)
        for i, e in enumerate(b.extra or []):
            f = str(e).split()
            if len(f) > 1:
                crest[i] = float(f[1])
        out.append((plane(b.nodes), plane(b.back), crest))
    return out


def _weirs_met(weirs, a, b):
    """Where a segment a-b goes through weirs: (fraction at one face, at the other, crest), in order."""
    d, out = b - a, []
    for front, back, crest in weirs:
        met = []
        for f in (front, back):
            _, j, x = _seg_cross(a[None], b[None], f[:-1], f[1:])
            w = np.hypot(*(x - f[j]).T) / np.maximum(np.hypot(*(f[j + 1] - f[j]).T), 1e-300)
            met.append((((x - a) @ d) / (d @ d), crest[j] + w * (crest[j + 1] - crest[j])))
        (t, c), (u, _) = met
        for ti, ci in zip(t, c):
            if len(u):
                k = int(np.argmin(np.abs(u - ti)))
                out.append((min(ti, u[k]), max(ti, u[k]), float(ci)))
    return sorted(out)


def section(line, nodes, tri, near, sizes, node_z, position, distance, model, size=None, cell=None, level=0.0, source="", weirs=()):
    """The work behind transect(), on any map plane: `line` and `nodes(rows)` are in that plane, straight lines in it are what is cut.

    near(lo, hi): elements that may lie in a box; tri(rows): their nodes; nodes(rows of 3): corners (m, 3, 2); sizes(elements), node_z(nodes);
    position(points): longitude and latitude (or the mesh's own coordinates); distance(positions): metres between consecutive ones;
    model(positions), size(points): elevation and size function; cell: metres between the values of the elevation model;
    weirs: from weir_faces(), in the same plane."""
    line = np.asarray(line, float).reshape(-1, 2)
    if len(line) < 2 or not (np.abs(np.diff(line, axis=0)).sum(axis=1) > 0).all():
        raise ValueError("a transect needs two or more different points")
    f = np.linspace(0, 1, 257)
    along = []                                                    # distance as a function of the fraction, for each piece of the line
    for a, b in zip(line[:-1], line[1:]):
        along.append(np.r_[0, np.cumsum(distance(position(a + f[:, None] * (b - a))))])
    corners = np.r_[0, np.cumsum([x[-1] for x in along])]
    total = corners[-1]
    step = max(total / MOST, min(cell or total / 500, total / 100))
    s, pts = [], []
    E, S0, S1, Z0, Z1, W = [], [], [], [], [], []
    for i, (a, b) in enumerate(zip(line[:-1], line[1:])):
        n = max(int(np.ceil(along[i][-1] / step)), 1)
        t = np.linspace(0, 1, n + 1)
        s.append(corners[i] + np.interp(t, f, along[i]))
        pts.append(a + t[:, None] * (b - a))
        W += [(*(corners[i] + np.interp([p, q], f, along[i])), c) for p, q, c in _weirs_met(weirs, a, b)]
        e = near(np.minimum(a, b), np.maximum(a, b))
        if not len(e):
            continue
        N = tri(e)
        T = nodes(N)
        k, t0, t1 = crossed(T, a, b)
        if not len(k):
            continue
        used, inv = np.unique(N[k], return_inverse=True)
        zn = np.asarray(node_z(used), float)[inv.reshape(-1, 3)]
        for t, S, Z in ((t0, S0, Z0), (t1, S1, Z1)):
            S.append(corners[i] + np.interp(t, f, along[i]))
            Z.append((weights(T[k], a + t[:, None] * (b - a)) * zn).sum(axis=1))
        E.append(e[k])
    join = lambda q, dt=float: np.concatenate(q) if q else np.zeros(0, dt)
    s, pts = np.concatenate(s), np.concatenate(pts)
    at = position(pts)
    T = Transect(position(line), corners, s, at, model(at) if model else np.full(len(s), np.nan), size(pts) if size else None,
                 join(E, np.int64).astype(np.int64), join(S0), join(S1), join(Z0), join(Z1), np.zeros(0), level, 0.0, 0.0, 0.0, source, W)
    T.h = np.asarray(sizes(T.element), float) if len(T.element) else np.zeros(0)
    # both on the same places, so that the areas are compared where both have values
    q = np.unique(np.r_[s, T.s0, T.s1])
    zm = np.interp(q, s, T.model)
    lo, hi = q[:-1], q[1:]
    mid, _, _ = T.mesh_at((lo + hi) / 2)
    for a, b, za, zb, m in _pieces(q, zm, mid):
        if m:
            T.area_model += area_below([a, b], [za, zb], level)
        else:
            T.area_outside += area_below([a, b], [za, zb], level)
    have = np.isfinite(np.interp((T.s0 + T.s1) / 2, s, T.model)) if model else np.ones(len(T.s0), bool)
    T.area_mesh = float(sum(area_below([a, b], [c, d], level) for a, b, c, d in zip(T.s0[have], T.s1[have], T.z0[have], T.z1[have])))
    return T


def _pieces(q, z, mid):
    for i in range(len(q) - 1):
        if np.isfinite(z[i]) and np.isfinite(z[i + 1]):
            yield q[i], q[i + 1], z[i], z[i + 1], np.isfinite(mid[i])


def transect(mesh: Mesh, line, dems=(), level=0.0, size=None):
    """A section of a mesh along a line given in its own coordinates (longitude and latitude, or metres), with elevation models from
    load_layer (later ones win), which need a mesh in longitude and latitude.  size: the size function at points, if wanted."""
    from .quality import element_size
    dems = list(dems)
    if dems and not mesh.geographic:
        raise ValueError("comparing with an elevation model needs the mesh in longitude and latitude: project it first")
    depth = mesh.depth if mesh.depth is not None and np.any(mesh.depth) else None
    corner = lambda N: np.dstack([across(mesh.xy[N][:, :, 0]) if mesh.geographic else mesh.xy[N][:, :, 0], mesh.xy[N][:, :, 1]])
    c = mesh.xy[mesh.tri]

    def near(lo, hi):
        return np.flatnonzero((c.min(axis=1) <= hi).all(axis=1) & (c.max(axis=1) >= lo).all(axis=1))
    if mesh.geographic:
        dist = lambda p: haversine(p[:-1, 0], p[:-1, 1], p[1:, 0], p[1:, 1])
    else:
        dist = lambda p: np.hypot(*np.diff(p, axis=0).T)
    h = element_size(mesh)
    from .geodata import cell_size_m
    return section(line, corner, lambda e: mesh.tri[e], near, lambda e: h[e],
                   (lambda v: -np.asarray(depth, float)[v]) if depth is not None else (lambda v: elevations(dems, mesh.xy[v])) if dems else (lambda v: np.full(len(v), np.nan)),
                   lambda p: np.asarray(p, float), dist, (lambda p: elevations(dems, p)) if dems else None, size,
                   min(cell_size_m(L) for L in dems) if dems else None, float(level), "the mesh's depths" if depth is not None else "the elevation models at the nodes",
                   weir_faces(mesh, lambda v: mesh.xy[v]))
