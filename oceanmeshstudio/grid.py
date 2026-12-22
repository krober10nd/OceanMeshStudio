"""Structured grids in a local projection, shared by the sizing functions and the signed distance function.

A Grid has square cells of `dx` metres in a transverse Mercator projection.  Values are arrays of shape
(ny, nx); row i is at y0 + i*dx and column j at x0 + j*dx (cell centres).

The work that OceanMesh2D does with k-d tree searches and point-in-polygon tests on every grid point is
done here with whole-grid operations, which cost about the same per cell whatever the shoreline size:

* rasterize_rings  even-odd fill of polygons by scan lines (one pass over the edge crossings)
* edt              Euclidean distance transform to marked cells (scipy.ndimage), in metres
* limit_gradation  h(x) <= h(y) + g |x - y|, as OceanMesh2D's limgrad, by two raster sweeps whose
                   in-row step is a running minimum, so the cost does not depend on how far sizes spread
* filt2            Gaussian low, high, band-pass and band-stop filters, as OceanMesh2D / oceanmesh filt2
* sample_raster    an elevation model sampled at grid points (decimated read, then bilinear)

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy import ndimage

from . import parallel as par
from .mesh import TransverseMercator
from .cancel import check as _stop_check

EARTH_RADIUS = 6371000.0


@dataclass
class Grid:
    proj: TransverseMercator
    x0: float
    y0: float
    dx: float
    nx: int
    ny: int

    @classmethod
    def covering(cls, proj, box, dx, max_cells=25_000_000, pad=2):
        """A grid over box (x0, y0, x1, y1) in projected metres; dx is enlarged if the grid would exceed
        max_cells."""
        x0, y0, x1, y1 = box
        w, h = max(x1 - x0, dx), max(y1 - y0, dx)
        dx = max(dx, math.sqrt(w * h / max_cells))
        nx, ny = int(math.ceil(w / dx)) + 1 + 2 * pad, int(math.ceil(h / dx)) + 1 + 2 * pad
        return cls(proj, x0 - pad * dx, y0 - pad * dx, float(dx), nx, ny)

    @property
    def shape(self):
        return (self.ny, self.nx)

    @property
    def box(self):
        return (self.x0, self.y0, self.x0 + (self.nx - 1) * self.dx, self.y0 + (self.ny - 1) * self.dx)

    @property
    def xs(self):
        return self.x0 + self.dx * np.arange(self.nx)

    @property
    def ys(self):
        return self.y0 + self.dx * np.arange(self.ny)

    def points(self, stride=1):
        X, Y = np.meshgrid(self.xs[::stride], self.ys[::stride])
        return np.c_[X.ravel(), Y.ravel()]

    def lonlat(self, stride=1):
        P = self.points(stride)
        return self.proj.inverse(P[:, 0], P[:, 1])

    def scale_factor(self, P=None):
        """Lengths on the plane over true ones (transverse Mercator: 1 on the central meridian)."""
        if not isinstance(self.proj, TransverseMercator):
            if P is not None:
                return self.proj.scale(P)
            return (1.0 + (self.xs[None, :] ** 2 + self.ys[:, None] ** 2) / (4 * 6378137.0 ** 2)).astype(np.float32)
        x = self.xs[None, :] if P is None else P[:, 0]
        k = 1.0 + x ** 2 / (2 * EARTH_RADIUS ** 2)
        return np.broadcast_to(k, self.shape) if P is None else k

    def fractional(self, P):
        return (P[:, 0] - self.x0) / self.dx, (P[:, 1] - self.y0) / self.dx

    def contains(self, P, margin=0.0):
        fx, fy = self.fractional(P)
        return (fx >= -margin) & (fy >= -margin) & (fx <= self.nx - 1 + margin) & (fy <= self.ny - 1 + margin)

    def interp(self, V, P, outside=None):
        """Bilinear interpolation of grid values V at points P (projected metres).  Points off the grid take
        the nearest edge value, or `outside` if given.  NaN cells spread NaN to their neighbours' weights."""
        fx, fy = self.fractional(P)
        cx = np.clip(fx, 0, self.nx - 1.000001)
        cy = np.clip(fy, 0, self.ny - 1.000001)
        j, i = cx.astype(np.int64), cy.astype(np.int64)
        a, b = cy - i, cx - j
        out = (V[i, j] * (1 - a) * (1 - b) + V[i, j + 1] * (1 - a) * b + V[i + 1, j] * a * (1 - b)
               + V[i + 1, j + 1] * a * b)
        if outside is not None:
            off = (fx < -0.5) | (fy < -0.5) | (fx > self.nx - 0.5) | (fy > self.ny - 0.5)
            out = np.where(off, outside, out)
        return out

    def subgrid(self, box, dx=None):
        """A grid over part of this one (same projection), optionally at another spacing."""
        return Grid.covering(self.proj, box, dx or self.dx)


# ----------------------------------------------------------------------------- rasterising
def ring_edges(rings):
    segs = [np.stack([r, np.roll(r, -1, axis=0)], axis=1) for r in rings if len(r) >= 3]
    return np.concatenate(segs) if segs else np.zeros((0, 2, 2))


def rasterize_rings(grid: Grid, rings, edges=None):
    """Boolean mask of cell centres inside the rings (even-odd rule), by scan lines."""
    E = ring_edges(rings) if edges is None else edges
    mask = np.zeros(grid.shape, bool)
    if len(E) == 0:
        return mask
    ya, yb = E[:, 0, 1], E[:, 1, 1]
    lo, hi = np.minimum(ya, yb), np.maximum(ya, yb)
    # rows whose centre y satisfies lo <= y < hi
    r0 = np.ceil((lo - grid.y0) / grid.dx).astype(np.int64)
    r1 = np.ceil((hi - grid.y0) / grid.dx).astype(np.int64) - 1
    r0, r1 = np.maximum(r0, 0), np.minimum(r1, grid.ny - 1)
    n = np.maximum(r1 - r0 + 1, 0)
    keep = n > 0
    E, r0, n = E[keep], r0[keep], n[keep]
    if len(E) == 0:
        return mask
    total = int(n.sum())
    toggles = np.zeros(grid.ny * (grid.nx + 1), np.int32)
    CH = 20_000_000                                       # crossings per batch, to bound memory
    cum = np.cumsum(n)
    start = 0
    while start < len(E):
        stop = int(np.searchsorted(cum, (cum[start - 1] if start else 0) + CH, side="right"))
        stop = max(stop, start + 1)
        e, rr0, nn = E[start:stop], r0[start:stop], n[start:stop]
        eid = np.repeat(np.arange(len(e)), nn)
        row = np.repeat(rr0, nn) + (np.arange(int(nn.sum())) - np.repeat(np.cumsum(nn) - nn, nn))
        y = grid.y0 + row * grid.dx
        x1, y1, x2, y2 = e[eid, 0, 0], e[eid, 0, 1], e[eid, 1, 0], e[eid, 1, 1]
        x = x1 + (y - y1) * (x2 - x1) / np.where(y2 == y1, 1e-300, y2 - y1)
        col = np.clip(np.ceil((x - grid.x0) / grid.dx).astype(np.int64), 0, grid.nx)
        toggles += np.bincount(row * (grid.nx + 1) + col, minlength=len(toggles)).astype(np.int32)
        start = stop
    t = toggles.reshape(grid.ny, grid.nx + 1)[:, :grid.nx]
    return par.rows(lambda s: (np.cumsum(t[s], axis=1) & 1).astype(bool), grid.ny, _lines(grid.nx))


def _lines(nx):
    """Grid lines to a piece of work."""
    return max(1, 4 * par.GRAIN // max(nx, 1))


def steepness(Z, dx):
    """|grad Z| of grid values (central differences, one-sided at the rim)."""
    def some(s):
        a, b = max(s.start - 1, 0), min(s.stop + 1, len(Z))
        gy, gx = np.gradient(Z[a:b], dx)
        return np.hypot(gx, gy)[s.start - a:s.stop - a]
    return par.rows(some, len(Z), max(3, _lines(Z.shape[1])))


def densify(lines, spacing, closed=None):
    """Points along polylines no farther apart than `spacing`."""
    out = []
    for k, p in enumerate(lines):
        if len(p) == 0:
            continue
        q = np.vstack([p, p[:1]]) if (closed is not None and closed[k]) else p
        if len(q) == 1:
            out.append(q)
            continue
        d = np.hypot(*np.diff(q, axis=0).T)
        m = np.maximum(1, np.ceil(d / spacing).astype(np.int64))
        t = np.concatenate([np.arange(mm) / mm for mm in m]) if len(m) < 2000 else \
            (np.arange(int(m.sum())) - np.repeat(np.cumsum(m) - m, m)) / np.repeat(m, m)
        s = np.repeat(np.arange(len(m)), m)
        out.append(q[s] + t[:, None] * (q[s + 1] - q[s]))
        if closed is None or not closed[k]:
            out.append(q[-1:])
    return np.vstack(out) if out else np.zeros((0, 2))


def mark_points(grid: Grid, P):
    """Mask of the cells containing points P."""
    m = np.zeros(grid.shape, bool)
    if len(P) == 0:
        return m
    fx, fy = grid.fractional(P)
    j, i = np.rint(fx).astype(np.int64), np.rint(fy).astype(np.int64)
    ok = (i >= 0) & (j >= 0) & (i < grid.ny) & (j < grid.nx)
    m[i[ok], j[ok]] = True
    return m


def edt(grid: Grid, sources, return_indices=False):
    """Distance in metres from each cell centre to the nearest source cell centre."""
    if not sources.any():
        d = np.full(grid.shape, np.inf)
        return (d, None) if return_indices else d
    ij = ndimage.distance_transform_edt(~sources, sampling=grid.dx, return_distances=False, return_indices=True)
    j = np.arange(grid.nx)

    def some(s):
        a = (ij[0, s] - np.arange(s.start, s.stop)[:, None]).astype(float) * grid.dx
        b = (ij[1, s] - j).astype(float) * grid.dx
        return np.sqrt(a * a + b * b)
    d = par.rows(some, grid.ny, _lines(grid.nx))
    return (d, ij) if return_indices else d


def distance_to_lines(grid: Grid, lines, closed=None):
    """Distance (metres) from every cell centre to a set of polylines, to within about half a cell."""
    P = densify(lines, grid.dx * 0.5, closed)
    return edt(grid, mark_points(grid, P))


# ----------------------------------------------------------------------------- gradation (limgrad)
_FWD = [(-1, -1, math.sqrt(2)), (-1, 0, 1.0), (-1, 1, math.sqrt(2)), (-1, -2, math.sqrt(5)), (-1, 2, math.sqrt(5)),
        (-2, -1, math.sqrt(5)), (-2, 1, math.sqrt(5))]


def limit_gradation(H, dx, g, passes=2):
    """Smallest field <= H with |grad h| <= g everywhere:  h(x) = min_y ( H(y) + g |x - y| ), with the
    Euclidean distance approximated by a 5x5 chamfer metric (within 2 %).  g may be a scalar or an array
    (the rate at each cell).  Cells with NaN in H are left unconstrained sources of nothing (they take
    values from their neighbours)."""
    h = np.where(np.isfinite(H), H, np.inf).astype(np.float64)
    ny, nx = h.shape
    G = np.broadcast_to(np.asarray(g, float), h.shape)
    # cumulative horizontal cost along each row: moving from column k to j (k < j) costs C[j] - C[k]
    C = np.cumsum(G * dx, axis=1)
    for _ in range(passes):
        _stop_check()
        for direction in (1, -1):
            rows = range(ny) if direction == 1 else range(ny - 1, -1, -1)
            for i in rows:
                if i % 512 == 0:
                    _stop_check()
                row = h[i]
                gi = G[i] * dx
                for di, dj, w in _FWD:
                    ii = i + di * direction
                    if ii < 0 or ii >= ny:
                        continue
                    dj = dj * direction
                    src = h[ii]
                    if dj > 0:
                        np.minimum(row[dj:], src[:-dj] + w * gi[dj:], out=row[dj:])
                    elif dj < 0:
                        np.minimum(row[:dj], src[-dj:] + w * gi[:dj], out=row[:dj])
                    else:
                        np.minimum(row, src + w * gi, out=row)
                # along the row in both directions:  row[j] = min_k (row[k] + |C[j] - C[k]|)
                c = C[i]
                np.minimum(row, np.minimum.accumulate(row - c) + c, out=row)
                np.minimum(row, (np.minimum.accumulate((row + c)[::-1]))[::-1] - c, out=row)
    return np.where(np.isinf(h), np.nan, h)


# ----------------------------------------------------------------------------- filters
def filt2(Z, res, wl, kind="lowpass", truncate=2.6):
    """Gaussian filters as OceanMesh2D / oceanmesh filt2: sigma = (wavelength / resolution) / 2 pi.
    kind: lowpass, highpass, bandpass (wl = [short, long]) or bandstop.  NaN cells are filled from their
    nearest neighbour first."""
    Z = _fill_nan(Z)
    if kind == "lowpass":
        return ndimage.gaussian_filter(Z, (wl / res) / (2 * math.pi), truncate=truncate, mode="nearest")
    if kind == "highpass":
        return Z - filt2(Z, res, wl, "lowpass", truncate)
    lo, hi = min(wl), max(wl)
    if kind == "bandpass":
        return filt2(filt2(Z, res, hi, "highpass", truncate), res, lo, "lowpass", truncate)
    if kind == "bandstop":
        return filt2(Z, res, hi, "lowpass", truncate) - filt2(Z, res, lo, "highpass", truncate)
    raise ValueError("kind must be lowpass, highpass, bandpass or bandstop")


def _fill_nan(Z):
    bad = ~np.isfinite(Z)
    if not bad.any():
        return Z
    if bad.all():
        return np.zeros_like(Z)
    _, (ii, jj) = ndimage.distance_transform_edt(bad, return_indices=True)
    return Z[ii, jj]


def rossby_filtered_gradient(grid: Grid, Z, lat, factor=1.0, baroclinic=False):
    """|grad b| of the bathymetry low-pass filtered at a fraction of the local Rossby radius (OceanMesh2D
    slope function with fl < 0): cells are binned by log2(radius / (dx * factor)) and each bin uses the
    bathymetry filtered at dx * 2^bin."""
    depth = np.maximum(1.0, -Z)
    f = 2 * 7.29e-5 * np.abs(np.sin(np.radians(lat)))
    c = 2.5e-3 * depth / math.pi if baroclinic else np.sqrt(9.807 * depth)
    with np.errstate(divide="ignore", invalid="ignore"):
        rosb = c / f
        eq = np.abs(lat) < 5
        rosb[eq] = np.sqrt(c[eq] / (4 * 7.29e-5 * np.cos(np.radians(lat[eq])) / EARTH_RADIUS))
    rosb = np.minimum(np.nan_to_num(rosb, nan=1e7, posinf=1e7), 1e7)
    level = np.clip(np.floor(np.log2(np.maximum(rosb / grid.dx / factor, 1e-9))), 0, 10).astype(int)
    out = np.empty(Z.shape)
    Zf = _fill_nan(Z)
    for lv in np.unique(level):
        sel = level == lv
        Zl = Zf if lv == 0 else filt2(Zf, grid.dx, grid.dx * (2.01 if lv == 1 else 2 ** lv), "lowpass")
        out[sel] = steepness(Zl, grid.dx)[sel]
    return out


# ----------------------------------------------------------------------------- elevation models on a grid
def sample_raster(grid: Grid, layer, stride=1, cell_m=None):
    """Elevation (metres, positive up) of a raster layer at grid points (NaN off the raster).  The raster is
    read decimated so that its cells are no finer than about half a grid cell."""
    from .geodata import _bilinear_bands
    ll = grid.lonlat(stride)
    xy = layer.crs.from_lonlat(ll[:, 0], ll[:, 1])
    c, r = layer.colrow(xy[:, 0], xy[:, 1])
    # native cell size in metres, roughly
    if layer.crs.kind == "geographic":
        lat = np.nanmean(ll[:, 1])
        cell = abs(layer.dx) * 111_320 * max(math.cos(math.radians(lat)), 0.05)
    else:
        cell = abs(layer.dx)
    step = max(1, int((cell_m or grid.dx * stride) / 2 // max(cell, 1e-9)))
    if step == 1:
        return _bilinear_bands(layer, c, r, 40_000_000).reshape(-1)
    sub = _Decimated(layer, step)
    return _bilinear_bands(sub, c / step, r / step, 40_000_000).reshape(-1)


class _Decimated:
    """A raster layer seen every `step` cells (for reading coarse samples of a fine elevation model)."""

    def __init__(self, layer, step):
        self.layer, self.step = layer, step
        self.width = (layer.width + step - 1) // step
        self.height = (layer.height + step - 1) // step

    def read(self, row0, row1, col0, col1, step=1):
        s = self.step
        return self.layer.read(row0 * s, min(row1 * s, self.layer.height), col0 * s, min(col1 * s, self.layer.width), s * step)


def elevation_on_grid(grid: Grid, layers, stride=1):
    """Elevation from a stack of raster layers (or a RasterStack): later layers take precedence wherever they have
    data, as OceanMesh2D msh.interp with a cell array, so the usual order is coarsest to finest.  The finest is read
    first and each earlier layer only fills what is still missing, so a fully covered grid reads nothing more."""
    layers = list(getattr(layers, "members", layers))
    z = np.full(grid.ny * grid.nx if stride == 1 else len(grid.points(stride)), np.nan)
    for L in reversed(layers):
        miss = ~np.isfinite(z)
        if not miss.any():
            break
        zz = sample_raster(grid, L, stride)
        z[miss] = zz[miss]
    shape = grid.shape if stride == 1 else (len(grid.ys[::stride]), len(grid.xs[::stride]))
    return z.reshape(shape)
