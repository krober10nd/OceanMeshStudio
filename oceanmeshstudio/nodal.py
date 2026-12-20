"""ADCIRC nodal attributes (fort.13): the attributes OceanMesh2D handles, set by default, inside polygons, from
a raster, by calculation (tau0) or from land cover (Manning's n, canopy, directional wind roughness), and read
and written as fort.13.

Values live on the mesh as node attributes named "f13:<name>" (one value per node) or "f13:<name>:<k>"
(several), so every mesh operation carries them along like depth.

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .cancel import check as _stop_check

PREFIX = "f13:"


@dataclass(frozen=True)
class Attribute:
    units: str
    n: int                    # values per node
    default: tuple
    label: str
    note: str = ""


ATTRIBUTES = {
    "mannings_n_at_sea_floor": Attribute("s/m^(1/3)", 1, (0.02,), "Manning's n", "bottom friction; from land cover or polygons"),
    "quadratic_friction_coefficient_at_sea_floor": Attribute("unitless", 1, (0.0025,), "quadratic friction coefficient"),
    "surface_canopy_coefficient": Attribute("unitless", 1, (1.0,), "surface canopy coefficient",
                                            "0 where a canopy blocks the wind, 1 elsewhere; from land cover"),
    "surface_directional_effective_roughness_length": Attribute("m", 12, (0.0,) * 12, "directional wind roughness (z0)",
        "12 upwind sectors, the first for wind blowing to the east, counter-clockwise; from land cover"),
    "primitive_weighting_in_continuity_equation": Attribute("unitless", 1, (0.03,), "tau0 (primitive weighting)",
        "OceanMesh2D Calc_tau0: 0.03, or 0.02 / 0.005 in shallow / deep water where nodes are far apart"),
    "average_horizontal_eddy_viscosity_in_sea_water_wrt_depth": Attribute("m^2/s", 1, (0.05,), "horizontal eddy viscosity"),
    "surface_submergence_state": Attribute("unitless", 1, (0.0,), "surface submergence state", "1 starts dry"),
    "initial_river_elevation": Attribute("m", 1, (0.0,), "initial river elevation"),
    "advection_state": Attribute("m", 1, (-999.0,), "advection state", "advection is off where the depth is less than this"),
    "subgrid_barrier": Attribute("m", 1, (99999.0,), "subgrid barrier"),
    "elemental_slope_limiter": Attribute("unitless", 1, (-1e-3,), "elemental slope limiter"),
    "sea_surface_height_above_geoid": Attribute("m", 1, (0.0,), "sea surface height above geoid"),
    "internal_tide_friction": Attribute("1/s", 3, (0.0, 0.0, 0.0), "internal tide friction"),
}


def attribute_info(name, meta=None):
    """The Attribute of a name: the built-in one, or one described in `meta` (as read from a fort.13)."""
    if meta and name in meta:
        return meta[name]
    if name in ATTRIBUTES:
        return ATTRIBUTES[name]
    raise KeyError(f"unknown nodal attribute {name!r}")


def keys(name, n):
    return [PREFIX + name] if n == 1 else [f"{PREFIX}{name}:{k}" for k in range(n)]


def present(mesh):
    """Names of the nodal attributes the mesh holds, in the order first set."""
    out = []
    for k in mesh.node_attrs:
        if k.startswith(PREFIX):
            nm = k[len(PREFIX):].split(":")[0]
            if nm not in out:
                out.append(nm)
    return out


def get(mesh, name, meta=None):
    """(n_nodes, values per node) array, or None when the mesh does not hold it."""
    a = attribute_info(name, meta)
    ks = keys(name, a.n)
    if not all(k in mesh.node_attrs for k in ks):
        return None
    return np.column_stack([np.asarray(mesh.node_attrs[k], float) for k in ks])


def set_values(mesh, name, values, meta=None):
    a = attribute_info(name, meta)
    v = np.asarray(values, float)
    if v.ndim == 1:
        v = v[:, None]
    if v.shape != (mesh.n_nodes, a.n):
        if v.shape == (mesh.n_nodes, 1):
            v = np.repeat(v, a.n, axis=1)
        else:
            raise ValueError(f"{name}: expected {a.n} value(s) for each of {mesh.n_nodes:,} nodes")
    for j, k in enumerate(keys(name, a.n)):
        mesh.node_attrs[k] = v[:, j].copy()


def remove(mesh, name, meta=None):
    a = attribute_info(name, meta)
    for k in keys(name, a.n):
        mesh.node_attrs.pop(k, None)


def ensure(mesh, name, default=None, meta=None):
    """The attribute's values, created at the default if the mesh has none yet."""
    v = get(mesh, name, meta)
    if v is None:
        a = attribute_info(name, meta)
        d = np.asarray(default if default is not None else a.default, float).reshape(-1)
        v = np.tile(d if len(d) == a.n else np.repeat(d[:1], a.n), (mesh.n_nodes, 1))
        set_values(mesh, name, v, meta)
    return v


# ----------------------------------------------------------------------------- setting values
def set_where(mesh, name, mask, value, meta=None):
    """Give the nodes in `mask` a value (one number, or one per value of the attribute).  Returns how many."""
    v = ensure(mesh, name, meta=meta).copy()
    val = np.asarray(value, float).reshape(-1)
    v[np.asarray(mask, bool)] = val if len(val) == v.shape[1] else val[0]
    set_values(mesh, name, v, meta)
    return int(np.count_nonzero(mask))


def nodes_in_polygons(xy, rings, inside=True):
    """Nodes (in the same coordinates as the rings) inside any of the rings (even-odd), or outside all."""
    from .domain import inpoly, ring_edges
    rings = [np.asarray(r, float)[:, :2] for r in rings if len(r) >= 3]
    if not rings:
        return np.zeros(len(xy), bool)
    m = inpoly(np.asarray(xy, float), ring_edges(rings))
    return m if inside else ~m


def mean_edge_length(mesh, lonlat=None):
    """Mean length (metres) of the edges at each node; lonlat: node longitude/latitude for geographic meshes."""
    E = mesh.edges
    p = mesh.xy if lonlat is None else lonlat
    if lonlat is not None or mesh.geographic:
        lat = np.radians(0.5 * (p[E[:, 0], 1] + p[E[:, 1], 1]))
        dx = (p[E[:, 1], 0] - p[E[:, 0], 0]) * 111_195.0 * np.cos(lat)
        dy = (p[E[:, 1], 1] - p[E[:, 0], 1]) * 111_195.0
        L = np.hypot(dx, dy)
    else:
        L = np.hypot(*(p[E[:, 1]] - p[E[:, 0]]).T)
    s = np.bincount(E[:, 0], L, mesh.n_nodes) + np.bincount(E[:, 1], L, mesh.n_nodes)
    c = np.bincount(E[:, 0], None, mesh.n_nodes) + np.bincount(E[:, 1], None, mesh.n_nodes)
    return s / np.maximum(c, 1)


def calc_tau0(mesh, lonlat=None, depth_cut=10.0, distance_km=2.0, default=0.03):
    """OceanMesh2D Calc_tau0 (opt = -3): 0.03 where the mean distance to neighbouring nodes is at most
    `distance_km`; beyond it 0.02 in water up to `depth_cut` m deep and 0.005 deeper.  Needs depths."""
    d = mesh.depth
    if d is None:
        raise ValueError("tau0 needs the mesh's depths (interpolate bathymetry first)")
    md = mean_edge_length(mesh, lonlat) / 1000.0
    t = np.full(mesh.n_nodes, float(default))
    far = md > distance_km
    t[far & (d <= depth_cut)] = 0.02
    t[far & (d > depth_cut)] = 0.005
    return t


# ----------------------------------------------------------------------------- land cover
@dataclass
class LandCoverTable:
    name: str
    classes: np.ndarray        # int
    mannings: np.ndarray
    canopy: np.ndarray
    z0: np.ndarray
    labels: list
    default: tuple             # (mannings, canopy, z0)

    def lut(self, column):
        """Array indexed by class: the column's value, NaN for classes not listed."""
        v = {"mannings": self.mannings, "canopy": self.canopy, "z0": self.z0}[column]
        out = np.full(int(self.classes.max()) + 2 if len(self.classes) else 2, np.nan)
        out[self.classes] = v
        return out


BUILTIN_TABLES = {"nlcd": "nlcd.txt", "ccap": "ccap.txt", "esa_worldcover": "esa_worldcover.txt"}


def read_table(which):
    """A land-cover table: 'nlcd', 'ccap', 'esa_worldcover', or the path of a text file with columns
    class, Manning's n, canopy (0/1), z0 (m), name; a row starting with 'default' gives the values used
    where the class is not listed or there is no data."""
    p = Path(__file__).parent / "landcover" / BUILTIN_TABLES[which] if which in BUILTIN_TABLES else Path(which).expanduser()
    cls, n, c, z, lab = [], [], [], [], []
    default = (np.nan, np.nan, np.nan)
    for line in p.read_text().splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        tok = line.replace(",", " ").split()
        if len(tok) < 4:
            raise ValueError(f"{p.name}: each row needs class, Manning's n, canopy and z0: {line!r}")
        vals = tuple(float(t) for t in tok[1:4])
        if tok[0].lower() == "default":
            default = vals
            continue
        cls.append(int(float(tok[0]))); n.append(vals[0]); c.append(vals[1]); z.append(vals[2])
        lab.append(" ".join(tok[4:]))
    if not cls:
        raise ValueError(f"{p}: no classes in the table")
    return LandCoverTable(p.stem, np.asarray(cls, int), np.asarray(n), np.asarray(c), np.asarray(z), lab, default)


def table_rows(T):
    """A table as plain rows for the viewer: [{class, name, mannings, canopy, z0}], and the default row."""
    rows = [{"class": int(c), "name": lab, "mannings": float(n), "canopy": float(cp), "z0": float(z)}
            for c, lab, n, cp, z in zip(T.classes, T.labels, T.mannings, T.canopy, T.z0)]
    d = T.default
    return rows, {"mannings": float(d[0]), "canopy": float(d[1]), "z0": float(d[2])}


def table_from_rows(rows, default=None, name="edited"):
    """A LandCoverTable from rows as table_rows gives them (edited in the viewer).  Classes must be whole numbers
    without repeats and the values finite."""
    cls, n, c, z, lab = [], [], [], [], []
    for r in rows:
        try:
            k = int(float(r["class"]))
            vals = [float(r[key]) for key in ("mannings", "canopy", "z0")]
        except (KeyError, TypeError, ValueError):
            raise ValueError(f"each row needs a class and numbers for Manning's n, canopy and z0: {r!r}")
        if not all(np.isfinite(vals)):
            raise ValueError(f"class {k}: values must be numbers")
        if k < 0 or k in cls:
            raise ValueError(f"class {k} is negative or listed twice")
        cls.append(k); n.append(vals[0]); c.append(vals[1]); z.append(vals[2]); lab.append(str(r.get("name") or ""))
    if not cls:
        raise ValueError("the table has no classes")
    d = (np.nan, np.nan, np.nan)
    if default:
        d = tuple(float(default[k]) for k in ("mannings", "canopy", "z0"))
    return LandCoverTable(name, np.asarray(cls, int), np.asarray(n), np.asarray(c), np.asarray(z), lab, d)


def write_table(path, T, source=None, overwrite=False):
    """Write a land-cover table in the text form read_table reads."""
    p = Path(path).expanduser()
    if p.exists() and not overwrite:
        raise FileExistsError(f"{p} exists; tick overwrite to replace it")
    lines = [f"# {T.name} land-cover lookup table for OceanMeshStudio" + (f" (edited from {source})" if source else ""),
             "# columns: class  mannings_n  canopy  z0_m  name",
             "# default: the row used for classes not listed and for no data"]
    if all(np.isfinite(T.default)):
        lines.append("default  %.6g  %.6g  %.6g  (classes not listed)" % tuple(T.default))
    for k, n, c, z, lab in zip(T.classes, T.mannings, T.canopy, T.z0, T.labels):
        lines.append(f"{int(k)}  {n:.6g}  {c:.6g}  {z:.6g}  {lab}".rstrip())
    p.write_text("\n".join(lines) + "\n")
    return p


def _window(raster, lonlat, margin_m):
    """Rows and columns of the raster that cover the nodes plus a margin, and the node positions in pixels."""
    xy = raster.crs.from_lonlat(lonlat[:, 0], lonlat[:, 1])
    c, r = raster.colrow(xy[:, 0], xy[:, 1])
    if raster.crs.kind == "geographic":
        lat = float(np.clip(np.nanmean(lonlat[:, 1]), -85, 85))
        px_m = (abs(raster.dx) * 111_195.0 * math.cos(math.radians(lat)), abs(raster.dy) * 111_195.0)
    else:
        u = raster.crs.unit or 1.0
        px_m = (abs(raster.dx) * u, abs(raster.dy) * u)
    mc, mr = margin_m / px_m[0], margin_m / px_m[1]
    c0 = int(max(0, math.floor(np.nanmin(c) - mc))); c1 = int(min(raster.width, math.ceil(np.nanmax(c) + mc) + 1))
    r0 = int(max(0, math.floor(np.nanmin(r) - mr))); r1 = int(min(raster.height, math.ceil(np.nanmax(r) + mr) + 1))
    return (r0, r1, c0, c1), (c - c0, r - r0), px_m


def _read_classes(raster, win, step):
    r0, r1, c0, c1 = win
    if r1 <= r0 or c1 <= c0:
        return np.zeros((0, 0), np.int64)
    a = raster.read(r0, r1, c0, c1, 1 if step == 1 else 1)
    a = np.where(np.isfinite(a), a, -1).astype(np.int64)
    return a


def landcover_values(mesh, lonlat, raster, table, column, max_cells=60_000_000):
    """Manning's n ('mannings') or the canopy coefficient ('canopy') at each node from a land-cover raster:
    the mean of the table's values over the pixels within half the node's mean edge length (OceanMesh2D's cell
    averaging), the nearest pixel where that holds none; the table's default where there is no data."""
    lut = table.lut(column)
    dflt = table.default[{"mannings": 0, "canopy": 1, "z0": 2}[column]]
    rad = 0.5 * mean_edge_length(mesh, lonlat)
    # the window reaches as far as the widest average, so nodes at the edge of the mesh see all their pixels
    win, (pc, pr), px_m = _window(raster, lonlat, float(np.nanmax(rad)) if len(rad) else 0.0)
    out = np.full(mesh.n_nodes, dflt, float)
    r0, r1, c0, c1 = win
    if (r1 - r0) * (c1 - c0) > max_cells:
        raise ValueError(f"the land cover under the mesh is {(r1 - r0) * (c1 - c0):,} pixels; cut it to the region first")
    cls = _read_classes(raster, win, 1)
    if cls.size == 0:
        return out, 0
    _stop_check()
    val = np.where((cls >= 0) & (cls < len(lut)), lut[np.clip(cls, 0, len(lut) - 1)], np.nan)
    val = np.where((cls >= 0) & ~np.isfinite(val), dflt, val)       # a class the table does not list: its default
    ok = np.isfinite(val)
    S = np.zeros((val.shape[0] + 1, val.shape[1] + 1)); S[1:, 1:] = np.cumsum(np.cumsum(np.where(ok, val, 0.0), 0), 1)
    N = np.zeros_like(S); N[1:, 1:] = np.cumsum(np.cumsum(ok, 0), 1)
    hc = np.maximum(0, np.floor(rad / px_m[0])).astype(int)
    hr = np.maximum(0, np.floor(rad / px_m[1])).astype(int)
    ci, ri = np.rint(pc).astype(int), np.rint(pr).astype(int)
    inside = (ci >= 0) & (ri >= 0) & (ci < cls.shape[1]) & (ri < cls.shape[0])
    a0, a1 = np.clip(ri - hr, 0, cls.shape[0]), np.clip(ri + hr + 1, 0, cls.shape[0])
    b0, b1 = np.clip(ci - hc, 0, cls.shape[1]), np.clip(ci + hc + 1, 0, cls.shape[1])
    tot = S[a1, b1] - S[a0, b1] - S[a1, b0] + S[a0, b0]
    cnt = N[a1, b1] - N[a0, b1] - N[a1, b0] + N[a0, b0]
    good = inside & (cnt > 0)
    out[good] = tot[good] / cnt[good]
    return out, int(good.sum())


def _sector_kernels(px_m, radius=10_000.0, sigma_km=6.0):
    """The 12 upwind-sector kernels of ADCIRCModules' directional wind reduction (Z. Cobell): Gaussian weights
    exp(-d^2 / (2 sigma^2)) / (sigma sqrt(2 pi)) with d in km, sigma 6 km, within 10 km; sector k holds the
    pixels in the direction 180 + 30 k degrees (counter-clockwise from east) from the node, +-15 degrees, so
    sector 0 (wind blowing to the east) looks west.  As in ADCIRCModules, the node's own pixel adds its weight
    to every sector's total but nothing to the sum of roughness (returned as the centre weight)."""
    nc, nr = int(math.ceil(radius / px_m[0])), int(math.ceil(radius / px_m[1]))
    X, Y = np.meshgrid(np.arange(-nc, nc + 1) * px_m[0], -np.arange(-nr, nr + 1) * px_m[1])   # rows go south
    d = np.hypot(X, Y)
    w = np.exp(-(d / 1000.0) ** 2 / (2 * sigma_km ** 2)) / (sigma_km * math.sqrt(2 * math.pi))
    w[d > radius] = 0.0
    ang = np.arctan2(Y, X)
    sector = np.mod(np.rint((ang - math.pi) / (math.pi / 6)).astype(int), 12)
    K = np.zeros((12,) + w.shape)
    for k in range(12):
        K[k] = np.where(sector == k, w, 0.0)
    K[:, nr, nc] = 0.0
    return K, float(w[nr, nc])


def directional_roughness(mesh, lonlat, raster, table, work_res=90.0, tile=1500, progress=None, max_pixels=40_000_000):
    """surface_directional_effective_roughness_length at each node (n, 12) from a land-cover raster, by the
    ADCIRCModules algorithm, computed as 12 convolutions of the roughness grid with the sector kernels
    (FFT), on the raster coarsened by block averaging to about `work_res` metres, in tiles."""
    from scipy.signal import fftconvolve
    say = progress or (lambda m: None)
    lut = table.lut("z0")
    win, (pc, pr), px_m = _window(raster, lonlat, 10_000.0)
    r0, r1, c0, c1 = win
    out = np.zeros((mesh.n_nodes, 12))
    if r1 <= r0 or c1 <= c0:
        return out, 0
    f = max(1, int(round(work_res / max(px_m))))           # block size in pixels
    wpx = (px_m[0] * f, px_m[1] * f)
    K, w0 = _sector_kernels(wpx)
    hr, hc = (K.shape[1] - 1) // 2, (K.shape[2] - 1) // 2
    # a tile and its halo are read at full resolution: keep that within max_pixels native pixels
    tile = int(max(64, min(tile, math.isqrt(int(max_pixels)) // f - 2 * max(hr, hc))))
    # node positions on the coarse grid
    gc, gr = pc / f, pr / f
    nrows, ncols = int(math.ceil((r1 - r0) / f)), int(math.ceil((c1 - c0) / f))
    done = 0
    for tr in range(0, nrows, tile):
        for tc in range(0, ncols, tile):
            sel = np.flatnonzero((gr >= tr - 0.5) & (gr < tr + tile - 0.5) & (gc >= tc - 0.5) & (gc < tc + tile - 0.5))
            if not len(sel):
                continue
            _stop_check()
            # the tile plus a 10 km halo, read at full resolution, then averaged into f x f blocks
            a0, a1 = max(0, tr - hr), min(nrows, tr + tile + hr)
            b0, b1 = max(0, tc - hc), min(ncols, tc + tile + hc)
            cls = _read_classes(raster, (r0 + a0 * f, min(r1, r0 + a1 * f), c0 + b0 * f, min(c1, c0 + b1 * f)), 1)
            z = np.where((cls >= 0) & (cls < len(lut)), lut[np.clip(cls, 0, len(lut) - 1)], np.nan)
            H, W = (a1 - a0), (b1 - b0)
            zp = np.full((H * f, W * f), np.nan); zp[:z.shape[0], :z.shape[1]] = z
            ok = np.isfinite(zp)
            zs = np.where(ok, zp, 0.0).reshape(H, f, W, f).sum(axis=(1, 3))
            cnt = ok.reshape(H, f, W, f).sum(axis=(1, 3)).astype(float)
            frac = cnt / (f * f)                                 # share of the block with a listed class
            zm = np.divide(zs, cnt, out=np.zeros_like(zs), where=cnt > 0)
            ri = np.clip(np.rint(gr[sel]).astype(int) - a0, 0, H - 1)
            ci = np.clip(np.rint(gc[sel]).astype(int) - b0, 0, W - 1)
            say(f"directional roughness: tile {tr // tile + 1},{tc // tile + 1} ({len(sel):,} nodes)")
            for k in range(12):
                Kk = K[k][::-1, ::-1]                       # convolution flips the kernel; this is a correlation
                V = fftconvolve(zm * frac, Kk, mode="same")
                Wt = fftconvolve(frac, Kk, mode="same")
                v, w = V[ri, ci], Wt[ri, ci] + w0 * frac[ri, ci]
                out[sel, k] = np.where(w > 1e-12, v / np.maximum(w, 1e-300), 0.0)
            done += len(sel)
    return np.clip(out, 0.0, None), done


# ----------------------------------------------------------------------------- fort.13
def write_fort13(path, mesh, names=None, defaults=None, meta=None, title=None, overwrite=False, fmt="%.6g"):
    """Write fort.13: for each attribute its units, values per node and default, then every node whose values
    differ from the default.  `defaults` overrides the default of an attribute (otherwise the most common
    value is used, so the file stays small)."""
    p = Path(path).expanduser()
    if p.exists() and not overwrite:
        raise FileExistsError(f"{p} exists; tick overwrite to replace it")
    names = list(names) if names else present(mesh)
    defaults = dict(defaults or {})
    blocks, heads = [], []
    for nm in names:
        a = attribute_info(nm, meta)
        v = get(mesh, nm, meta)
        if v is None:
            raise ValueError(f"the mesh has no values for {nm}")
        if nm in defaults:
            d = np.asarray(defaults[nm], float).reshape(-1)
            d = d if len(d) == a.n else np.repeat(d[:1], a.n)
        else:
            u, c = np.unique(np.round(v, 12), axis=0, return_counts=True)
            d = u[int(np.argmax(c))]
        diff = np.flatnonzero(np.any(np.abs(v - d) > 1e-12 * np.maximum(1.0, np.abs(d)), axis=1))
        heads.append(f"{nm}\n{a.units}\n{a.n}\n" + " ".join(fmt % x for x in d))
        rows = np.column_stack([diff + 1, v[diff]])
        body = "\n".join(f"{int(r[0])} " + " ".join(fmt % x for x in r[1:]) for r in rows)
        blocks.append(f"{nm}\n{len(diff)}\n" + body + ("\n" if len(diff) else ""))
    text = f"{title or mesh.title or 'OceanMeshStudio'}\n{mesh.n_nodes}\n{len(names)}\n" + "\n".join(heads) + "\n" + "".join(blocks)
    p.write_text(text)
    return p


def read_fort13(path, mesh):
    """Read fort.13 onto a mesh with the same nodes.  Returns {name: Attribute} for every attribute read
    (units and defaults as in the file)."""
    tok = Path(path).expanduser().read_text().split("\n")
    lines = [l.strip() for l in tok]
    i = 1
    nn = int(lines[i].split()[0]); i += 1
    if nn != mesh.n_nodes:
        raise ValueError(f"the fort.13 is for {nn:,} nodes; the mesh has {mesh.n_nodes:,}")
    na = int(lines[i].split()[0]); i += 1
    meta = {}
    for _ in range(na):
        while not lines[i]:
            i += 1
        nm = lines[i].split()[0]; units = lines[i + 1]; n = int(lines[i + 2].split()[0])
        d = tuple(float(x) for x in lines[i + 3].split()[:n])
        base = ATTRIBUTES.get(nm)
        meta[nm] = Attribute(units, n, d, base.label if base else nm.replace("_", " "), base.note if base else "")
        i += 4
    for _ in range(na):
        while not lines[i]:
            i += 1
        nm = lines[i].split()[0]; cnt = int(lines[i + 1].split()[0]); i += 2
        a = meta[nm]
        v = np.tile(np.asarray(a.default, float), (mesh.n_nodes, 1))
        if cnt:
            rows = np.array([l.split()[:a.n + 1] for l in lines[i:i + cnt]], float)
            v[rows[:, 0].astype(int) - 1] = rows[:, 1:]
        i += cnt
        set_values(mesh, nm, v, meta)
    return meta
