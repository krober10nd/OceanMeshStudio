"""Geospatial data for meshing: line data (shorelines, channels, boundaries) and gridded elevation models.

Readers (numpy and scipy only):
  lines   ESRI shapefile (.shp with .prj), GeoJSON, KML, WKT text, and OceanMesh2D-style text (x y rows,
          parts separated by NaN or blank lines)
  grids   GeoTIFF / BigTIFF (built-in reader; rasterio is used automatically if installed and needed),
          ESRI ASCII grid (.asc with .prj), NetCDF-3 (scipy) with longitude/latitude or x/y axes

Every layer's coordinate reference system is detected (EPSG codes, .prj / WKT definitions, GeoTIFF keys,
GeoJSON crs members) and the data are reprojected to longitude/latitude, so they line up with a mesh in
geographic or UTM coordinates.  A layer that carries no coordinate system is checked against the ranges of
longitude and latitude, and the assumption made is reported in `layer.notes`.

`grid_data` interpolates an elevation model onto mesh nodes, either bilinearly or by the cell-averaging method
of OceanMesh2D's GridData (msh.interp), which averages every grid cell inside a box around each node sized by
the elements around it.

This module is meant to grow into OceanMesh2D's geodata / edgefx / meshgen chain (shoreline and domain
classification, mesh size functions, mesh generation); `GeoData` already groups a shoreline and elevation
models for that purpose.

Author: Keith Roberts.
"""
from __future__ import annotations

import json
import math
import os
import re
import struct
import time
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import parallel as par
from . import cancel
from . import progress

from .crs import CRS, lonlat_to_merc, merc_to_lonlat
from .cancel import check as _stop_check
from .mesh import across

VERTICAL_DATUMS = {5703: "NAVD88", 5714: "mean sea level", 5702: "NGVD29", 5866: "MLLW", 5869: "MHHW", 5798: "EGM96",
                   3855: "EGM2008", 5773: "EGM96", 6360: "NAVD88 (US survey feet)", 8228: "NAVD88 (feet)",
                   5711: "AHD (Australian Height Datum)", 9458: "AVWS (Australian Vertical Working Surface)"}


# ----------------------------------------------------------------------------- coordinate system decisions
def _decide_crs(declared, coords, override, notes, source):
    """Pick the CRS: an override beats a declared one; with neither, coordinates within the ranges of
    longitude and latitude are taken as geographic."""
    if override is not None:
        c = override if isinstance(override, CRS) else CRS.parse(override)
        notes.append(f"coordinate system set by you: {c.label}")
        return c
    if declared is not None:
        notes.append(f"coordinate system detected from {source}: {declared.label}")
        return declared
    if len(coords) and np.all(np.abs(coords[:, 0]) <= 360) and np.all(np.abs(coords[:, 1]) <= 90):
        notes.append("no coordinate system in the file; the coordinates look like longitude/latitude, so WGS84 is assumed")
        return CRS.geographic()
    raise ValueError("the file has no coordinate system and its coordinates are not longitude/latitude; "
                     "state it (e.g. EPSG:26918, 'utm 18N' or a .prj file)")


def _prj_for(path):
    p = Path(path).with_suffix(".prj")
    if p.exists():
        return CRS.from_wkt(p.read_text(errors="replace"))
    return None


# ----------------------------------------------------------------------------- line data
@dataclass
class LineLayer:
    name: str
    path: str
    crs: CRS
    parts: list                 # (k, 2) arrays of longitude, latitude
    closed: list                # True for polygon rings
    notes: list = field(default_factory=list)
    kind: str = "lines"
    records: list | None = None # attributes of each feature (shapefile .dbf record, GeoJSON properties)
    rec_of: list | None = None  # the feature (index into records) each part belongs to
    fields: list | None = None  # the .dbf field definitions read: (name, type, size, decimals)

    @property
    def n_vertices(self):
        return int(sum(len(p) for p in self.parts))

    @property
    def bbox(self):
        a = np.vstack(self.parts) if self.parts else np.zeros((0, 2))
        return [float(a[:, 0].min()), float(a[:, 1].min()), float(a[:, 0].max()), float(a[:, 1].max())] if len(a) else None

    def nan_delimited(self):
        """OceanMesh2D style: one (n, 2) array with NaN rows between parts."""
        out = []
        for p in self.parts:
            out += [p, np.full((1, 2), np.nan)]
        return np.vstack(out) if out else np.zeros((0, 2))

    def segments(self):
        """(m, 2, 2) line segments in longitude/latitude (rings closed)."""
        segs = []
        for p, c in zip(self.parts, self.closed):
            q = np.vstack([p, p[:1]]) if c and len(p) > 2 else p
            if len(q) > 1:
                segs.append(np.stack([q[:-1], q[1:]], axis=1))
        return np.vstack(segs) if segs else np.zeros((0, 2, 2))


def _finish_lines(name, path, parts_native, closed, declared, override, notes, source):
    allc = np.vstack(parts_native) if parts_native else np.zeros((0, 2))
    crs = _decide_crs(declared, allc, override, notes, source)
    parts = [crs.to_lonlat(p[:, 0], p[:, 1]) for p in parts_native]
    if crs.kind != "geographic":
        notes.append(f"reprojected from {crs.label} to longitude/latitude")
    if crs.datum and crs.datum.startswith("NAD83"):
        notes.append("NAD83 is treated as WGS84 (they differ by about 1 to 2 metres in the United States)")
    return LineLayer(name, str(path), crs, parts, closed, notes)


def read_shapefile(path, crs=None):
    path = Path(path)
    data = path.read_bytes()
    if len(data) < 100 or struct.unpack(">i", data[:4])[0] != 9994:
        raise ValueError(f"{path} is not a shapefile")
    shape_type = struct.unpack("<i", data[32:36])[0]
    parts, closed, rec_of = [], [], []
    pos = 100
    n = len(data)
    nrec = 0
    nrec_shapes = 0
    while pos + 8 <= n:
        nrec += 1
        if nrec % 5000 == 0:
            _stop_check()
        _, clen = struct.unpack(">ii", data[pos:pos + 8])
        rec = data[pos + 8:pos + 8 + 2 * clen]
        pos += 8 + 2 * clen
        if len(rec) < 4:
            continue
        nrec_shapes += 1
        rk = nrec_shapes - 1
        st = struct.unpack("<i", rec[:4])[0]
        if st == 0:
            continue
        n0 = len(parts)
        if st in (3, 5, 13, 15, 23, 25):
            nparts, npts = struct.unpack("<ii", rec[36:44])
            idx = np.frombuffer(rec[44:44 + 4 * nparts], "<i4")
            pts = np.frombuffer(rec[44 + 4 * nparts:44 + 4 * nparts + 16 * npts], "<f8").reshape(npts, 2)
            bounds = list(idx) + [npts]
            for a, b in zip(bounds[:-1], bounds[1:]):
                p = pts[a:b].copy()
                ring = st in (5, 15, 25)
                if ring and len(p) > 1 and np.allclose(p[0], p[-1]):
                    p = p[:-1]
                parts.append(p); closed.append(ring)
        elif st in (1, 11, 21):
            parts.append(np.frombuffer(rec[4:20], "<f8").reshape(1, 2).copy()); closed.append(False)
        elif st in (8, 18, 28):
            npts = struct.unpack("<i", rec[36:40])[0]
            for p in np.frombuffer(rec[40:40 + 16 * npts], "<f8").reshape(npts, 2):
                parts.append(p.reshape(1, 2).copy()); closed.append(False)
        rec_of += [rk] * (len(parts) - n0)
    notes = [f"{len(parts):,} parts read (shape type {shape_type})"]
    L = _finish_lines(path.stem, path, parts, closed, _prj_for(path), crs, notes, "the .prj file")
    try:
        fields, records = read_dbf(path.with_suffix(".dbf"))
    except (OSError, ValueError, struct.error):
        fields, records = None, None
    if records is not None and len(records) == nrec_shapes and rec_of:
        L.fields, L.records, L.rec_of = fields, records, rec_of
    return L


def read_dbf(path):
    """A dBASE III attribute table: ([(name, type, size, decimals)], [record dicts]).  Types C (text), N and F
    (numbers: int without decimals), L (True/False/None) and D (YYYYMMDD text); deleted records are kept empty
    so that records stay in step with the shapes."""
    data = Path(path).read_bytes()
    n, hdr, rlen = struct.unpack("<IHH", data[4:12])
    fields, pos = [], 32
    while pos < hdr - 1 and data[pos] != 0x0D:
        name = data[pos:pos + 11].split(b"\0")[0].decode("latin-1").strip()
        typ, size, dec = chr(data[pos + 11]), data[pos + 16], data[pos + 17]
        fields.append((name, typ, int(size), int(dec)))
        pos += 32
    recs = []
    for k in range(n):
        r = data[hdr + k * rlen:hdr + (k + 1) * rlen]
        if len(r) < rlen:
            break
        out, o = {}, 1
        for name, typ, size, dec in fields:
            raw = r[o:o + size].decode("latin-1").strip()
            o += size
            if typ in "NF":
                try:
                    out[name] = None if raw in ("", "*" * len(raw)) else (int(float(raw)) if dec == 0 and "." not in raw and "e" not in raw.lower() else float(raw))
                except ValueError:
                    out[name] = None
            elif typ == "L":
                out[name] = True if raw[:1] in "YyTt" and raw else False if raw[:1] in "NnFf" and raw else None
            else:
                out[name] = raw
        recs.append(out)
    return fields, recs


def read_geojson(path, crs=None):
    path = Path(path)
    g = json.loads(path.read_text(errors="replace"))
    declared = None
    name = (g.get("crs") or {}).get("properties", {}).get("name") if isinstance(g, dict) else None
    if name:
        m = re.search(r"(\d{4,6})\s*$", name)
        if "CRS84" in name.upper():
            declared = CRS.geographic()
        elif m:
            declared = CRS.from_epsg(int(m.group(1)))
    parts, closed = [], []

    def geom(gm):
        if not gm:
            return
        t, c = gm.get("type"), gm.get("coordinates")
        if t == "LineString":
            parts.append(np.array(c, float)[:, :2]); closed.append(False)
        elif t == "MultiLineString":
            for l in c:
                parts.append(np.array(l, float)[:, :2]); closed.append(False)
        elif t == "Polygon":
            for r in c:
                a = np.array(r, float)[:, :2]
                parts.append(a[:-1] if len(a) > 1 and np.allclose(a[0], a[-1]) else a); closed.append(True)
        elif t == "MultiPolygon":
            for poly in c:
                geom({"type": "Polygon", "coordinates": poly})
        elif t == "GeometryCollection":
            for x in gm.get("geometries", []):
                geom(x)
        elif t in ("Point", "MultiPoint"):
            a = np.array(c, float).reshape(-1, len(c) if t == "Point" else len(c[0]))[:, :2]
            for p in a:
                parts.append(p.reshape(1, 2)); closed.append(False)
    records, rec_of = [], []
    feats = g.get("features", []) if g.get("type") == "FeatureCollection" else [g] if g.get("type") == "Feature" else None
    if feats is not None:
        for f in feats:
            n0 = len(parts)
            geom(f.get("geometry"))
            rec_of += [len(records)] * (len(parts) - n0)
            records.append(dict(f.get("properties") or {}))
    else:
        geom(g)
    # RFC 7946 GeoJSON is always longitude/latitude unless an older crs member says otherwise
    if declared is None:
        declared = CRS.geographic() if parts and np.all(np.abs(np.vstack(parts)) <= 360) else None
    L = _finish_lines(path.stem, path, parts, closed, declared, crs, [f"{len(parts):,} parts read"],
                      "the GeoJSON crs member" if name else "the GeoJSON standard (longitude/latitude)")
    if feats is not None and len(rec_of) == len(parts):
        L.records, L.rec_of = records, rec_of
    return L


def read_kml(path, crs=None):
    path = Path(path)
    root = ET.parse(path).getroot()
    parts, closed = [], []
    for el in root.iter():
        tag = el.tag.split("}")[-1]
        if tag in ("LineString", "LinearRing"):
            co = next((c for c in el.iter() if c.tag.split("}")[-1] == "coordinates"), None)
            if co is None or not co.text:
                continue
            pts = np.array([[float(v) for v in t.split(",")[:2]] for t in co.text.split()])
            ring = tag == "LinearRing"
            if ring and len(pts) > 1 and np.allclose(pts[0], pts[-1]):
                pts = pts[:-1]
            parts.append(pts); closed.append(ring)
    return _finish_lines(path.stem, path, parts, closed, CRS.geographic(), crs, [f"{len(parts):,} parts read"], "KML (always longitude/latitude)")


def read_wkt_lines(path, crs=None):
    path = Path(path)
    text = path.read_text(errors="replace")
    parts, closed = [], []
    polygon = "POLYGON" in text.upper()
    for grp in re.findall(r"\(([^()]+)\)", text):
        pts = np.array([[float(v) for v in pair.split()[:2]] for pair in grp.split(",") if pair.strip()])
        if len(pts):
            ring = polygon and len(pts) > 2 and np.allclose(pts[0], pts[-1])
            parts.append(pts[:-1] if ring else pts); closed.append(ring)
    return _finish_lines(path.stem, path, parts, closed, _prj_for(path), crs, [f"{len(parts):,} parts read"], "the .prj file")


def read_xy_text(path, crs=None):
    """x y (or x,y) rows; parts separated by NaN rows or blank lines (OceanMesh2D style)."""
    path = Path(path)
    parts, cur = [], []
    for line in path.read_text(errors="replace").splitlines():
        tok = line.replace(",", " ").split()
        if not tok or tok[0].lower() == "nan" or line.lstrip().startswith(("#", "%")):
            if cur:
                parts.append(np.array(cur)); cur = []
            continue
        try:
            cur.append([float(tok[0]), float(tok[1])])
        except (ValueError, IndexError):
            continue
    if cur:
        parts.append(np.array(cur))
    closed = [len(p) > 2 and np.allclose(p[0], p[-1]) for p in parts]
    parts = [p[:-1] if c else p for p, c in zip(parts, closed)]
    return _finish_lines(path.stem, path, parts, closed, _prj_for(path), crs, [f"{len(parts):,} parts read"], "the .prj file")


# ----------------------------------------------------------------------------- gridded elevation models
@dataclass
class RasterLayer:
    name: str
    path: str
    crs: CRS
    width: int
    height: int
    x0: float                     # x of the first pixel centre (native units)
    y0: float
    dx: float
    dy: float                     # usually negative (north up)
    reader: object                # reader(row0, row1, col0, col1, step) -> float32 array
    nodata: float | None = None
    zscale: float = 1.0           # vertical unit -> metres
    vertical: str = "unknown"
    notes: list = field(default_factory=list)
    kind: str = "raster"
    _preview: tuple | None = None
    _tiff: object = None                # tiff.TiffInfo of a GeoTIFF read by the built-in reader
    _fast: object = None                # path of its fast copy in the cache, when one is used

    def read(self, row0=0, row1=None, col0=0, col1=None, step=1):
        a = np.asarray(self.reader(row0, self.height if row1 is None else row1, col0,
                                   self.width if col1 is None else col1, step), np.float32)
        if self.nodata is not None:
            a = np.where(np.isclose(a, self.nodata, rtol=0, atol=abs(self.nodata) * 1e-6 + 1e-6), np.nan, a)
        a = np.where(np.abs(a) > 1e30, np.nan, a)
        return a * np.float32(self.zscale) if self.zscale != 1 else a

    def colrow(self, x, y):
        c, r = (np.asarray(x, float) - self.x0) / self.dx, (np.asarray(y) - self.y0) / self.dy
        if self.crs.kind == "geographic":                       # longitude goes round: look one turn away for places off the grid
            turn, lo, hi = 360.0 / abs(self.dx), -0.5, self.width - 0.5
            if (c < lo).any() or (c > hi).any():
                if self.width >= turn - 1.5:                    # a grid of the whole globe: no gap at its sides
                    c = np.where((c < lo) | (c > hi), np.clip((c - lo) % turn + lo, 0, self.width - 1), c)
                else:
                    c = np.where((c < lo) & (c + turn <= hi), c + turn, np.where((c > hi) & (c - turn >= lo), c - turn, c))
        return c, r

    def lonlat_bbox(self):
        c = np.linspace(-0.5, self.width - 0.5, 41)
        r = np.linspace(-0.5, self.height - 0.5, 41)
        cc = np.r_[c, c, np.full(41, c[0]), np.full(41, c[-1])]
        rr = np.r_[np.full(41, r[0]), np.full(41, r[-1]), r, r]
        ll = self.crs.to_lonlat(self.x0 + cc * self.dx, self.y0 + rr * self.dy)
        return [float(ll[:, 0].min()), float(ll[:, 1].min()), float(ll[:, 0].max()), float(ll[:, 1].max())]

    def preview(self, max_px=1600):
        step = max(1, math.ceil(max(self.width, self.height) / max_px))
        if self._preview is None or self._preview[1] != step:
            arr = _cached_preview(self, step)
            if arr is None:
                arr = self.read(0, self.height, 0, self.width, step)
                _store_preview(self, step, arr)
            self._preview = (arr, step)
        return self._preview

    def render_merc(self, max_px=2048):
        """Coloured, hill-shaded image of the grid resampled onto Web Mercator: (rgba uint8 (h, w, 4), merc bbox)."""
        arr, step = self.preview()
        lon0, lat0, lon1, lat1 = self.lonlat_bbox()
        m0 = lonlat_to_merc(np.array([lon0]), np.array([lat1]))[0]
        m1 = lonlat_to_merc(np.array([lon1]), np.array([lat0]))[0]
        span = m1 - m0
        W = int(max(2, min(max_px, round(max_px * span[0] / max(span)))))
        H = int(max(2, min(max_px, round(max_px * span[1] / max(span)))))
        mx = m0[0] + (np.arange(W) + 0.5) / W * span[0]
        my = m0[1] + (np.arange(H) + 0.5) / H * span[1]
        MX, MY = np.meshgrid(mx, my)
        ll = merc_to_lonlat(MX.ravel(), MY.ravel())
        xy = self.crs.from_lonlat(ll[:, 0], ll[:, 1])
        c, r = self.colrow(xy[:, 0], xy[:, 1])
        ci, ri = np.rint(c / step).astype(np.int64), np.rint(r / step).astype(np.int64)
        inside = (ci >= 0) & (ri >= 0) & (ci < arr.shape[1]) & (ri < arr.shape[0])
        z = np.full(W * H, np.nan, np.float32)
        z[inside] = arr[ri[inside], ci[inside]]
        z = z.reshape(H, W)
        rgba = topo_colours(z, hillshade(z, abs(span[0] / W), abs(span[1] / H)))
        return rgba, [float(m0[0]), float(m0[1]), float(m1[0]), float(m1[1])]


PREVIEW_CACHE_CELLS = 100_000_000                   # grids larger than this keep their preview on disk


def _preview_path(layer, step):
    import hashlib
    try:
        st = os.stat(layer.path)
    except OSError:
        return None
    key = hashlib.sha1(f"{os.path.abspath(layer.path)}|{st.st_size}|{st.st_mtime_ns}|{step}".encode()).hexdigest()[:20]
    base = Path(os.environ.get("OCEANMESHSTUDIO_CACHE") or Path.home() / ".cache" / "oceanmeshstudio")
    return base / "previews" / f"{Path(layer.path).stem}_{key}.npy"


def _cached_preview(layer, step):
    if layer.width * layer.height < PREVIEW_CACHE_CELLS:
        return None
    p = _preview_path(layer, step)
    try:
        return np.load(p) if p is not None and p.exists() else None
    except Exception:
        return None


def _store_preview(layer, step, arr):
    if layer.width * layer.height < PREVIEW_CACHE_CELLS:
        return
    p = _preview_path(layer, step)
    if p is None:
        return
    try:
        p.parent.mkdir(parents=True, exist_ok=True)
        np.save(p, np.asarray(arr, np.float32))
    except OSError:
        pass


def hillshade(z, dx, dy, azimuth=315.0, altitude=45.0):
    zz = np.where(np.isfinite(z), z, np.nanmean(z) if np.isfinite(z).any() else 0)
    gy, gx = np.gradient(zz)
    gx, gy = gx / max(np.nanstd(gx) * 3, 1e-9), gy / max(np.nanstd(gy) * 3, 1e-9)
    slope = np.arctan(np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    az, alt = math.radians(360 - azimuth + 90), math.radians(altitude)
    return np.clip(np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect), 0, 1)


def topo_colours(z, shade):
    """Water in blues (deeper is darker), land from green through tan to brown, with hill shading."""
    h, w = z.shape
    rgb = np.zeros((h, w, 3), np.float32)
    water = z < 0
    d = np.clip(np.log1p(np.where(water, -z, 0)) / math.log1p(60.0), 0, 1)
    rgb[water] = np.c_[0.62 - 0.55 * d[water], 0.80 - 0.50 * d[water], 0.95 - 0.40 * d[water]]
    e = np.clip(np.where(~water, z, 0) / 40.0, 0, 1)
    land = ~water
    rgb[land] = np.c_[0.45 + 0.35 * e[land], 0.65 - 0.10 * e[land], 0.38 - 0.10 * e[land]]
    rgb *= (0.55 + 0.45 * shade)[:, :, None]
    out = np.zeros((h, w, 4), np.uint8)
    out[:, :, :3] = np.clip(np.nan_to_num(rgb) * 255, 0, 255)
    out[:, :, 3] = np.where(np.isfinite(z), 255, 0)
    return out


FAST_COPY_OFFER_BYTES = 1 << 30      # offer a fast copy for slow (LZW, uncompressed) files larger than this


def _cache_dir():
    return Path(os.environ.get("OCEANMESHSTUDIO_CACHE") or Path.home() / ".cache" / "oceanmeshstudio")


def fast_copy_path(path):
    """Where the fast copy of `path` lives in the cache (keyed by path, size and modification time), or None."""
    import hashlib
    try:
        st = os.stat(path)
    except OSError:
        return None
    key = hashlib.sha1(f"{os.path.abspath(path)}|{st.st_size}|{st.st_mtime_ns}".encode()).hexdigest()[:20]
    return _cache_dir() / "fastcopy" / f"{Path(path).stem}_{key}.tif"


def fast_copy_estimate(layer):
    """(bytes the copy will take, bytes free in the cache folder) - an estimate: Deflate with the floating-point
    predictor keeps elevation models at about 60 % of their decoded size, and the overviews add a third of that."""
    import shutil
    need = int(layer.width * layer.height * 4 * 0.6 * 1.34)
    d = _cache_dir()
    try:
        d.mkdir(parents=True, exist_ok=True)
        free = shutil.disk_usage(d).free
    except OSError:
        free = None
    return need, free


def fast_copy_offer(layer):
    """Why a fast copy would help this layer (text), or '' when it would not."""
    info = getattr(layer, "_tiff", None)
    if info is None or getattr(layer, "_fast", None) is not None:
        return ""
    from . import tiff
    if info.compression not in (1, 5, 32773):
        return ""
    if info.compression == 5 and tiff._imagecodecs is not None:
        return ""
    try:
        size = os.path.getsize(layer.path)
    except OSError:
        return ""
    if size < FAST_COPY_OFFER_BYTES:
        return ""
    kind = {1: "uncompressed", 5: "LZW-compressed", 32773: "PackBits-compressed"}[info.compression]
    return (f"{Path(layer.path).name} is a large {kind} file ({size / 1e9:.1f} GB): reading it at full resolution "
            "is slow. A fast copy, made once in the cache, makes every later read many times faster.")


def _use_tiff(layer, info, label):
    from . import tiff
    layer.reader = lambda r0, r1, c0, c1, s: tiff.read_window(info, r0, r1, c0, c1, s, label=label)


def fast_copy(layer, band_rows=512):
    """Write the layer's GeoTIFF once into the cache as Deflate tiles with overviews (tiff.TiledWriter), then read
    the layer from the copy.  Values are copied exactly (no-data included); overviews are block means.  Returns
    the copy's path.  Stops cleanly (the partial copy is removed) at the Stop button."""
    from . import progress, tiff
    info = getattr(layer, "_tiff", None)
    if info is None:
        raise ValueError("a fast copy can only be made of a GeoTIFF layer")
    dest = fast_copy_path(layer.path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".partial")
    geo = {k: info.tags[k] for k in tiff.GEO_TAGS if k in info.tags}
    nodata = layer.nodata
    nb = -(-info.height // band_rows)
    progress.stage(f"Making a fast copy of {Path(layer.path).name}: {nb:,} bands of {band_rows} rows", nb)
    W = tiff.TiledWriter(tmp, info.width, info.height, geo, nodata=nodata, tile=band_rows)
    try:
        for b in range(nb):
            cancel.check()
            r0 = b * band_rows
            W.write_band(tiff.read_window(info, r0, min(info.height, r0 + band_rows), overviews=False, report=False))
            progress.advance()
        W.close()
    except BaseException:
        try:
            W.fh.close()
            W.ex.shutdown(wait=False)
            os.remove(tmp)
        except OSError:
            pass
        raise
    os.replace(tmp, dest)
    _attach_fast(layer, dest)
    return dest


def _attach_fast(layer, dest):
    from . import tiff
    ci = tiff.read_info(dest)
    layer._fast = str(dest)
    _use_tiff(layer, ci, f"Reading {Path(layer.path).name} (fast copy)")
    note = f"read from its fast copy in the cache ({Path(dest).name})"
    if note not in layer.notes:
        layer.notes.append(note)


def read_geotiff(path, crs=None):
    from . import tiff
    path = Path(path)
    notes = []
    try:
        info = tiff.read_info(path)
        (x0, y0, dx, dy), keys, ascii_params, nodata = tiff.georef(info)
        declared = None
        try:
            declared = CRS.from_geokeys(keys, ascii_params) if keys else _prj_for(path)
        except ValueError as exc:
            if crs is None:
                raise
            notes.append(str(exc))
        label = f"Reading {path.name}"
        reader = lambda r0, r1, c0, c1, s: tiff.read_window(info, r0, r1, c0, c1, s, label=label)
        reader(0, 1, 0, 1, 1)                           # fail now on an unsupported compression
        w, h = info.width, info.height
        notes.append(f"{w:,} x {h:,} cells, {tiff.COMPRESSION.get(info.compression, info.compression)} compression"
                     + (", tiled" if info.tiled else "") + (", BigTIFF" if info.big else ""))
        if info.levels:
            fs = ", ".join(f"{f:.0f}" for f in tiff.level_factors(info))
            notes.append(f"overviews ({info.source}): 1/{fs.replace(', ', ', 1/')} resolution, used for previews")
        if info.compression == 5:
            notes.append(f"LZW decoded by the {tiff.lzw_decoder_name()} decoder")
        own = info
    except ValueError as exc:
        own = None
        try:
            import rasterio
        except ImportError:
            raise exc
        ds = rasterio.open(path)
        t = ds.transform
        x0, y0, dx, dy = t.c + 0.5 * t.a, t.f + 0.5 * t.e, t.a, t.e
        declared = CRS.parse(ds.crs.to_wkt()) if ds.crs else None
        nodata, keys, w, h = ds.nodata, {}, ds.width, ds.height
        from rasterio.windows import Window
        reader = lambda r0, r1, c0, c1, s: ds.read(1, window=Window(c0, r0, c1 - c0, r1 - r0),
                                                    out_shape=((r1 - r0 + s - 1) // s, (c1 - c0 + s - 1) // s))
        notes.append(f"read with rasterio ({exc})")
    c = _decide_crs(declared, np.array([[x0, y0]]), crs, notes, "the GeoTIFF keys")
    zunit = {9001: 1.0, 9002: 0.3048, 9003: 1200.0 / 3937.0}.get(keys.get(4099, 9001), 1.0)
    vert = VERTICAL_DATUMS.get(keys.get(4096), keys.get(4097, "not stated") if isinstance(keys.get(4097), str) else
                               (f"EPSG:{keys.get(4096)}" if keys.get(4096) else "not stated"))
    notes.append(f"vertical datum: {vert}" + ("" if zunit == 1 else " (values converted from feet to metres)"))
    if c.kind != "geographic":
        notes.append(f"positions are converted from {c.label} to longitude/latitude when used")
    layer = RasterLayer(path.stem, str(path), c, w, h, x0, y0, dx, dy, reader, nodata, zunit, vert, notes)
    if own is not None:
        layer._tiff = own
        fc = fast_copy_path(path)
        if fc is not None and fc.exists():
            try:
                _attach_fast(layer, fc)
            except (OSError, ValueError):
                pass
    return layer


def read_ascii_grid(path, crs=None):
    path = Path(path)
    head, lines = {}, path.read_text(errors="replace").splitlines()
    i = 0
    while i < len(lines) and lines[i].split() and lines[i].split()[0].replace("_", "").isalpha():
        k, v = lines[i].split()[:2]
        head[k.lower()] = float(v)
        i += 1
    w, h, cs = int(head["ncols"]), int(head["nrows"]), head["cellsize"]
    x0 = head["xllcenter"] if "xllcenter" in head else head["xllcorner"] + cs / 2
    yb = head["yllcenter"] if "yllcenter" in head else head["yllcorner"] + cs / 2
    data = np.array(" ".join(lines[i:]).split(), np.float32).reshape(h, w)
    notes = [f"{w:,} x {h:,} cells"]
    c = _decide_crs(_prj_for(path), np.array([[x0, yb]]), crs, notes, "the .prj file")
    reader = lambda r0, r1, c0, c1, s: data[r0:r1:s, c0:c1:s]
    return RasterLayer(path.stem, str(path), c, w, h, x0, yb + (h - 1) * cs, cs, -cs, reader,
                       head.get("nodata_value"), 1.0, "not stated", notes)


def read_netcdf4_grid(path, crs=None):
    """A netCDF-4 (HDF5) grid such as SRTM15+ or GEBCO, read window by window: only the chunks a request
    touches are decompressed, so global grids open at once."""
    from . import h5lite
    path = Path(path)
    f, ds, xs, ys, (xn, yn, zn) = h5lite.open_grid(path)
    if len(ds.shape) != 2:
        raise ValueError(f"{path.name}: {zn} is not two-dimensional")
    H, W = ds.shape
    transpose = (H, W) == (len(xs), len(ys)) and H != W
    if transpose:
        raise ValueError(f"{path.name}: the grid is stored (x, y); only (y, x) grids are read")
    if (len(ys), len(xs)) != (H, W):
        raise ValueError(f"{path.name}: {zn} is {H} x {W} but the axes have {len(ys)} and {len(xs)} values")
    flip = len(ys) > 1 and ys[1] > ys[0]               # stored south first: read rows from the end
    a = ds.attrs
    def num(k):
        v = a.get(k)
        try:
            return float(np.asarray(v).ravel()[0]) if v is not None else None
        except Exception:
            return None
    fill = num("_FillValue")
    if fill is None:
        fill = num("missing_value")
    scale, offset = num("scale_factor"), num("add_offset")

    def reader(r0, r1, c0, c1, step):
        if flip:                                       # rows r0..r1 (north first) are stored rows H-r1..H-r0
            lo, hi = H - r1, H - r0
            first = H - 1 - r0                         # the stored row of r0; keep its stride phase
            n = len(range(r0, r1, step))
            if n == 0:
                return np.zeros((0, len(range(c0, c1, step))), np.float32)
            last = first - (n - 1) * step
            z = ds.read([(last, first + 1), (c0, c1)], (step, step))[::-1]
        else:
            z = ds.read([(r0, r1), (c0, c1)], (step, step))
        z = np.asarray(z, np.float32)
        if fill is not None:
            z = np.where(z == np.float32(fill), np.nan, z)
        if scale is not None and scale != 1:
            z = z * np.float32(scale)
        if offset:
            z = z + np.float32(offset)
        return z
    ysn = ys[::-1] if flip else ys
    dx = float((xs[-1] - xs[0]) / (len(xs) - 1)) if len(xs) > 1 else 1.0
    dy = float((ysn[-1] - ysn[0]) / (len(ysn) - 1)) if len(ysn) > 1 else -1.0
    filt = {1: "deflate", 2: "shuffle", 3: "checksum"}
    notes = [f"{W:,} x {H:,} cells" + (f" ({W * H / 1e6:,.0f} million)" if W * H >= 5e6 else "") + ", netCDF-4"
             + (f", {ds.chunk[0]} x {ds.chunk[1]} chunks" if getattr(ds, "chunk", None) else "")
             + (" " + "+".join(filt.get(fid, str(fid)) for fid, _ in ds.filters) if ds.filters else "")
             + "; read a window at a time"]
    declared = CRS.geographic() if xn.lower().startswith("lon") else None
    c = _decide_crs(declared, np.array([[xs[0], ysn[0]]]), crs, notes, "the axis names")
    vd = a.get("vertical_datum")
    L = RasterLayer(path.stem, str(path), c, W, H, float(xs[0]), float(ysn[0]), dx, dy, reader, None, 1.0,
                    vd if isinstance(vd, str) else "not stated", notes)
    L._h5 = f
    return L


def read_netcdf_grid(path, crs=None):
    from scipy.io import netcdf_file
    from . import h5lite
    path = Path(path)
    if h5lite.is_hdf5(path):
        return read_netcdf4_grid(path, crs)
    try:
        nc = netcdf_file(path, "r", mmap=False)
    except Exception as exc:
        raise ValueError(f"{path.name}: only classic NetCDF-3 files can be read without extra packages ({exc}); "
                         "convert it to GeoTIFF or NetCDF-3") from exc
    v = nc.variables
    xn = next((k for k in ("lon", "longitude", "x", "X") if k in v), None)
    yn = next((k for k in ("lat", "latitude", "y", "Y") if k in v), None)
    zn = next((k for k in v if len(v[k].shape) == 2 and k not in (xn, yn)), None)
    if not (xn and yn and zn):
        raise ValueError("could not find the x, y and elevation variables")
    xs, ys = np.array(v[xn][:], float), np.array(v[yn][:], float)
    z = np.array(v[zn][:], np.float32)
    if v[zn].dimensions[0] in (xn,) or z.shape == (len(xs), len(ys)) and z.shape != (len(ys), len(xs)):
        z = z.T
    fill = getattr(v[zn], "_FillValue", None)
    if ys[1] > ys[0]:                                   # north up
        ys, z = ys[::-1], z[::-1]
    notes = [f"{len(xs):,} x {len(ys):,} cells"]
    declared = CRS.geographic() if xn.lower().startswith("lon") else None
    c = _decide_crs(declared, np.array([[xs[0], ys[0]]]), crs, notes, "the axis names")
    reader = lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s]
    return RasterLayer(path.stem, str(path), c, len(xs), len(ys), xs[0], ys[0], float(np.mean(np.diff(xs))),
                       float(np.mean(np.diff(ys))), reader, None if fill is None else float(fill), 1.0,
                       getattr(v[zn], "vertical_datum", b"not stated").decode() if isinstance(getattr(v[zn], "vertical_datum", b""), bytes) else "not stated",
                       notes)


def load_layer(path, crs=None):
    """Read a line or grid file, detecting its coordinate system (or using `crs`, e.g. 'EPSG:26918')."""
    p = Path(path).expanduser()
    if not p.exists():
        raise FileNotFoundError(f"{p} does not exist")
    ext = p.suffix.lower()
    readers = {".shp": read_shapefile, ".geojson": read_geojson, ".json": read_geojson, ".kml": read_kml,
               ".wkt": read_wkt_lines, ".txt": read_xy_text, ".csv": read_xy_text, ".xy": read_xy_text, ".dat": read_xy_text,
               ".tif": read_geotiff, ".tiff": read_geotiff, ".asc": read_ascii_grid, ".nc": read_netcdf_grid,
               ".grd": read_netcdf_grid}
    if ext == ".xyz":
        raise ValueError(f"{p.name}: heights of points along a levee or ridge go to the mesh under Improve mesh, Crests and heights from points")
    if ext not in readers:
        raise ValueError(f"unknown file type {ext}; lines: .shp .geojson .kml .wkt .txt .csv; grids: .tif .asc .nc")
    return readers[ext](p, crs)


# ----------------------------------------------------------------------------- writing line data
WGS84_PRJ = ('GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],'
             'PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]]')


def _ring_ccw(p):
    x, y = p[:, 0], p[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)) > 0


def write_features(path, features, polygons=True, overwrite=False, crs=None, prj=None, fields=None):
    """Write features to an ESRI shapefile (.shp with .shx, .dbf and .prj) or a GeoJSON file, chosen by the
    extension.  Each feature is (parts, properties): parts a list of (k, 2) arrays of longitude/latitude (polygon
    rings, or lines when polygons is False), properties a dict of text or numbers.  The file is in longitude/latitude
    (WGS84) unless `crs` (projected) and `prj` (its .prj text, e.g. the original file's) are given: the points are
    then projected to it and `prj` is written.  `fields` (as read_dbf gives them) keeps the original attribute columns."""
    p = Path(path).expanduser()
    if crs is not None and (getattr(crs, "kind", "geographic") == "geographic" or not prj):
        crs = None                                # longitude/latitude, or no definition to write: WGS84
    if crs is not None:
        features = [([crs.from_lonlat(np.asarray(q, float)[:, 0], np.asarray(q, float)[:, 1]) for q in parts], props)
                    for parts, props in features]
    ext = p.suffix.lower()
    if ext not in (".shp", ".geojson", ".json"):
        p, ext = p.with_suffix(".shp"), ".shp"
    if p.exists() and not overwrite:
        raise FileExistsError(f"{p} exists; tick overwrite to replace it")
    p.parent.mkdir(parents=True, exist_ok=True)
    feats = [([np.asarray(q, float)[:, :2] for q in parts if len(q) >= (3 if polygons else 2)], dict(props)) for parts, props in features]
    feats = [f for f in feats if f[0]]
    if ext in (".geojson", ".json"):
        out = []
        for parts, props in feats:
            if polygons:
                # each outer ring its own polygon (counter-clockwise, closed), as RFC 7946 asks
                polys = []
                for q in parts:
                    q = q if _ring_ccw(q) else q[::-1]
                    polys.append([np.vstack([q, q[:1]]).round(9).tolist()])
                geom = {"type": "Polygon", "coordinates": polys[0]} if len(polys) == 1 else {"type": "MultiPolygon", "coordinates": polys}
            else:
                lines = [q.round(9).tolist() for q in parts]
                geom = {"type": "LineString", "coordinates": lines[0]} if len(lines) == 1 else {"type": "MultiLineString", "coordinates": lines}
            out.append({"type": "Feature", "properties": props, "geometry": geom})
        doc = {"type": "FeatureCollection", "features": out}
        if crs is not None and getattr(crs, "epsg", None):
            doc["crs"] = {"type": "name", "properties": {"name": f"urn:ogc:def:crs:EPSG::{crs.epsg}"}}
        p.write_text(json.dumps(doc))
        return str(p)
    # shapefile: polygons (type 5, outer rings clockwise) or polylines (type 3)
    st = 5 if polygons else 3
    recs = []
    for parts, _ in feats:
        if polygons:
            parts = [np.vstack([q, q[:1]]) for q in ((q[::-1] if _ring_ccw(q) else q) for q in parts)]
        pts = np.vstack(parts)
        idx = np.cumsum([0] + [len(q) for q in parts[:-1]]).astype("<i4")
        body = struct.pack("<i4d2i", st, *pts.min(0), *pts.max(0), len(parts), len(pts)) + idx.tobytes() + pts.astype("<f8").tobytes()
        recs.append(body)
    allp = np.vstack([np.vstack(f[0]) for f in feats]) if feats else np.zeros((1, 2))
    box = struct.pack("<4d", *allp.min(0), *allp.max(0)) + struct.pack("<4d", 0, 0, 0, 0)
    def header(total_words):
        return struct.pack(">i5ii", 9994, 0, 0, 0, 0, 0, total_words) + struct.pack("<2i", 1000, st) + box
    shp, shx = [], []
    off = 50
    for k, r in enumerate(recs):
        shp.append(struct.pack(">2i", k + 1, len(r) // 2) + r)
        shx.append(struct.pack(">2i", off, len(r) // 2))
        off += 4 + len(r) // 2
    p.write_bytes(header(off) + b"".join(shp))
    p.with_suffix(".shx").write_bytes(header(50 + 4 * len(recs)) + b"".join(shx))
    # attribute table (dBASE III): text fields up to 80 characters, numbers as 19.6
    keys = []
    for _, props in feats:
        for k in props:
            if k not in keys:
                keys.append(k)
    if fields:                                   # the original columns first, as they were
        known = [f[0] for f in fields]
        keys = known + [k for k in keys if k not in known]
    numeric = {k: all(isinstance(pr.get(k), (int, float)) and not isinstance(pr.get(k), bool) for _, pr in feats if pr.get(k) is not None) for k in keys}
    given = {f[0]: f for f in fields or []}
    fields = [given.get(k) or (k[:10], "N" if numeric[k] else "C", 19 if numeric[k] else 80, 6 if numeric[k] else 0) for k in keys]
    rec_len = 1 + sum(f[2] for f in fields)
    hdr_len = 32 + 32 * len(fields) + 1
    t = time.gmtime()
    dbf = bytearray(struct.pack("<4BIHH20x", 3, t.tm_year - 1900, t.tm_mon, t.tm_mday, len(feats), hdr_len, rec_len))
    for name, typ, size, dec in fields:
        dbf += struct.pack("<11sc4xBB14x", name.encode("ascii", "replace"), typ.encode(), size, dec)
    dbf += b"\r"
    for _, props in feats:
        dbf += b" "
        for (name, typ, size, dec), k in zip(fields, keys):
            v = props.get(k)
            if typ in "NF":
                txt = "" if v is None else (f"{int(v):{size}d}" if dec == 0 and float(v).is_integer() else f"{float(v):{size}.{dec}f}")
                dbf += txt[:size].rjust(size).encode("ascii")
            elif typ == "L":
                dbf += (b"?" if v is None else b"T" if v else b"F")
            else:
                dbf += ("" if v is None else str(v)).encode("latin-1", "replace")[:size].ljust(size)
    dbf += b"\x1a"
    p.with_suffix(".dbf").write_bytes(bytes(dbf))
    p.with_suffix(".prj").write_text(prj if crs is not None else WGS84_PRJ)
    return str(p)


# ----------------------------------------------------------------------------- interpolation onto a mesh
def _box_mean_bands(raster, r0, r1, c0, c1, max_pixels):
    """Mean of the grid over boxes rows r0..r1, cols c0..c1 (inclusive, already clipped), using summed-area
    tables, in row bands that keep each window under max_pixels.  NaN cells are ignored."""
    n = len(r0)
    out = np.full(n, np.nan)
    order = np.argsort((r0 + r1) / 2, kind="stable")
    start = 0
    progress.stage(f"Averaging the elevation model over {n:,} nodes' cells", n)
    while start < n:
        progress.set_done(start)
        idx = order[start:]
        rlo, rhi = np.minimum.accumulate(r0[idx]), np.maximum.accumulate(r1[idx])
        clo, chi = np.minimum.accumulate(c0[idx]), np.maximum.accumulate(c1[idx])
        size = (rhi - rlo + 1) * (chi - clo + 1)
        k = max(1, int(np.searchsorted(size, max_pixels, side="right")))
        sel = idx[:k]
        R0, R1, C0, C1 = int(rlo[k - 1]), int(rhi[k - 1]), int(clo[k - 1]), int(chi[k - 1])
        _stop_check()
        z = raster.read(R0, R1 + 1, C0, C1 + 1).astype(np.float64)     # sums in double precision
        good = np.isfinite(z)
        S = np.zeros((z.shape[0] + 1, z.shape[1] + 1))
        Cn = np.zeros((z.shape[0] + 1, z.shape[1] + 1))
        S[1:, 1:] = np.cumsum(np.cumsum(np.where(good, z, 0.0), axis=0, dtype=np.float64), axis=1, dtype=np.float64)
        Cn[1:, 1:] = np.cumsum(np.cumsum(good, axis=0), axis=1)
        a0, a1 = r0[sel] - R0, r1[sel] - R0 + 1
        b0, b1 = c0[sel] - C0, c1[sel] - C0 + 1
        s = S[a1, b1] - S[a0, b1] - S[a1, b0] + S[a0, b0]
        c = Cn[a1, b1] - Cn[a0, b1] - Cn[a1, b0] + Cn[a0, b0]
        out[sel] = np.where(c > 0, s / np.maximum(c, 1), np.nan)
        start += k
    return out


def _bilinear_bands(raster, c, r, max_pixels):
    n = len(c)
    out = np.full(n, np.nan)
    cf, rf = np.floor(c).astype(np.int64), np.floor(r).astype(np.int64)
    ok = (cf >= -1) & (rf >= -1) & (cf < raster.width) & (rf < raster.height)
    idx_all = np.flatnonzero(ok)
    if len(idx_all) == 0:
        return out
    # one window holds every point (the usual case): interpolate in compiled code; missing cells are left out
    # of the weights, as below
    R0, R1 = int(max(0, rf[idx_all].min())), int(min(raster.height - 1, rf[idx_all].max() + 1))
    C0, C1 = int(max(0, cf[idx_all].min())), int(min(raster.width - 1, cf[idx_all].max() + 1))
    if (R1 - R0 + 1) * (C1 - C0 + 1) <= max_pixels and len(idx_all) > 50_000:
        from scipy.ndimage import map_coordinates
        _stop_check()
        z = np.asarray(raster.read(R0, R1 + 1, C0, C1 + 1), np.float32)
        good = np.isfinite(z)
        cc = np.clip(c[idx_all] - C0, 0, z.shape[1] - 1)
        rr = np.clip(r[idx_all] - R0, 0, z.shape[0] - 1)
        filled, there = np.where(good, z, 0), good.astype(np.float32)

        def piece(s):
            co = np.vstack([rr[s], cc[s]])
            num = map_coordinates(filled, co, order=1, mode="nearest", prefilter=False)
            den = map_coordinates(there, co, order=1, mode="nearest", prefilter=False)
            return np.where(den > 1e-9, num / np.maximum(den, 1e-9), np.nan)
        out[idx_all] = par.rows(piece, len(idx_all), 250_000)
        return out
    c0, c1 = np.clip(cf[idx_all], 0, raster.width - 1), np.clip(cf[idx_all] + 1, 0, raster.width - 1)
    r0, r1 = np.clip(rf[idx_all], 0, raster.height - 1), np.clip(rf[idx_all] + 1, 0, raster.height - 1)
    order = np.argsort(r0, kind="stable")
    start = 0
    progress.stage(f"Interpolating the elevation model at {len(order):,} nodes", len(order))
    while start < len(order):
        progress.set_done(start)
        idx = order[start:]
        rlo, rhi = np.minimum.accumulate(r0[idx]), np.maximum.accumulate(r1[idx])
        clo, chi = np.minimum.accumulate(c0[idx]), np.maximum.accumulate(c1[idx])
        k = max(1, int(np.searchsorted((rhi - rlo + 1) * (chi - clo + 1), max_pixels, side="right")))
        sel = idx[:k]
        R0, R1, C0, C1 = int(rlo[k - 1]), int(rhi[k - 1]), int(clo[k - 1]), int(chi[k - 1])
        _stop_check()
        z = raster.read(R0, R1 + 1, C0, C1 + 1)
        g = idx_all[sel]
        fx = np.clip(c[g] - cf[g], 0, 1)
        fy = np.clip(r[g] - rf[g], 0, 1)
        q = [z[r0[sel] - R0, c0[sel] - C0], z[r0[sel] - R0, c1[sel] - C0], z[r1[sel] - R0, c0[sel] - C0], z[r1[sel] - R0, c1[sel] - C0]]
        w = [(1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy]
        num = sum(np.where(np.isfinite(qq), qq, 0) * ww for qq, ww in zip(q, w))
        den = sum(np.where(np.isfinite(qq), ww, 0) for qq, ww in zip(q, w))
        out[g] = np.where(den > 1e-12, num / np.maximum(den, 1e-12), np.nan)
        start += k
    return out


def grid_data(mesh, raster: RasterLayer, mesh_crs: CRS, nodes=None, method="linear", N=1.0, max_pixels=40_000_000):
    """Elevations of the grid at mesh nodes (NaN where the grid has none).

    method='linear': bilinear interpolation, the default (missing cells are left out of the weights).
    method='ca':     OceanMesh2D GridData cell averaging: for each node, the box that symmetrically encloses the
                     centres of its elements (scaled by N about the node) is averaged over every grid cell whose
                     centre falls inside it; a box smaller than a cell uses the cell under the node.
    The boxes are built in the grid's own coordinates, so a UTM grid under a longitude/latitude mesh works.
    """
    K = np.arange(mesh.n_nodes) if nodes is None else np.unique(np.asarray(nodes, np.int64))
    if len(K) == 0:
        return K, np.zeros(0)
    to_grid = lambda xy: raster.crs.from_lonlat(*mesh_crs.to_lonlat(xy[:, 0], xy[:, 1]).T)
    P = to_grid(mesh.xy[K])
    c, r = raster.colrow(P[:, 0], P[:, 1])
    if method == "linear":
        return K, _bilinear_bands(raster, c, r, max_pixels)
    # element centres around each node, in grid coordinates
    whole = len(K) == mesh.n_nodes
    es = np.arange(mesh.n_elems) if whole else mesh.ring_elements(K, 1)
    if whole:
        Pn, loc = P, None
    else:
        nodes_es = np.unique(mesh.tri[es].ravel())
        loc = np.full(mesh.n_nodes, -1, np.int64)
        loc[nodes_es] = np.arange(len(nodes_es))
        Pn = to_grid(mesh.xy[nodes_es])
    degrees = raster.crs.kind == "geographic"

    def centre(s):
        t = mesh.tri[es[s]]
        X = Pn.take(t if whole else loc[t], axis=0)
        if degrees and len(X):
            X[:, :, 0] = across(X[:, :, 0])
        return X.mean(axis=1)
    cen = par.rows(centre, len(es))
    posK = np.full(mesh.n_nodes, -1, np.int64)
    posK[K] = np.arange(len(K))
    v = posK[mesh.tri[es].ravel()]
    at = np.flatnonzero(v >= 0)
    order, first = par.order(v[at], len(K))                      # the elements of each node, one node after the other
    of = at[order] // 3

    def box(s):
        a, b = first[s.start:s.stop].astype(np.int64), first[s.start + 1:s.stop + 1].astype(np.int64)
        lo, hi = np.full((len(a), 2), np.inf), np.full((len(a), 2), -np.inf)
        got = np.flatnonzero(b > a)
        if len(got):
            q = cen.take(of[a[0]:b[-1]], axis=0)
            if degrees:                                          # on the node's side of the 180 degree meridian
                q[:, 0] -= 360.0 * np.round((q[:, 0] - np.repeat(P[s, 0], b - a)) / 360.0)
            lo[got], hi[got] = np.minimum.reduceat(q, a[got] - a[0]), np.maximum.reduceat(q, a[got] - a[0])
        return lo, hi
    lo, hi = par.rows(box, len(K))
    pmax = np.maximum(hi, 2 * P - lo)
    pmin = np.minimum(lo, 2 * P - hi)
    pmax = N * pmax + (1 - N) * P
    pmin = N * pmin + (1 - N) * P
    ca, cb = c + (pmin[:, 0] - P[:, 0]) / raster.dx, c + (pmax[:, 0] - P[:, 0]) / raster.dx     # from the node's own column: a box
    ra, rb = r + (pmin[:, 1] - P[:, 1]) / raster.dy, r + (pmax[:, 1] - P[:, 1]) / raster.dy     # may reach over 180 degrees
    cl, ch = np.ceil(np.minimum(ca, cb) - 1e-9).astype(np.int64), np.floor(np.maximum(ca, cb) + 1e-9).astype(np.int64)
    rl, rh = np.ceil(np.minimum(ra, rb) - 1e-9).astype(np.int64), np.floor(np.maximum(ra, rb) + 1e-9).astype(np.int64)
    small_c, small_r = cl > ch, rl > rh                 # box smaller than a cell: the cell under the node
    cn, rn = np.rint(c).astype(np.int64), np.rint(r).astype(np.int64)
    cl, ch = np.where(small_c, cn, cl), np.where(small_c, cn, ch)
    rl, rh = np.where(small_r, rn, rl), np.where(small_r, rn, rh)
    out = np.full(len(K), np.nan)
    inside = (ch >= 0) & (rh >= 0) & (cl < raster.width) & (rl < raster.height)
    if inside.any():
        W1, H1 = raster.width - 1, raster.height - 1
        out[inside] = _box_mean_bands(raster, np.clip(rl[inside], 0, H1), np.clip(rh[inside], 0, H1),
                                      np.clip(cl[inside], 0, W1), np.clip(ch[inside], 0, W1), max_pixels)
        if raster.crs.kind == "geographic" and raster.width >= 360.0 / abs(raster.dx) - 1.5:
            over = np.flatnonzero(inside & ((cl < 0) | (ch > W1)) & (ch - cl < raster.width))        # the rest of it, on the other side
            if len(over):
                a, b = cl[over], ch[over]
                a2, b2 = np.where(a < 0, a + raster.width, 0), np.where(a < 0, W1, b - raster.width)
                n2 = (b2 - a2 + 1).astype(float)
                n1 = (b - a + 1) - n2
                z2 = _box_mean_bands(raster, np.clip(rl[over], 0, H1), np.clip(rh[over], 0, H1), a2, b2, max_pixels)
                z1 = out[over]
                both = np.where(np.isfinite(z1) & np.isfinite(z2), (np.nan_to_num(z1) * n1 + np.nan_to_num(z2) * n2) / (n1 + n2), z1)
                out[over] = np.where(np.isfinite(z1), both, z2)
    return K, out


def cell_size_m(layer):
    """A raster's cell size in metres (east-west at its middle latitude for degrees)."""
    d = abs(float(layer.dx))
    if layer.crs.projected:
        return d * float(layer.crs.unit or 1.0)
    bb = layer.lonlat_bbox()
    return d * M_PER_DEG_LON * max(math.cos(math.radians(0.5 * (bb[1] + bb[3]))), 0.05)


def coarse_to_fine(layers):
    """Elevation models in the default stack order: coarsest first, so the finest takes precedence (ties keep
    their order)."""
    return sorted(layers, key=lambda L: -cell_size_m(L))


@dataclass
class RasterStack:
    """Elevation models used together (the idea of a GDAL VRT, without a mosaic): later members take precedence
    wherever they have data, as OceanMesh2D msh.interp with a cell array of geodata.  Nothing is merged: each look-up
    reads only the windows it needs from each member, finest first, and earlier members only fill what is missing."""
    name: str
    members: list
    kind: str = "stack"

    @classmethod
    def coarse_to_fine(cls, layers, name="elevation models"):
        return cls(name, coarse_to_fine(layers))

    def lonlat_bbox(self):
        bb = np.array([L.lonlat_bbox() for L in self.members])
        return [float(bb[:, 0].min()), float(bb[:, 1].min()), float(bb[:, 2].max()), float(bb[:, 3].max())]


def _stack_values(mesh, stack, mesh_crs, nodes, getter):
    """Run `getter(layer, nodes) -> (K, z)` over a stack's members, highest precedence first, each only on the nodes
    still without a value.  Returns (K, z) for all the asked nodes (NaN where no member has data)."""
    K = np.arange(mesh.n_nodes) if nodes is None else np.asarray(nodes, np.int64)
    z = np.full(len(K), np.nan)
    pos = {int(k): j for j, k in enumerate(K)} if nodes is not None else None
    cuts = [L for L in stack.members if getattr(L, "correction", False)]
    for L in reversed([L for L in stack.members if not getattr(L, "correction", False)]):
        miss = np.flatnonzero(~np.isfinite(z))
        if not len(miss):
            break
        k, v = getter(L, K[miss])
        if len(k) == 0:
            continue
        v = np.asarray(v, float)
        slots = np.asarray(k, np.int64) if pos is None else np.fromiter((pos[int(i)] for i in k), np.int64, len(k))
        fill = np.isfinite(v) & ~np.isfinite(z[slots])
        z[slots[fill]] = v[fill]
    for L in cuts:                                                # a channel correction only makes deeper
        k, v = getter(L, K)
        if len(k):
            slots = np.asarray(k, np.int64) if pos is None else np.fromiter((pos[int(i)] for i in k), np.int64, len(k))
            z[slots] = np.fmin(z[slots], np.asarray(v, float))
    return K, z


def interp_depth(mesh, raster: RasterLayer, mesh_crs: CRS, nodes=None, method="linear", N=1.0, elevation=True,
                 offset=0.0, min_depth=-np.inf, max_depth=np.inf, ignore_overland=False, fill="ignore"):
    """New mesh with depth (positive down) from the grid at the given nodes (all by default).

    elevation: the grid holds elevations (positive up), as most topobathymetric models do; False if it holds
    depths.  offset is added to the grid values first (in the grid's sense, metres), e.g. a vertical datum
    shift.  min_depth / max_depth bound the result; ignore_overland drops grid cells above zero elevation
    (OceanMesh2D 'ignoreOL'); fill='inside' gives nodes left without a value the value of the nearest node
    that has one, as OceanMesh2D's 'fillinside' does.  Nodes outside the grid keep their depth.
    Returns (new mesh, info).
    """
    how = lambda L: "linear" if getattr(L, "correction", False) else method          # a channel correction (conveyance.Cut) is for the nodes that lie in it
    one = (lambda L, nd: grid_data(mesh, L, mesh_crs, nd, how(L), N)) if not ignore_overland else \
        (lambda L, nd: _grid_data_ignore_overland(mesh, L, mesh_crs, nd, how(L), N, elevation, offset))
    if getattr(raster, "kind", None) == "stack":     # each member at its own cell size, finest wins
        K, z = _stack_values(mesh, raster, mesh_crs, nodes, one)
    else:
        K, z = one(raster, nodes)
    if not ignore_overland:
        z = z + offset
    d = -z if elevation else z
    d = np.clip(d, min_depth, max_depth)
    missing = ~np.isfinite(d)
    filled = 0
    if fill == "inside" and missing.any() and (~missing).any():
        from scipy.spatial import cKDTree
        P = mesh.xy[K]
        bb = raster.lonlat_bbox()
        ll = mesh_crs.to_lonlat(P[:, 0], P[:, 1])
        within = (ll[:, 0] >= bb[0]) & (ll[:, 0] <= bb[2]) & (ll[:, 1] >= bb[1]) & (ll[:, 1] <= bb[3])
        want = missing & within
        if want.any():
            _, j = cKDTree(P[~missing]).query(P[want])
            d[want] = d[~missing][j]
            filled = int(want.sum())
            missing = ~np.isfinite(d)
    depth = mesh.depth.copy() if mesh.depth is not None else np.zeros(mesh.n_nodes)
    depth[K[~missing]] = d[~missing]
    attrs = dict(mesh.node_attrs)
    attrs["depth"] = depth
    out = mesh.with_positions(mesh.xy, attrs)
    info = {"nodes": int(len(K)), "set": int((~missing).sum()), "outside_or_missing": int(missing.sum()),
            "filled": filled, "method": "OceanMesh2D GridData cell averaging" if method == "ca" else "bilinear",
            "min": float(np.nanmin(d)) if (~missing).any() else None, "max": float(np.nanmax(d)) if (~missing).any() else None}
    return out, info


def _grid_data_ignore_overland(mesh, raster, mesh_crs, nodes, method, N, elevation, offset):
    class Masked:
        pass
    m = Masked()
    m.__dict__.update(raster.__dict__)
    base_read = raster.read

    def read(*a, **k):
        z = base_read(*a, **k) + np.float32(offset)
        land = z > 0 if elevation else z < 0
        return np.where(land, np.nan, z)
    masked = RasterLayer(**{f: getattr(raster, f) for f in raster.__dataclass_fields__})
    masked.read = read
    K, z = grid_data(mesh, masked, mesh_crs, nodes, method, N)
    return K, z


# ----------------------------------------------------------------------------- resolution of a layer
M_PER_DEG_LAT = 110_574.0           # metres per degree of latitude (at 0 degrees; 111,694 at the poles)
M_PER_DEG_LON = 111_320.0           # metres per degree of longitude at the equator


def unit_name(crs):
    """Name of a coordinate system's horizontal unit."""
    if not crs.projected:
        return "degrees"
    u = float(crs.unit or 1.0)
    if abs(u - 1.0) < 1e-9:
        return "m"
    if abs(u - 1200 / 3937) < 1e-9:
        return "US survey feet"
    if abs(u - 0.3048) < 1e-9:
        return "feet"
    return f"units of {u:g} m"


def layer_resolution(layer, max_segments=1_000_000):
    """Horizontal resolution of a layer in its own coordinates.  Rasters: cell size (dx, dy).  Line layers: the
    median and smallest (1st percentile, so one repeated point does not decide it) spacing between points, from up
    to `max_segments` segments.  For degrees the sizes in metres are given too (at the layer's middle latitude for a
    raster, at each segment's latitude for lines)."""
    units = unit_name(layer.crs)
    out = {"units": units, "crs": layer.crs.label}
    if layer.kind == "raster":
        dx, dy = abs(float(layer.dx)), abs(float(layer.dy))
        out.update(kind="cells", dx=dx, dy=dy)
        if units == "degrees":
            bb = layer.lonlat_bbox()
            lat = 0.5 * (bb[1] + bb[3])
            out.update(dx_m=dx * M_PER_DEG_LON * math.cos(math.radians(lat)), dy_m=dy * M_PER_DEG_LAT, at_lat=lat)
            out["arcsec"] = dx * 3600.0
        else:
            out.update(dx_m=dx * layer.crs.unit, dy_m=dy * layer.crs.unit)
        return out
    counts = [max(0, len(q) - 1) + (1 if c and len(q) > 2 else 0) for q, c in zip(layer.parts, layer.closed)]
    total = sum(counts)
    if total == 0:
        return {**out, "kind": "points", "median": None, "smallest": None}
    frac = min(1.0, max_segments / total)
    A, B = [], []
    for q, c, n in zip(layer.parts, layer.closed, counts):   # evenly spaced segments of each part, no full copy
        if n == 0:
            continue
        k = n if frac >= 1.0 else max(1, int(math.ceil(n * frac)))
        i = np.unique(np.linspace(0, n - 1, k).astype(np.int64))
        A.append(q[i, :2]); B.append(q[(i + 1) % len(q), :2])
    a, b = np.vstack(A), np.vstack(B)
    lat = np.radians(0.5 * (a[:, 1] + b[:, 1]))
    dlon = (b[:, 0] - a[:, 0] + 180.0) % 360.0 - 180.0
    metres = np.hypot(dlon * M_PER_DEG_LON * np.cos(lat), (b[:, 1] - a[:, 1]) * M_PER_DEG_LAT)
    if units == "degrees":
        native = np.hypot(dlon, b[:, 1] - a[:, 1])
    else:
        pa, pb = layer.crs.from_lonlat(a[:, 0], a[:, 1]), layer.crs.from_lonlat(b[:, 0], b[:, 1])
        native = np.hypot(*(pb - pa).T)
    keep = native > 0
    if not keep.any():
        return {**out, "kind": "spacing", "median": 0.0, "smallest": 0.0, "median_m": 0.0, "smallest_m": 0.0}
    native, metres = native[keep], metres[keep]
    out.update(kind="spacing", median=float(np.median(native)), smallest=float(np.percentile(native, 1)),
               median_m=float(np.median(metres)), smallest_m=float(np.percentile(metres, 1)), segments=int(keep.sum()))
    return out


def resolution_text(r):
    """One line for the layer list, e.g. '15 arc-seconds (0.00417 degrees; about 460 x 430 m)'."""
    def num(v):
        return f"{v:.3g}" if v < 1000 else f"{v:,.0f}"
    def m(v):
        return f"{v:,.0f} m" if v >= 10 else f"{v:.2g} m"
    if r["kind"] == "cells":
        if r["units"] == "degrees":
            a = r["arcsec"]
            dxy = num(r["dx"]) if abs(r["dx"] - r["dy"]) < 1e-12 else f"{num(r['dx'])} x {num(r['dy'])}"
            about = f"about {m(r['dy_m'])} north-south, {m(r['dx_m'])} east-west"
            if a < 60:
                return f"{a:.3g} arc-second cells ({dxy} degrees; {about})"
            return f"{dxy} degree cells ({a / 60:.3g} arc-minutes; {about})"
        dxy = num(r["dx"]) if abs(r["dx"] - r["dy"]) < 1e-9 else f"{num(r['dx'])} x {num(r['dy'])}"
        return f"{dxy} {r['units']} cells" + ("" if r["units"] == "m" else f" (about {m(r['dx_m'])})")
    if r.get("median") is None:
        return "points"
    if r["units"] == "degrees":
        return (f"point spacing median {num(r['median'])} degrees (about {m(r['median_m'])}), "
                f"smallest {num(r['smallest'])} degrees (about {m(r['smallest_m'])})")
    return f"point spacing median {num(r['median'])} {r['units']}, smallest {num(r['smallest'])} {r['units']}"


# ----------------------------------------------------------------------------- container (toward edgefx / meshgen)
@dataclass
class GeoData:
    """Shoreline and elevation models for one meshing domain (the analogue of OceanMesh2D's geodata).
    Mesh size functions and mesh generation will be built on this."""
    shoreline: list = field(default_factory=list)     # LineLayer
    dems: list = field(default_factory=list)          # RasterLayer, finest last
    bbox: list | None = None                          # domain longitude/latitude bounds

    def add(self, layer):
        (self.shoreline if layer.kind == "lines" else self.dems).append(layer)
        return layer
