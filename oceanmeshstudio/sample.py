"""A small made-up harbor to try the tool on: a coast with an inlet, a harbor with an island, a river and a creek, an island
offshore, and the elevations that go with them.

Nothing here is a real place.  The coast is drawn from a few curves and the elevations are worked out from the distance to it, so
the elevation model is 0 m along the shoreline and the files are the same on every computer.  The harbor is placed in the open
Atlantic (35 N, 60 W), where nobody will take it for a chart of somewhere.

Its mesh goes over the land up to a contour (FLOODPLAIN), wherever water can get to, so that a surge can flood it, and the shoreline is kept as element
edges on the way.  Sizes grow away from the shoreline, not from that contour, to at most OVERLAND over land.
Between the harbor and the river lies low ground behind a hurricane levee, as along the coast of the Gulf: a weir in the mesh, whose two ends run
into ground as high as its crest (CREST), so that water gets in only over the top.  A hollow in the hills is as low as the floodplain, but water has no way in: the mesh leaves it out.

    from oceanmeshstudio import sample
    files = sample.write("sample harbor")          # shoreline, waterline and levee (GeoJSON), elevation (GeoTIFF)
    nests = sample.nests(files)                    # the two nests the viewer sets up
    D = oceanmeshstudio.Domain(nests); F = oceanmeshstudio.build_size(D); mesh = oceanmeshstudio.generate(D, F)

Author: Keith Roberts.
"""
from __future__ import annotations

import filecmp
import json
import math
import os
import tempfile
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates
from scipy.spatial import cKDTree

LON0, LAT0 = -60.0, 35.0                                    # the middle, in the open Atlantic
_M = math.pi * 6371000.0 / 180.0                            # metres in a degree of latitude
FOLDER = "OceanMeshStudio sample"
SHORELINE, WATERLINE, LEVEE, ELEVATION = "harbor_shoreline.geojson", "harbor_waterline.geojson", "harbor_levee.geojson", "harbor_elevation.tif"
FILES = {"shoreline": SHORELINE, "waterline": WATERLINE, "levee": LEVEE, "elevation": ELEVATION}
PROJECT = "harbor.om2c"
FLOODPLAIN = 5.0                                            # the mesh goes up the land to this contour, metres
OVERLAND = 150.0                                            # largest element over land, metres: finer than at sea, to follow what guides a flood
CREST = 4.5                                                 # the top of the levee, metres: below the contour, so that a surge in the mesh can go over it
CELL = 25.0                                                 # metres between elevations
BOX = (-14000.0, -13000.0, 14000.0, 12000.0)                # what the elevation model covers, metres from the middle

# the nests as the viewer sets them up: outline (metres from the middle), h0 and largest size in metres
OUTER = {"name": "coast", "h0": 150.0, "max_el": 1000.0,
         "outline": [(-12000, -11500), (12000, -11500), (12000, 10500), (-12000, 10500)]}
HARBOR = {"name": "harbor", "h0": 50.0, "max_el": 250.0,
          "outline": [(-5200, -700), (6400, -700), (6400, 9800), (-5200, 9800)]}
SIZE = {"fs": 3.0, "wl": 30.0, "g": 0.2}                    # elements across a feature, elements per wavelength, gradation

_COAST = [(-18000, 1500), (-14000, 2100), (-10000, 1500), (-6500, 2300), (-3500, 1900), (-1300, 1650), (-560, 1900), (-520, 2600),
          (-1000, 3250), (-2600, 3500), (-3900, 4300), (-4100, 5500), (-3000, 6450), (-1500, 6700), (-520, 6850), (-260, 7300),
          (-60, 7900), (-300, 8500), (-120, 9050), (0, 9150), (60, 9000), (-120, 8500), (150, 7900), (40, 7300), (480, 6800),
          (1700, 6600), (3100, 6150), (3750, 5450), (4300, 5420), (5000, 5750), (5600, 5650), (5630, 5560), (5000, 5640),
          (4320, 5300), (3780, 5250), (3500, 4300), (2100, 3500), (950, 3200), (520, 2600), (560, 1900), (1300, 1600), (3500, 1900),
          (7000, 1300), (10500, 2000), (14000, 1400), (18000, 1800)]
_CHANNEL = [(400, -6000), (150, -2500), (0, 700), (0, 2600), (200, 4000), (900, 5200)]        # dredged, to the quay
_LEVEE = [(-4350, 7500), (-4000, 7050), (-3300, 6850), (-2300, 6950), (-1300, 7000), (-850, 7300), (-800, 7900), (-930, 8450), (-1150, 8900), (-1500, 9600)]
_LOW = [(-3300, 7350), (-2200, 7300), (-1150, 7450), (-1050, 8000), (-1500, 8500), (-2600, 8450), (-3300, 8000)]        # the low ground behind it
_HOLLOW = (2600, 8300, 420)                                  # a hollow in the hills, as low as the floodplain but with no way in for water: middle and radius


def _curve(points, step=20.0, closed=False):
    """A smooth curve through points, resampled evenly."""
    p = np.asarray(points, float)
    if closed:
        p = np.vstack([p, p[:1]])
    t = np.r_[0, np.cumsum(np.sqrt(np.hypot(*np.diff(p, axis=0).T)))]              # by the root of the distance: no loops at corners
    f = CubicSpline(t, p, bc_type="periodic" if closed else "natural")
    q = f(np.linspace(0, t[-1], 6000))
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    at = np.linspace(0, s[-1], max(int(s[-1] / step), 8) + 1)
    return np.c_[np.interp(at, s, q[:, 0]), np.interp(at, s, q[:, 1])]


def _ellipse(x, y, a, b, turn=0.0, wave=0.0):
    t = np.linspace(0, 2 * np.pi, 60, endpoint=False)
    r = 1 + wave * np.sin(3 * t + 1) + 0.5 * wave * np.sin(5 * t)
    u, v, c, s = a * r * np.cos(t), b * r * np.sin(t), math.cos(turn), math.sin(turn)
    return _curve(np.c_[x + c * u - s * v, y + s * u + c * v], closed=True)


def _coast():
    """Closed rings of land, metres from the middle: the mainland and its islands."""
    q = _curve(_COAST)
    d = np.gradient(q, axis=0)
    d /= np.maximum(np.hypot(*d.T), 1e-9)[:, None]
    s = np.arange(len(q)) * 20.0
    rough = 45 * np.sin(s / 410) + 30 * np.sin(s / 173 + 1) + 14 * np.sin(s / 71 + 2)
    open_coast = np.clip((np.abs(q[:, 0]) - 1500) / 1500, 0, 1) * np.clip((3000 - q[:, 1]) / 600, 0, 1)      # not in the harbor
    q = q + (np.c_[-d[:, 1], d[:, 0]].T * rough * open_coast).T
    main = np.vstack([q, [(18000, 15000), (-18000, 15000)], q[:1]])
    return [main, _ellipse(-1700, 5150, 720, 380, 0.4, 0.10), _ellipse(6600, -2500, 1350, 480, 0.35, 0.12)]


def _to_lonlat(q):
    q = np.asarray(q, float)
    return np.c_[LON0 + q[:, 0] / (_M * math.cos(math.radians(LAT0))), LAT0 + q[:, 1] / _M]


def _inside(ring, xs, ys):
    """Which points of a grid (columns xs, rows ys, both evenly spaced) lie in a ring: every crossing of a row turns what is right of it over."""
    A, B = ring[:-1], ring[1:]
    flip = np.zeros((len(ys), len(xs) + 1), np.int32)
    up = ys[-1] > ys[0]
    rows = ys if up else ys[::-1]
    lo, hi = np.searchsorted(rows, np.minimum(A[:, 1], B[:, 1])), np.searchsorted(rows, np.maximum(A[:, 1], B[:, 1]))
    n = hi - lo
    seg = np.repeat(np.arange(len(A)), n)
    row = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)
    x = A[seg, 0] + (rows[row] - A[seg, 1]) * (B[seg, 0] - A[seg, 0]) / (B[seg, 1] - A[seg, 1])
    np.add.at(flip, (row if up else len(ys) - 1 - row, np.searchsorted(xs, x)), 1)
    return np.cumsum(flip, axis=1)[:, :-1] % 2 == 1


def _near(mask, lines, X, Y, reach):
    """Distance of every grid point to lines: from the grid, and exactly within `reach` metres.  mask: the points on one side of them."""
    d = CELL * np.maximum(distance_transform_edt(mask), distance_transform_edt(~mask)) - 0.5 * CELL
    k = d < reach + CELL
    pts = np.vstack([np.c_[np.interp(np.arange(0, s[-1], 5.0), s, r[:, 0]), np.interp(np.arange(0, s[-1], 5.0), s, r[:, 1])]
                     for r in lines for s in [np.r_[0, np.cumsum(np.hypot(*np.diff(r, axis=0).T))]]])
    d[k] = cKDTree(pts).query(np.c_[X[k], Y[k]], workers=-1)[0]
    return d


def _elevation(rings, xs, ys):
    """Elevation in metres (positive up) on a grid: from the distance to the coast, with a dredged channel."""
    X, Y = np.meshgrid(xs, ys)
    land = np.any([_inside(r, xs, ys) for r in rings], axis=0)
    d = _near(land, rings, X, Y, 200.0)
    bumps = np.sin(X / 1900 + 0.5) * np.cos(Y / 1500) + 0.5 * np.sin(X / 700 + Y / 900)
    up = np.minimum(0.03 * d, 2 + 0.004 * d) * (1 + 0.25 * bumps)                                          # a beach, then low hills
    up = np.minimum(up, 0.8 + 0.006 * CELL * distance_transform_edt(~_inside(_curve(_LOW, closed=True), xs, ys)))      # low ground behind the levee
    x, y, r = _HOLLOW
    up = np.minimum(up, 2.0 + np.maximum(np.hypot(*np.meshgrid(xs - x, ys - y)) - r, 0) * 0.02)
    away = np.clip((d - 200) / 200, 0, 1)
    up = up * (1 - away) + gaussian_filter(up, 125.0 / CELL) * away                                        # no sharp ridges, but the beach stays as it is
    sheltered = np.clip((Y - 1500) / 1200, 0, 1)                                                             # inside the inlet
    shelf = np.minimum(0.03 * d, 3.0 + 0.0016 * d) * (1 + 0.12 * bumps)
    inside = np.minimum(0.04 * d, 2.5 + 0.0022 * d) * (1 + 0.10 * bumps)
    down = shelf * (1 - sheltered) + inside * sheltered
    c = _curve(_CHANNEL, 10.0)
    dc = np.full(X.shape, 1e4)
    k = (X > c[:, 0].min() - 400) & (X < c[:, 0].max() + 400) & (Y > c[:, 1].min() - 400) & (Y < c[:, 1].max() + 400)
    dc[k] = cKDTree(c).query(np.c_[X[k], Y[k]], workers=-1)[0]
    dredged = np.minimum(11.0 - np.maximum(dc - 90, 0) * 0.08, 0.12 * d)                                     # 11 m, with sloping sides
    return np.where(land, up, -np.maximum(down, dredged))


def _levee(z, xs, ys):
    """The crest line of the levee, metres from the middle: each end runs up the ground to just above its crest, so that nothing
    gets round it, and stays clear of the edge of the mesh."""
    q = _curve(_LEVEE, 25.0)
    ground = map_coordinates(z, [(q[:, 1] - ys[0]) / (ys[1] - ys[0]), (q[:, 0] - xs[0]) / (xs[1] - xs[0])], order=1)
    low = np.flatnonzero(ground < CREST + 0.1)
    return q[low[0]:low[-1] + 1]


def _write_files(folder):
    from .geodata import write_features
    from .tiff import write_tiff
    rings = _coast()
    names = ["mainland", "harbor island", "outer island"]
    write_features(folder / SHORELINE, [([_to_lonlat(r).round(7)], {"name": n}) for r, n in zip(rings, names)], polygons=True, overwrite=True)
    lines = [rings[0][:-3]] + rings[1:]                     # the coast itself, without the far sides that close the mainland
    write_features(folder / WATERLINE, [([_to_lonlat(r).round(7)], {"name": n}) for r, n in zip(lines, names)], polygons=False, overwrite=True)
    nx, ny = int((BOX[2] - BOX[0]) / CELL), int((BOX[3] - BOX[1]) / CELL)
    xs, ys = BOX[0] + (np.arange(nx) + 0.5) * CELL, BOX[3] - (np.arange(ny) + 0.5) * CELL
    z = _elevation(rings, xs, ys).round(2).astype(np.float32)
    write_features(folder / LEVEE, [([_to_lonlat(_levee(z, xs, ys)).round(7)], {"name": "harbor levee", "crest_m": CREST})], polygons=False, overwrite=True)
    x0, y0 = _to_lonlat([(BOX[0], BOX[3])])[0]
    write_tiff(folder / ELEVATION, z, x0, y0, CELL / (_M * math.cos(math.radians(LAT0))), CELL / _M, epsg=4326, geographic=True)


def write(folder=None, project=False):
    """Write the sample's files and return {"folder", "shoreline", "waterline", "levee", "elevation"}.  Files that are there already and the same are
    used as they are; if one was changed, the files go to the next free folder, so that nobody's edits are lost.
    project: also write harbor.om2c, the sample set up as in the viewer, unless there is one; "project" in the answer is its path."""
    want = Path(folder).expanduser() if folder else Path.home() / FOLDER
    with tempfile.TemporaryDirectory(prefix="oms_sample_") as tmp:
        tmp = Path(tmp)
        _write_files(tmp)
        for k in range(1, 1000):
            d = want if k == 1 else want.with_name(f"{want.name} {k}")
            if all(not (d / f).exists() or _same(d / f, tmp / f) for f in FILES.values()):
                break
        d.mkdir(parents=True, exist_ok=True)
        for f in FILES.values():
            if not (d / f).exists():
                part = d / (f + ".part")
                part.write_bytes((tmp / f).read_bytes())
                os.replace(part, d / f)
    if project and not (d / PROJECT).exists():
        (d / PROJECT).write_bytes((Path(__file__).parent / "data" / PROJECT).read_bytes())        # (made by docs/tools/sample_project.js)
    return {"folder": str(d), **{k: str(d / f) for k, f in FILES.items()}, **({"project": str(d / PROJECT)} if project else {})}


def _same(a, b):
    """Whether a file holds what the sample's own does (its bytes may differ with the version of Python)."""
    if filecmp.cmp(a, b, shallow=False):
        return True
    try:
        if a.suffix == ".geojson":
            return json.loads(a.read_text()) == json.loads(b.read_text())
        from .geodata import load_layer
        x, y = (load_layer(p).read(0, None, 0, None, 1) for p in (a, b))
        return x.shape == y.shape and bool(np.allclose(x, y, atol=0.02))
    except Exception:                                       # not readable: not ours, so left alone
        return False


def plan():
    """The nests for the viewer: name, h0, largest size, floodplain level, outline in longitude and latitude, and the sizing they share."""
    return [{"name": n["name"], "h0": n["h0"], "max_el": n["max_el"], "max_el_land": OVERLAND, "floodplain": FLOODPLAIN, "outline": _to_lonlat(n["outline"]).round(7).tolist(), "size": dict(SIZE)}
            for n in (OUTER, HARBOR)]


def nests(files):
    """The two nests for Python, from the files write() made."""
    from .domain import Nest
    from .edgefx import SizeOptions
    from .geodata import load_layer
    shore, line, levee, dem = (load_layer(files[k]) for k in ("shoreline", "waterline", "levee", "elevation"))
    return [Nest(p["name"], outline=[np.array(p["outline"])], shorelines=[shore], dems=[dem], constraints=[line], floodplain=p["floodplain"], weirs=[(levee, CREST, None, None)] if k else [], h0=p["h0"],
                 size=SizeOptions(dis=0.0, fs=SIZE["fs"], wl=SIZE["wl"], g=SIZE["g"], max_el=p["max_el"], max_el_land=p["max_el_land"], dt=0.0)) for k, p in enumerate(plan())]
