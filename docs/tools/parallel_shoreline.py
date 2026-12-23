"""Makes the two shorelines used by parallel_pictures.py: New York's waters in detail, and the coast from Mexico to Nova Scotia.

    python docs/tools/parallel_shoreline.py SOURCES OUT          (needs OpenCV)

No single file has all of New York's shores in detail, so the best of each is joined on a grid of 5 m:
  the five boroughs     NYC_geography/nybb_20a/nybb.shp          New York City, Department of City Planning (at mean high tide)
  Nassau, Westchester   */Counties_Shoreline.shp                 New York State, Civil Boundaries (the Sound and the south shore)
  New Jersey, Connecticut, the Hudson above the city
                        tech-doc/gis/us_medium_shoreline.shp     NOAA, medium resolution shoreline (about 1:70,000)
  which side is whose   census-geojson/GeoJSON/500k/2019/county.json                Census Bureau, county boundaries
The coast is NOAA's shoreline as well; Mexico, Canada and the islands are GSHHS at full resolution (basemap: gshhs_f.dat, gshhsmeta_f.dat).
SOURCES holds copies of the public repositories nycehs/NYC_geography, kgjenkins/la-6010-coney-island, NOAA-EDAB/tech-doc,
loganpowell/census-geojson and matplotlib/basemap.

Water is what the ocean reaches: the sea is let in from the open ocean, and what it does not reach is land.  Known places on the water and
on land are looked up at the end, so a river that is cut off, or a town that is under water, stops the script.

Author: Keith Roberts.
"""
import json
import struct
import sys
from pathlib import Path

import cv2
import numpy as np
from scipy.ndimage import gaussian_filter1d

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from oceanmeshstudio import geodata as G                                    # noqa: E402
from oceanmeshstudio.crs import CRS                                         # noqa: E402

SHIFT = 4                                                                   # OpenCV takes sixteenths of a cell
WATER = {"Upper Bay": (-74.04, 40.66), "Hudson, 79th Street": (-73.995, 40.79), "Hudson, George Washington Bridge": (-73.955, 40.85),
         "Tappan Zee": (-73.885, 41.06), "East River, Brooklyn Bridge": (-73.9965, 40.7058), "East River, 34th Street": (-73.968, 40.743),
         "Hell Gate": (-73.924, 40.780), "Harlem River": (-73.9325, 40.83), "Flushing Bay": (-73.855, 40.775), "Throgs Neck": (-73.79, 40.803),
         "Long Island Sound": (-73.6, 40.95), "Newtown Creek": (-73.945, 40.7375), "Gowanus": (-74.0, 40.669), "Kill Van Kull": (-74.12, 40.6455),
         "Arthur Kill": (-74.2035, 40.615), "Newark Bay": (-74.135, 40.68), "Hackensack River": (-74.085, 40.75), "Passaic River": (-74.165, 40.735),
         "Raritan River": (-74.29, 40.50), "Jamaica Bay": (-73.83, 40.61), "Navesink River": (-73.99, 40.38), "Hempstead Bay": (-73.58, 40.61),
         "Hempstead Harbor": (-73.655, 40.84), "Manhasset Bay": (-73.71, 40.83)}
LAND = {"Newark": (-74.19, 40.73), "Jersey City": (-74.06, 40.73), "Bayonne": (-74.115, 40.665), "Elizabeth": (-74.21, 40.655), "Secaucus": (-74.06, 40.785),
        "Fort Lee": (-73.975, 40.86), "Alpine": (-73.93, 40.955), "Perth Amboy": (-74.27, 40.52), "Red Bank": (-74.06, 40.35), "Sandy Hook": (-73.9985, 40.461),
        "Middletown": (-74.1, 40.40), "Manhattan": (-73.97, 40.78), "Brooklyn": (-73.95, 40.65), "Staten Island": (-74.15, 40.58), "Bronx": (-73.88, 40.85),
        "Queens": (-73.80, 40.72), "Governors Island": (-74.017, 40.689), "Roosevelt Island": (-73.95, 40.7615), "Glen Cove": (-73.63, 40.87),
        "Greenwich": (-73.62, 41.04), "Norwalk": (-73.42, 41.12), "White Plains": (-73.76, 41.03), "Nyack": (-73.925, 41.09)}
COAST_WATER = {"Chesapeake Bay": (-76.2, 38.0), "Delaware Bay": (-75.2, 39.1), "Pamlico Sound": (-76.0, 35.3), "Galveston Bay": (-94.8, 29.5),
               "Mobile Bay": (-88.0, 30.4), "Tampa Bay": (-82.55, 27.7), "Bay of Fundy": (-66.0, 44.8)}
COAST_LAND = {"Atlanta": (-84.4, 33.7), "Richmond": (-77.5, 37.5), "Houston": (-95.4, 29.8), "Boston": (-71.5, 42.4), "Cuba": (-82.3, 22.9),
              "Yucatan": (-89.0, 20.5), "Nova Scotia": (-64.0, 45.0), "New Providence": (-77.4, 25.03), "Everglades": (-80.5, 25.9)}


def records(path):
    """The parts of every record of a shapefile, in its own coordinates."""
    b, o, out = Path(path).read_bytes(), 100, []
    while o < len(b):
        size, kind = 2 * struct.unpack(">i", b[o + 4:o + 8])[0], struct.unpack("<i", b[o + 8:o + 12])[0]
        if kind:
            n, m = struct.unpack("<2i", b[o + 44:o + 52])
            at, v = np.r_[np.frombuffer(b, "<i4", n, o + 52), m], np.frombuffer(b, "<f8", 2 * m, o + 52 + 4 * n).reshape(-1, 2)
            out.append([v[at[i]:at[i + 1]] for i in range(n)])
        else:
            out.append([])
        o += 8 + size
    return out


def column(path, name):
    """One column of a .dbf table."""
    b = Path(path).read_bytes()
    n, head, size = struct.unpack("<IHH", b[4:12])
    o, at = 32, 1
    while b[o] != 13:
        if b[o:o + 11].split(b"\0")[0].decode() == name:
            return [b[head + i * size + at:head + i * size + at + b[o + 16]].decode("latin1").strip() for i in range(n)]
        at += b[o + 16]
        o += 32
    raise KeyError(name)


class Raster:
    """Drawing on a grid of cells: place turns coordinates into cells."""

    def __init__(self, nx, ny, place):
        self.nx, self.ny, self.place = nx, ny, place

    def new(self):
        return np.zeros((self.ny, self.nx), np.uint8)

    def seen(self, q):
        return q[:, 0].max() > 0 and q[:, 1].max() > 0 and q[:, 0].min() < self.nx and q[:, 1].min() < self.ny

    def fix(self, q):
        return np.round(q.clip(-3e4, 6e4) * (1 << SHIFT)).astype(np.int32).reshape(-1, 1, 2)

    def fill(self, a, rings, value=1):
        q = [self.fix(r) for r in rings if self.seen(r)]
        if q:
            cv2.fillPoly(a, q, value, cv2.LINE_8, SHIFT)

    def line(self, a, r):
        if self.seen(r):
            cv2.polylines(a, [self.fix(r)], False, 1, 1, cv2.LINE_8, SHIFT)

    def sea(self, free, start):
        """The free cells that the ocean reaches from a place in it."""
        f, m = free.astype(np.uint8), np.zeros((self.ny + 2, self.nx + 2), np.uint8)
        cv2.floodFill(f, m, tuple(int(v) for v in self.place(np.array([start]))[0]), 2, flags=4)
        return f == 2

    def check(self, sea, water, land, near):
        """Known places: water within a few cells, or land."""
        at = lambda p: self.place(np.array([p]))[0].astype(int)
        around = lambda i, j: sea[max(0, j - near):j + near + 1, max(0, i - near):i + near + 1].any()
        wrong = [k for k, p in water.items() if not around(*at(p))] + [k for k, p in land.items() if sea[tuple(at(p)[::-1])]]
        if wrong:
            raise SystemExit(f"cut off, or under water: {', '.join(wrong)}")
        print(f"{len(water)} waters reached from the ocean, {len(land)} places dry")

    def rings(self, sea, even, tolerance, least):
        """Outlines of the land in cells, evened out along their length; what the sea does not reach inside is land."""
        m = cv2.copyMakeBorder((~sea).astype(np.uint8), 1, 1, 1, 1, cv2.BORDER_CONSTANT, value=0)
        lines, tree = cv2.findContours(m, cv2.RETR_CCOMP, cv2.CHAIN_APPROX_NONE)
        for c, t in zip(lines, tree[0]):
            if t[3] >= 0 or len(c) < 16 or cv2.contourArea(c) < least:
                continue
            c = c[:, 0].astype(float) - 1
            rim = (c <= 0).any(1) | (c[:, 0] >= self.nx - 1) | (c[:, 1] >= self.ny - 1)
            q = gaussian_filter1d(c, even, axis=0, mode="wrap")
            q[rim] = c[rim]
            q = cv2.approxPolyDP(q.astype(np.float32).reshape(-1, 1, 2), tolerance, True)[:, 0].astype(float)
            if len(q) >= 4:
                yield q


def one(folder, pattern):
    f = sorted(p for p in Path(folder).glob(pattern) if p.stat().st_size > 1000)
    if not f:
        raise SystemExit(f"{pattern} is not in {folder}")
    return f[0]


def new_york(src, cell=5.0):
    plane = CRS.utm(18)
    west, east, south, north = -74.42, -73.38, 40.18, 41.22
    c = np.vstack([plane.from_lonlat(np.array([x]), np.array([y])) for x in (west, east) for y in (south, north)])
    lo, (nx, ny) = c.min(0), (np.ptp(c, axis=0) / cell).astype(int)
    R = Raster(nx, ny, lambda p: (plane.from_lonlat(p[:, 0], p[:, 1]) - lo) / cell)
    at = lambda *p: R.place(np.array(p, float))
    # the city and the state (its file is in UTM zone 18 as well)
    land, f = R.new(), one(src, "**/Counties_Shoreline.shp")
    for r, name in zip(records(f), column(f.with_suffix(".dbf"), "NAME")):
        if name not in ("Bronx", "Kings", "New York", "Queens", "Richmond"):
            R.fill(land, [(p - lo) / cell for p in r])
    R.fill(land, [R.place(p) for p in G.load_layer(one(src, "**/nybb.shp")).parts])
    land = cv2.morphologyEx(land, cv2.MORPH_CLOSE, np.ones((3, 3), np.uint8))          # (cracks between counties)
    # where NOAA's shoreline is used: New Jersey, Connecticut and the Hudson above the city
    noaa = R.new()
    for q in json.loads(one(src, "**/500k/2019/county.json").read_text())["features"]:
        if q["properties"].get("STATEFP") in ("34", "09"):
            g = q["geometry"]
            for p in [g["coordinates"]] if g["type"] == "Polygon" else g["coordinates"]:
                R.fill(noaa, [R.place(np.array(p[0]))])
    for p in ([(-74.10, 40.62), (-74.085, 40.6485), (-74.068, 40.6495), (-74.05, 40.662), (-74.041, 40.688), (-74.0245, 40.706), (-74.06, 40.74), (-74.2, 40.70), (-74.13, 40.6435)],
              [(-74.30, 40.52), (-74.262, 40.505), (-74.255, 40.4965), (-74.2, 40.485), (-74.10, 40.485), (-73.97, 40.505), (-73.9, 40.4), (-73.9, 40.1), (-74.6, 40.1), (-74.6, 40.5)],
              [(-73.659, 40.986), (-73.62, 40.94), (-73.3, 41.0), (-73.3, 41.3), (-73.66, 41.05)],
              [(-73.925, 40.9135), (-73.86, 40.9135), (-73.80, 41.0), (-73.80, 41.4), (-74.2, 41.4), (-74.2, 40.95)]):
        R.fill(noaa, [at(*p)])
    line = R.new()
    for r in records(one(src, "**/tech-doc/gis/us_medium_shoreline.shp")):
        for p in r:
            if p[:, 0].max() > west - 0.3 and p[:, 0].min() < east + 0.3 and p[:, 1].max() > south - 0.3 and p[:, 1].min() < north + 0.3:
                R.line(line, R.place(p))
    ocean = (-73.6, 40.35)
    sea = R.sea(np.where(noaa > 0, R.sea(line == 0, ocean), land == 0), ocean)
    R.check(sea, WATER, LAND, 40)
    return [plane.to_lonlat(*(lo + q * cell).T) for q in R.rings(sea, 2.0, 0.5, 2500 / cell ** 2)]


def coast(src, cell=0.0025):
    lo = np.array([-99.0, 17.0])
    R = Raster(int(40 / cell), int(30 / cell), lambda p: (p - lo) / cell)
    line, land, us = R.new(), R.new(), R.new()
    for r in records(one(src, "**/tech-doc/gis/us_medium_shoreline.shp")):
        for p in r:
            R.line(line, R.place(p))
    f = one(src, "**/gshhs_f.dat")
    raw = np.memmap(f, "<f4", "r")
    for row in (f.parent / "gshhsmeta_f.dat").read_text().splitlines():
        v = row.split()
        if v[0] == "1" and float(v[1]) > 0.5:                                # land, over half a square kilometre
            p = np.array(raw[int(v[5]) // 4:(int(v[5]) + int(v[6])) // 4], float).reshape(-1, 2)
            R.fill(land, [R.place(p - (360 * (p[:, 0].min() > 180), 0))])
    R.fill(us, [R.place(np.array([(-99.5, 25.95), (-97.0, 25.957), (-90, 25.5), (-83.5, 24.2), (-80.2, 24.3), (-79.6, 26), (-79.4, 30), (-70, 38), (-66.5, 43.5),
                                  (-66.96, 44.80), (-67.0, 45.3), (-67.5, 45.7), (-68, 47.5), (-99.5, 47.5)], float))])
    for p in ((-97.147, 25.957), (-66.965, 44.81), (-66.98, 45.0), (-67.1, 45.15)):                      # where one shoreline takes over from the other
        cv2.circle(line, tuple(int(v) for v in R.place(np.array([p]))[0]), 14, 1, -1)
    sea = R.sea(np.where(us > 0, line == 0, land == 0), (-70.0, 32.0))
    R.check(sea, COAST_WATER, COAST_LAND, 0)
    return [lo + q * cell for q in R.rings(sea, 1.5, 0.35, 4)]


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    for name, make in (("new_york", new_york), ("coast", coast)):
        rings = make(sys.argv[1])
        G.write_features(out / f"{name}.shp", [([np.vstack([r, r[:1]])], {}) for r in rings], polygons=True, overwrite=True)
        print(name, len(rings), "outlines,", sum(map(len, rings)), "points", flush=True)
