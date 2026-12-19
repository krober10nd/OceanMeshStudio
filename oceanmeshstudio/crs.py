"""Coordinate helpers for the viewer: Web Mercator (unit square, y down) and UTM on the WGS84 ellipsoid.

Author: Keith Roberts.
"""
from __future__ import annotations

import math
import re

import numpy as np

MAX_LAT = 85.05112878


def lonlat_to_merc(lon, lat):
    lat = np.clip(lat, -MAX_LAT, MAX_LAT)
    x = (np.asarray(lon) + 180.0) / 360.0
    s = np.sin(np.radians(lat))
    y = 0.5 - np.log((1 + s) / (1 - s)) / (4 * math.pi)
    return np.c_[x, y]


def merc_to_lonlat(x, y):
    lon = np.asarray(x) * 360.0 - 180.0
    lat = np.degrees(np.arctan(np.sinh(math.pi * (1 - 2 * np.asarray(y)))))
    return np.c_[lon, lat]


# WGS84 UTM (Snyder 1987, series to e^8 order sufficient for millimetres within a zone)
_A = 6378137.0
_F = 1 / 298.257223563
_E2 = _F * (2 - _F)
_EP2 = _E2 / (1 - _E2)
_K0 = 0.9996


def parse_zone(zone: str):
    """'18N' or '18S' -> (18, True for north)."""
    z = zone.strip().upper()
    return int(z[:-1]), z[-1] == "N"


def utm_forward(lon, lat, zone: str):
    num, north = parse_zone(zone)
    lon0 = math.radians(-183 + 6 * num)
    phi, lam = np.radians(lat), np.radians(lon)
    N = _A / np.sqrt(1 - _E2 * np.sin(phi) ** 2)
    T = np.tan(phi) ** 2
    C = _EP2 * np.cos(phi) ** 2
    A = np.cos(phi) * (lam - lon0)
    e4, e6 = _E2 ** 2, _E2 ** 3
    M = _A * ((1 - _E2 / 4 - 3 * e4 / 64 - 5 * e6 / 256) * phi - (3 * _E2 / 8 + 3 * e4 / 32 + 45 * e6 / 1024) * np.sin(2 * phi)
              + (15 * e4 / 256 + 45 * e6 / 1024) * np.sin(4 * phi) - (35 * e6 / 3072) * np.sin(6 * phi))
    x = _K0 * N * (A + (1 - T + C) * A ** 3 / 6 + (5 - 18 * T + T ** 2 + 72 * C - 58 * _EP2) * A ** 5 / 120) + 500000.0
    y = _K0 * (M + N * np.tan(phi) * (A ** 2 / 2 + (5 - T + 9 * C + 4 * C ** 2) * A ** 4 / 24
                                       + (61 - 58 * T + T ** 2 + 600 * C - 330 * _EP2) * A ** 6 / 720))
    if not north:
        y = y + 10000000.0
    return np.c_[x, y]


def utm_inverse(x, y, zone: str):
    num, north = parse_zone(zone)
    lon0 = math.radians(-183 + 6 * num)
    x = np.asarray(x) - 500000.0
    y = np.asarray(y) - (0.0 if north else 10000000.0)
    e4, e6 = _E2 ** 2, _E2 ** 3
    M = y / _K0
    mu = M / (_A * (1 - _E2 / 4 - 3 * e4 / 64 - 5 * e6 / 256))
    e1 = (1 - math.sqrt(1 - _E2)) / (1 + math.sqrt(1 - _E2))
    phi1 = (mu + (3 * e1 / 2 - 27 * e1 ** 3 / 32) * np.sin(2 * mu) + (21 * e1 ** 2 / 16 - 55 * e1 ** 4 / 32) * np.sin(4 * mu)
            + (151 * e1 ** 3 / 96) * np.sin(6 * mu) + (1097 * e1 ** 4 / 512) * np.sin(8 * mu))
    N1 = _A / np.sqrt(1 - _E2 * np.sin(phi1) ** 2)
    T1 = np.tan(phi1) ** 2
    C1 = _EP2 * np.cos(phi1) ** 2
    R1 = _A * (1 - _E2) / (1 - _E2 * np.sin(phi1) ** 2) ** 1.5
    D = x / (N1 * _K0)
    lat = phi1 - (N1 * np.tan(phi1) / R1) * (D ** 2 / 2 - (5 + 3 * T1 + 10 * C1 - 4 * C1 ** 2 - 9 * _EP2) * D ** 4 / 24
                                           + (61 + 90 * T1 + 298 * C1 + 45 * T1 ** 2 - 252 * _EP2 - 3 * C1 ** 2) * D ** 6 / 720)
    lon = lon0 + (D - (1 + 2 * T1 + C1) * D ** 3 / 6 + (5 - 2 * C1 + 28 * T1 - 3 * C1 ** 2 + 8 * _EP2 + 24 * T1 ** 2) * D ** 5 / 120) / np.cos(phi1)
    return np.c_[np.degrees(lon), np.degrees(lat)]


class ViewTransform:
    """Maps a mesh's own coordinates to Web Mercator and back.  Planar meshes without a UTM zone are placed in
    a box of the unit square (no basemap)."""

    def __init__(self, xy, geographic: bool, utm_zone: str | None = None):
        self.geographic, self.utm = geographic, utm_zone
        self.georef = geographic or utm_zone is not None
        if not self.georef:
            lo, hi = xy.min(0), xy.max(0)
            self.lo, self.span = lo, max(float((hi - lo).max()), 1e-12)

    def to_merc(self, xy):
        if self.geographic:
            return lonlat_to_merc(xy[:, 0], xy[:, 1])
        if self.utm:
            ll = utm_inverse(xy[:, 0], xy[:, 1], self.utm)
            return lonlat_to_merc(ll[:, 0], ll[:, 1])
        u = (xy - self.lo) / self.span
        return np.c_[0.4 + 0.2 * u[:, 0], 0.6 - 0.2 * u[:, 1]]

    def from_merc(self, m):
        m = np.asarray(m, float).reshape(-1, 2)
        if self.geographic:
            return merc_to_lonlat(m[:, 0], m[:, 1])
        if self.utm:
            ll = merc_to_lonlat(m[:, 0], m[:, 1])
            return utm_forward(ll[:, 0], ll[:, 1], self.utm)
        return np.c_[self.lo[0] + (m[:, 0] - 0.4) / 0.2 * self.span, self.lo[1] + (0.6 - m[:, 1]) / 0.2 * self.span]

    def lonlat(self, xy):
        if self.geographic:
            return xy
        if self.utm:
            return utm_inverse(xy[:, 0], xy[:, 1], self.utm)
        return None


# ----------------------------------------------------------------------------- coordinate reference systems of data
US_FOOT = 1200.0 / 3937.0
FOOT = 0.3048


def _meridian_arc(phi):
    e4, e6 = _E2 ** 2, _E2 ** 3
    return _A * ((1 - _E2 / 4 - 3 * e4 / 64 - 5 * e6 / 256) * phi - (3 * _E2 / 8 + 3 * e4 / 32 + 45 * e6 / 1024) * np.sin(2 * phi)
                 + (15 * e4 / 256 + 45 * e6 / 1024) * np.sin(4 * phi) - (35 * e6 / 3072) * np.sin(6 * phi))


def tm_forward(lon, lat, lon0, k0=_K0, fe=500000.0, fn=0.0, lat0=0.0):
    """Ellipsoidal transverse Mercator (WGS84/GRS80), metres.  UTM is lon0 = zone centre, k0 = 0.9996."""
    phi, lam = np.radians(lat), np.radians(lon)
    N = _A / np.sqrt(1 - _E2 * np.sin(phi) ** 2)
    T = np.tan(phi) ** 2
    C = _EP2 * np.cos(phi) ** 2
    A = np.cos(phi) * (lam - math.radians(lon0))
    e4, e6 = _E2 ** 2, _E2 ** 3
    M = _A * ((1 - _E2 / 4 - 3 * e4 / 64 - 5 * e6 / 256) * phi - (3 * _E2 / 8 + 3 * e4 / 32 + 45 * e6 / 1024) * np.sin(2 * phi)
              + (15 * e4 / 256 + 45 * e6 / 1024) * np.sin(4 * phi) - (35 * e6 / 3072) * np.sin(6 * phi))
    x = k0 * N * (A + (1 - T + C) * A ** 3 / 6 + (5 - 18 * T + T ** 2 + 72 * C - 58 * _EP2) * A ** 5 / 120) + fe
    y = k0 * (M - _meridian_arc(math.radians(lat0)) + N * np.tan(phi) * (A ** 2 / 2 + (5 - T + 9 * C + 4 * C ** 2) * A ** 4 / 24
                                       + (61 - 58 * T + T ** 2 + 600 * C - 330 * _EP2) * A ** 6 / 720)) + fn
    return np.c_[x, y]


def tm_inverse(x, y, lon0, k0=_K0, fe=500000.0, fn=0.0, lat0=0.0):
    x = np.asarray(x, float) - fe
    y = np.asarray(y, float) - fn
    e4, e6 = _E2 ** 2, _E2 ** 3
    mu = (_meridian_arc(math.radians(lat0)) + y / k0) / (_A * (1 - _E2 / 4 - 3 * e4 / 64 - 5 * e6 / 256))
    e1 = (1 - math.sqrt(1 - _E2)) / (1 + math.sqrt(1 - _E2))
    phi1 = (mu + (3 * e1 / 2 - 27 * e1 ** 3 / 32) * np.sin(2 * mu) + (21 * e1 ** 2 / 16 - 55 * e1 ** 4 / 32) * np.sin(4 * mu)
            + (151 * e1 ** 3 / 96) * np.sin(6 * mu) + (1097 * e1 ** 4 / 512) * np.sin(8 * mu))
    N1 = _A / np.sqrt(1 - _E2 * np.sin(phi1) ** 2)
    T1 = np.tan(phi1) ** 2
    C1 = _EP2 * np.cos(phi1) ** 2
    R1 = _A * (1 - _E2) / (1 - _E2 * np.sin(phi1) ** 2) ** 1.5
    D = x / (N1 * k0)
    lat = phi1 - (N1 * np.tan(phi1) / R1) * (D ** 2 / 2 - (5 + 3 * T1 + 10 * C1 - 4 * C1 ** 2 - 9 * _EP2) * D ** 4 / 24
                                           + (61 + 90 * T1 + 298 * C1 + 45 * T1 ** 2 - 252 * _EP2 - 3 * C1 ** 2) * D ** 6 / 720)
    lon = math.radians(lon0) + (D - (1 + 2 * T1 + C1) * D ** 3 / 6
                                + (5 - 2 * C1 + 28 * T1 - 3 * C1 ** 2 + 8 * _EP2 + 24 * T1 ** 2) * D ** 5 / 120) / np.cos(phi1)
    return np.c_[np.degrees(lon), np.degrees(lat)]


def _lcc_params(lat1, lat2, lat0):
    e = math.sqrt(_E2)
    def m(p):
        return math.cos(p) / math.sqrt(1 - _E2 * math.sin(p) ** 2)
    def t(p):
        return math.tan(math.pi / 4 - p / 2) / ((1 - e * math.sin(p)) / (1 + e * math.sin(p))) ** (e / 2)
    p1, p2, p0 = map(math.radians, (lat1, lat2, lat0))
    n = (math.log(m(p1)) - math.log(m(p2))) / (math.log(t(p1)) - math.log(t(p2))) if abs(p1 - p2) > 1e-12 else math.sin(p1)
    F = m(p1) / (n * t(p1) ** n)
    return n, F, _A * F * t(p0) ** n, e


def lcc_forward(lon, lat, lon0, lat1, lat2, lat0, fe=0.0, fn=0.0):
    """Lambert conformal conic with two standard parallels (Snyder 1987), metres."""
    n, F, rho0, e = _lcc_params(lat1, lat2, lat0)
    phi = np.radians(lat)
    t = np.tan(np.pi / 4 - phi / 2) / ((1 - e * np.sin(phi)) / (1 + e * np.sin(phi))) ** (e / 2)
    rho = _A * F * t ** n
    th = n * np.radians(np.asarray(lon) - lon0)
    return np.c_[fe + rho * np.sin(th), fn + rho0 - rho * np.cos(th)]


def lcc_inverse(x, y, lon0, lat1, lat2, lat0, fe=0.0, fn=0.0):
    n, F, rho0, e = _lcc_params(lat1, lat2, lat0)
    dx, dy = np.asarray(x, float) - fe, rho0 - (np.asarray(y, float) - fn)
    rho = np.sign(n) * np.hypot(dx, dy)
    th = np.arctan2(np.sign(n) * dx, np.sign(n) * dy)
    t = (rho / (_A * F)) ** (1 / n)
    phi = np.pi / 2 - 2 * np.arctan(t)
    for _ in range(8):
        phi = np.pi / 2 - 2 * np.arctan(t * ((1 - e * np.sin(phi)) / (1 + e * np.sin(phi))) ** (e / 2))
    return np.c_[np.degrees(th / n) + lon0, np.degrees(phi)]


class CRS:
    """A coordinate reference system this package can convert: geographic (longitude, latitude), transverse
    Mercator (UTM zones and transverse-Mercator state planes) or Web Mercator.  Horizontal datums NAD83,
    NAD83(2011) and WGS84 are treated as the same (they differ by about 1 to 2 metres in the United States)."""

    def __init__(self, kind, label, lon0=None, k0=None, fe=0.0, fn=0.0, unit=1.0, datum="WGS84", epsg=None,
                 lat0=0.0, lat1=None, lat2=None):
        self.kind, self.label, self.lon0, self.k0, self.fe, self.fn = kind, label, lon0, k0, fe, fn
        self.unit, self.datum, self.epsg = unit, datum, epsg
        self.lat0, self.lat1, self.lat2 = lat0, lat1, lat2

    def __repr__(self):
        return f"CRS({self.label})"

    def same_as(self, other):
        if other is None or self.kind != other.kind:
            return False
        if self.kind in ("tm", "lcc"):
            a = (self.lon0, self.k0 or 0, self.fe, self.fn, self.unit, self.lat0, self.lat1 or 0, self.lat2 or 0)
            b = (other.lon0, other.k0 or 0, other.fe, other.fn, other.unit, other.lat0, other.lat1 or 0, other.lat2 or 0)
            return all(abs(u - v) < 1e-9 for u, v in zip(a, b))
        return True

    def to_lonlat(self, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        if self.kind == "geographic":
            return np.c_[x, y]
        if self.kind == "webmercator":
            R = 6378137.0
            return np.c_[np.degrees(x * self.unit / R), np.degrees(2 * np.arctan(np.exp(y * self.unit / R)) - math.pi / 2)]
        if self.kind == "lcc":
            return lcc_inverse(x * self.unit, y * self.unit, self.lon0, self.lat1, self.lat2, self.lat0, self.fe, self.fn)
        return tm_inverse(x * self.unit, y * self.unit, self.lon0, self.k0, self.fe, self.fn, self.lat0)

    def from_lonlat(self, lon, lat):
        lon, lat = np.asarray(lon, float), np.asarray(lat, float)
        if self.kind == "geographic":
            return np.c_[lon, lat]
        if self.kind == "webmercator":
            R = 6378137.0
            lat = np.clip(lat, -MAX_LAT, MAX_LAT)
            return np.c_[R * np.radians(lon), R * np.log(np.tan(math.pi / 4 + np.radians(lat) / 2))] / self.unit
        if self.kind == "lcc":
            return lcc_forward(lon, lat, self.lon0, self.lat1, self.lat2, self.lat0, self.fe, self.fn) / self.unit
        return tm_forward(lon, lat, self.lon0, self.k0, self.fe, self.fn, self.lat0) / self.unit

    # -- constructors
    @staticmethod
    def geographic(datum="WGS84", epsg=4326):
        return CRS("geographic", f"geographic longitude/latitude ({datum})", datum=datum, epsg=epsg)

    @staticmethod
    def utm(zone, north=True, datum="WGS84", epsg=None, unit=1.0):
        lon0 = -183.0 + 6 * zone
        return CRS("tm", f"UTM zone {zone}{'N' if north else 'S'} ({datum})" + ("" if unit == 1 else " in feet"),
                   lon0, 0.9996, 500000.0 / unit * unit, 0.0 if north else 10000000.0, unit, datum, epsg)

    @staticmethod
    def parse(text):
        """From a short user string: 'EPSG:26918', '26918', 'utm 18N', '18N', 'geographic', 'webmercator',
        or a well-known-text (WKT) definition."""
        t = str(text).strip()
        if not t:
            return None
        low = t.lower()
        if low.startswith(("projcs", "geogcs", "projcrs", "geogcrs", "geodcrs", "compd_cs", "compoundcrs", "boundcrs")):
            return CRS.from_wkt(t)
        m = re.match(r"^(?:epsg:?\s*)?(\d{4,6})$", low)
        if m:
            return CRS.from_epsg(int(m.group(1)))
        m = re.match(r"^(?:utm\s*(?:zone)?\s*)?(\d{1,2})\s*([ns])$", low)
        if m:
            return CRS.utm(int(m.group(1)), m.group(2) == "n")
        if low in ("geographic", "lonlat", "lon/lat", "wgs84", "nad83", "4326"):
            return CRS.geographic()
        if low in ("webmercator", "web mercator", "3857"):
            return CRS("webmercator", "Web Mercator (EPSG:3857)", epsg=3857)
        raise ValueError(f"cannot read the coordinate system {text!r}; give e.g. EPSG:26918, 'utm 18N' or 'geographic'")

    @staticmethod
    def from_epsg(code):
        code = int(code)
        if code in (4326, 4979, 4030):
            return CRS.geographic("WGS84", code)
        if code in (4269, 4152, 6318, 4759, 6783, 4617):
            return CRS.geographic("NAD83", code)
        if code in (3857, 900913, 3785, 102100, 102113):
            return CRS("webmercator", f"Web Mercator (EPSG:{code})", epsg=code)
        if 32601 <= code <= 32660:
            return CRS.utm(code - 32600, True, "WGS84", code)
        if 32701 <= code <= 32760:
            return CRS.utm(code - 32700, False, "WGS84", code)
        if 26901 <= code <= 26923:
            return CRS.utm(code - 26900, True, "NAD83", code)
        if 6330 <= code <= 6348:
            return CRS.utm(code - 6329, True, "NAD83(2011)", code)
        if code in (6328, 6329):
            return CRS.utm(code - 6269, True, "NAD83(2011)", code)
        if 3740 <= code <= 3759:
            return CRS.utm(code - 3730, True, "NAD83(HARN)", code)
        if 26703 <= code <= 26722:
            return CRS.utm(code - 26700, True, "NAD27", code)
        raise ValueError(f"EPSG:{code} is not supported here (geographic, UTM and Web Mercator are); "
                         "reproject the file to one of those, or state its coordinate system")

    @staticmethod
    def from_wkt(wkt):
        """Read a .prj file or other well-known-text (WKT 1 or 2) definition."""
        w = wkt.replace("\n", " ")
        low = w.lower()
        m = re.search(r'(?:authority|id)\s*\[\s*"epsg"\s*,\s*"?(\d+)"?\s*\]\s*\]\s*$', low)
        if m:
            try:
                return CRS.from_epsg(int(m.group(1)))
            except ValueError:
                pass
        datum = "NAD83" if "nad83" in low or "north_american_1983" in low or "north american datum 1983" in low else (
            "NAD27" if "nad27" in low or "1927" in low else "WGS84")
        is_proj = low.startswith(("projcs", "projcrs")) or "projcs[" in low or "projcrs[" in low
        if not is_proj:
            return CRS.geographic(datum, None)
        if "mercator_auxiliary_sphere" in low or "pseudo-mercator" in low or "pseudo mercator" in low or "popular visualisation" in low:
            return CRS("webmercator", "Web Mercator", epsg=3857)
        is_tm = "transverse_mercator" in low or "transverse mercator" in low
        is_lcc = "lambert_conformal_conic" in low or "lambert conic conformal" in low or "lambert conformal conic" in low
        name = re.search(r'proj(?:cs|crs)\s*\[\s*"([^"]+)"', w, re.I)
        label = (name.group(1) if name else "projected").replace("_", " ")
        if not (is_tm or is_lcc):
            raise ValueError(f"projection {label!r} is not supported (transverse Mercator, Lambert conformal conic, UTM, "
                             "geographic and Web Mercator are); reproject the file first")

        def par(*names):
            for n in names:
                mm = re.search(r'parameter\s*\[\s*"' + n + r'"\s*,\s*([-+0-9.eE]+)', w, re.I)
                if mm:
                    return float(mm.group(1))
            return None
        lon0 = par("central_meridian", "longitude of natural origin", "longitude_of_origin", "longitude of false origin")
        k0 = par("scale_factor", "scale factor at natural origin")
        fe = par("false_easting", "false easting", "easting at false origin") or 0.0
        fn = par("false_northing", "false northing", "northing at false origin") or 0.0
        lat0 = par("latitude_of_origin", "latitude of natural origin", "latitude of false origin") or 0.0
        um = re.findall(r'(?:unit|lengthunit)\s*\[\s*"([^"]+)"\s*,\s*([-+0-9.eE]+)', w, re.I)
        unit = 1.0
        for uname, val in um:
            if "degree" not in uname.lower() and "radian" not in uname.lower():
                unit = float(val)
        suffix = "" if unit == 1 else (" in US survey feet" if abs(unit - US_FOOT) < 1e-9 else f" (unit {unit:g} m)")
        if is_lcc:
            lat1 = par("standard_parallel_1", "latitude of 1st standard parallel")
            lat2 = par("standard_parallel_2", "latitude of 2nd standard parallel")
            if lon0 is None or lat1 is None:
                raise ValueError("Lambert conformal conic definition without central meridian or standard parallels")
            return CRS("lcc", label + suffix, lon0, None, fe * unit, fn * unit, unit, datum, None, lat0, lat1,
                       lat2 if lat2 is not None else lat1)
        if lon0 is None or k0 is None:
            raise ValueError("transverse Mercator definition without central meridian or scale factor")
        return CRS("tm", label + suffix, lon0, k0, fe * unit, fn * unit, unit, datum, None, lat0)

    @staticmethod
    def from_geokeys(keys, ascii_params=""):
        """From GeoTIFF GeoKeys (a dict key id -> value)."""
        model = keys.get(1024)
        unit = {9001: 1.0, 9002: FOOT, 9003: US_FOOT}.get(keys.get(3076, 9001), 1.0)
        pcs = keys.get(3072)
        if model == 2 or (model is None and pcs is None and keys.get(2048)):
            g = keys.get(2048, 4326)
            try:
                return CRS.from_epsg(g)
            except ValueError:
                return CRS.geographic("WGS84" if g == 4326 else "NAD83", g)
        if pcs and pcs != 32767:
            c = CRS.from_epsg(pcs)
            return c
        if keys.get(3075) == 1:                         # user-defined transverse Mercator
            lon0 = keys.get(3088, keys.get(3080))
            k0 = keys.get(3092, 1.0)
            return CRS("tm", "transverse Mercator (from GeoTIFF keys)", lon0, k0, keys.get(3082, 0.0) * unit,
                       keys.get(3083, 0.0) * unit, unit, "WGS84", None, keys.get(3081, keys.get(3089, 0.0)))
        if keys.get(3075) == 8:                         # user-defined Lambert conformal conic, two parallels
            return CRS("lcc", "Lambert conformal conic (from GeoTIFF keys)", keys.get(3084, keys.get(3088)), None,
                       keys.get(3086, 0.0) * unit, keys.get(3087, 0.0) * unit, unit, "NAD83", None,
                       keys.get(3085, 0.0), keys.get(3078), keys.get(3079, keys.get(3078)))
        m = re.search(r"utm[ _]zone[ _](\d{1,2})\s*([ns])", ascii_params.lower())
        if m:
            return CRS.utm(int(m.group(1)), m.group(2) == "n")
        raise ValueError("the GeoTIFF's coordinate system could not be read; state it (e.g. EPSG:26918)")


def mesh_crs(view: "ViewTransform"):
    """The CRS of a mesh as the viewer knows it."""
    if view.geographic:
        return CRS.geographic()
    if view.utm:
        zone, north = parse_zone(view.utm)
        return CRS.utm(zone, north)
    return None
