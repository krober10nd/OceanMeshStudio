"""Coordinate helpers for the viewer: Web Mercator (unit square, y down) and UTM on the WGS84 ellipsoid.

Author: Keith Roberts.
"""
from __future__ import annotations

import math
import re

import numpy as np

MAX_LAT = 85.05112878          # where web map tiles end
POLE_LAT = 89.9999               # the farthest place drawn on the map's plane, which cannot reach a pole


def lonlat_to_merc(lon, lat):
    lat = np.clip(lat, -POLE_LAT, POLE_LAT)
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
    """Maps a mesh's own coordinates to Web Mercator and back.  A planar mesh is placed on the map through its
    coordinate system (any CRS.parse accepts: a UTM zone, an EPSG code, CPP, a .prj file); without one it is put
    in a box of the unit square (no basemap).  `utm` keeps the text the system was given as."""

    def __init__(self, xy, geographic: bool, utm_zone=None):
        self.geographic = geographic
        self.crs = None
        if not geographic and utm_zone:
            self.crs = utm_zone if isinstance(utm_zone, CRS) else CRS.parse(utm_zone)
        self.utm = (self.crs.spec() if isinstance(utm_zone, CRS) else utm_zone) if self.crs is not None else None
        self.georef = geographic or self.crs is not None
        if not self.georef:
            lo, hi = xy.min(0), xy.max(0)
            self.lo, self.span = lo, max(float((hi - lo).max()), 1e-12)

    def to_merc(self, xy):
        if self.geographic:
            return lonlat_to_merc(xy[:, 0], xy[:, 1])
        if self.crs is not None:
            ll = self.crs.to_lonlat(xy[:, 0], xy[:, 1])
            return lonlat_to_merc(ll[:, 0], ll[:, 1])
        u = (xy - self.lo) / self.span
        return np.c_[0.4 + 0.2 * u[:, 0], 0.6 - 0.2 * u[:, 1]]

    def from_merc(self, m):
        m = np.asarray(m, float).reshape(-1, 2)
        if self.geographic:
            return merc_to_lonlat(m[:, 0], m[:, 1])
        if self.crs is not None:
            ll = merc_to_lonlat(m[:, 0], m[:, 1])
            return self.crs.from_lonlat(ll[:, 0], ll[:, 1])
        return np.c_[self.lo[0] + (m[:, 0] - 0.4) / 0.2 * self.span, self.lo[1] + (0.6 - m[:, 1]) / 0.2 * self.span]

    def lonlat(self, xy):
        if self.geographic:
            return xy
        if self.crs is not None:
            return self.crs.to_lonlat(xy[:, 0], xy[:, 1])
        return None


def plane_table(crs, box, n=97):
    """A coordinate system's plane as a table for the viewer: ((x0, y0, x1, y1), (n, n, 2) metres, y downward) over a box in Web
    Mercator coordinates widened round the given one as far as the system stays orderly there; None when it is not even there."""
    x0, y0, x1, y1 = box
    w = max(x1 - x0, y1 - y0, 1e-5)
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    for grow in (2.0, 1.0, 0.5, 0.25, 0.1):
        half = [(x1 - x0) / 2 + min(grow * w, 0.12), (y1 - y0) / 2 + min(grow * w, 0.12)]
        X, Y = np.meshgrid(np.linspace(cx - half[0], cx + half[0], n), np.linspace(cy - half[1], cy + half[1], n))
        ll = merc_to_lonlat(X.ravel(), Y.ravel())
        with np.errstate(all="ignore"):
            P = np.asarray(crs.from_lonlat(ll[:, 0], ll[:, 1]), float).reshape(n, n, 2) * float(crs.unit or 1.0)
        P[:, :, 1] *= -1.0
        if not np.isfinite(P).all():
            continue
        a, b = np.diff(P, axis=1)[:-1], np.diff(P, axis=0)[:, :-1]
        J = a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]
        k = J * np.cosh(math.pi * (1 - 2 * Y[:-1, :-1])) ** 2                  # area of a cell against the ground
        if (J > 0).all() and k.max() < 12 * k.min():
            return (cx - half[0], cy - half[1], cx + half[0], cy + half[1]), P - P[n // 2, n // 2]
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


def _wrap(lon):
    return (np.asarray(lon, float) + 180.0) % 360.0 - 180.0


def _q(phi):
    e = math.sqrt(_E2); sp = np.sin(phi)
    return (1 - _E2) * (sp / (1 - _E2 * sp ** 2) - np.log((1 - e * sp) / (1 + e * sp)) / (2 * e))


def _m(phi):
    return np.cos(phi) / np.sqrt(1 - _E2 * np.sin(phi) ** 2)


def _t(phi):
    e = math.sqrt(_E2); sp = np.sin(phi)
    return np.tan(np.pi / 4 - phi / 2) / ((1 - e * sp) / (1 + e * sp)) ** (e / 2)


def _phi_from_t(t):
    e = math.sqrt(_E2)
    phi = np.pi / 2 - 2 * np.arctan(t)
    for _ in range(10):
        sp = np.sin(phi)
        phi = np.pi / 2 - 2 * np.arctan(t * ((1 - e * sp) / (1 + e * sp)) ** (e / 2))
    return phi


def _aea_params(lat1, lat2, lat0):
    p1, p2, p0 = map(math.radians, (lat1, lat2, lat0))
    m1, m2, q1, q2, q0 = float(_m(p1)), float(_m(p2)), float(_q(p1)), float(_q(p2)), float(_q(p0))
    n = (m1 ** 2 - m2 ** 2) / (q2 - q1) if abs(p1 - p2) > 1e-12 else math.sin(p1)
    C = m1 ** 2 + n * q1
    return n, C, _A * math.sqrt(C - n * q0) / n


def aea_forward(lon, lat, lon0, lat1, lat2, lat0, fe=0.0, fn=0.0):
    """Albers equal-area conic on the ellipsoid (Snyder 1987, eqs 14-3 to 14-6), metres."""
    n, C, rho0 = _aea_params(lat1, lat2, lat0)
    rho = _A * np.sqrt(C - n * _q(np.radians(lat))) / n
    th = n * np.radians(_wrap(np.asarray(lon, float) - lon0))
    return np.c_[fe + rho * np.sin(th), fn + rho0 - rho * np.cos(th)]


def aea_inverse(x, y, lon0, lat1, lat2, lat0, fe=0.0, fn=0.0):
    n, C, rho0 = _aea_params(lat1, lat2, lat0)
    dx, dy = np.asarray(x, float) - fe, rho0 - (np.asarray(y, float) - fn)
    rho = np.hypot(dx, dy)
    th = np.arctan2(np.sign(n) * dx, np.sign(n) * dy)
    q = (C - (rho * n / _A) ** 2) / n
    e = math.sqrt(_E2)
    phi = np.arcsin(np.clip(q / 2, -1, 1))
    for _ in range(12):                              # Snyder eq. 3-16
        sp = np.sin(phi)
        phi = phi + (1 - _E2 * sp ** 2) ** 2 / (2 * np.cos(phi)) * (
            q / (1 - _E2) - sp / (1 - _E2 * sp ** 2) + np.log((1 - e * sp) / (1 + e * sp)) / (2 * e))
    return np.c_[_wrap(lon0 + np.degrees(th / n)), np.degrees(phi)]


def _ps_scale(lat_ts, k0):
    """rho = scale * t for polar stereographic: from the latitude of true scale (variant B) or k0 (variant A)."""
    e = math.sqrt(_E2)
    if lat_ts is not None and abs(abs(lat_ts) - 90) > 1e-9:
        pc = math.radians(abs(lat_ts))
        return _A * float(_m(pc)) / float(_t(pc))
    return 2 * _A * (k0 or 1.0) / math.sqrt((1 + e) ** (1 + e) * (1 - e) ** (1 - e))


def ps_forward(lon, lat, lon0, north=True, lat_ts=None, k0=None, fe=0.0, fn=0.0):
    """Polar stereographic on the ellipsoid (Snyder 1987, eqs 21-33 to 21-38), metres."""
    sgn = 1.0 if north else -1.0
    t = _t(sgn * np.radians(np.asarray(lat, float)))
    rho = _ps_scale(lat_ts, k0) * t
    lam = np.radians(np.asarray(lon, float) - lon0)
    return np.c_[fe + rho * np.sin(lam), fn - sgn * rho * np.cos(lam)]


def ps_inverse(x, y, lon0, north=True, lat_ts=None, k0=None, fe=0.0, fn=0.0):
    sgn = 1.0 if north else -1.0
    dx, dy = np.asarray(x, float) - fe, np.asarray(y, float) - fn
    t = np.hypot(dx, dy) / _ps_scale(lat_ts, k0)
    phi = sgn * _phi_from_t(t)
    lam = np.arctan2(dx, -sgn * dy)
    return np.c_[_wrap(lon0 + np.degrees(lam)), np.degrees(phi)]


def merc_forward(lon, lat, lon0=0.0, k0=1.0, fe=0.0, fn=0.0):
    """Mercator on the ellipsoid (Snyder 1987, eqs 7-6 and 7-7), metres; k0 from a latitude of true scale for 2SP."""
    lat = np.asarray(lat, float)
    phi = np.radians(np.where((lat > -90.0) & (lat < 90.0), lat, np.nan))
    return np.c_[fe + _A * k0 * np.radians(np.asarray(lon, float) - lon0), fn - _A * k0 * np.log(_t(phi))]


def merc_inverse(x, y, lon0=0.0, k0=1.0, fe=0.0, fn=0.0):
    t = np.exp(-(np.asarray(y, float) - fn) / (_A * k0))
    return np.c_[_wrap(lon0 + np.degrees((np.asarray(x, float) - fe) / (_A * k0))), np.degrees(_phi_from_t(t))]


CPP_RADIUS = 6378206.4       # the Earth radius ADCIRC uses for its CPP (equidistant cylindrical) projection


def cpp_forward(lon, lat, lon0, lat0):
    """ADCIRC's CPP projection: x = R (lon - lon0) cos(lat0), y = R lat (radians), R = 6378206.4 m."""
    return np.c_[CPP_RADIUS * np.radians(np.asarray(lon, float) - lon0) * math.cos(math.radians(lat0)),
                 CPP_RADIUS * np.radians(np.asarray(lat, float))]


def cpp_inverse(x, y, lon0, lat0):
    return np.c_[lon0 + np.degrees(np.asarray(x, float) / (CPP_RADIUS * math.cos(math.radians(lat0)))),
                 np.degrees(np.asarray(y, float) / CPP_RADIUS)]


def _pyproj():
    try:
        import pyproj
        return pyproj
    except Exception:
        return None


class CRS:
    """A coordinate reference system this package can convert: geographic (longitude, latitude), transverse
    Mercator (UTM zones and transverse-Mercator state planes) or Web Mercator.  Horizontal datums NAD83,
    NAD83(2011) and WGS84 are treated as the same (they differ by about 1 to 2 metres in the United States)."""

    KINDS = ("geographic", "webmercator", "tm", "lcc", "aea", "ps", "merc", "cpp", "pyproj")

    def __init__(self, kind, label, lon0=None, k0=None, fe=0.0, fn=0.0, unit=1.0, datum="WGS84", epsg=None,
                 lat0=0.0, lat1=None, lat2=None, north=True, text=None, proj=None):
        self.kind, self.label, self.lon0, self.k0, self.fe, self.fn = kind, label, lon0, k0, fe, fn
        self.unit, self.datum, self.epsg = unit, datum, epsg
        self.lat0, self.lat1, self.lat2, self.north = lat0, lat1, lat2, north
        self.text = text                       # how the user gave it (kept to save and reload the choice)
        self._proj = proj                      # pyproj CRS for kind "pyproj"
        self._tr = None

    @property
    def projected(self):
        return self.kind != "geographic"

    def spec(self):
        """A short string that CRS.parse reads back to this system."""
        if self.text:
            return self.text
        if self.epsg:
            return f"EPSG:{self.epsg}"
        if self.kind == "geographic":
            return "geographic"
        if self.kind == "cpp":
            return f"cpp {self.lon0:g} {self.lat0:g}"
        if self.kind == "tm" and self.k0 == 0.9996 and abs(self.fe - 500000) < 1e-6 and self.unit == 1.0:
            return f"utm {int(round((self.lon0 + 183) / 6))}{'N' if self.fn == 0 else 'S'}"
        raise ValueError("this coordinate system has no short form")

    def __repr__(self):
        return f"CRS({self.label})"

    def same_as(self, other):
        if other is None or self.kind != other.kind:
            return False
        if self.kind == "pyproj":
            return bool(self._proj == other._proj)
        if self.kind in ("tm", "lcc", "aea", "ps", "merc", "cpp"):
            a = (self.lon0 or 0, self.k0 or 0, self.fe, self.fn, self.unit, self.lat0 or 0, self.lat1 or 0, self.lat2 or 0)
            b = (other.lon0 or 0, other.k0 or 0, other.fe, other.fn, other.unit, other.lat0 or 0, other.lat1 or 0, other.lat2 or 0)
            return self.north == other.north and all(abs(u - v) < 1e-9 for u, v in zip(a, b))
        return True

    def _transformers(self):
        if self._tr is None:
            pp = _pyproj()
            to_ll = pp.Transformer.from_crs(self._proj, "EPSG:4326", always_xy=True)
            from_ll = pp.Transformer.from_crs("EPSG:4326", self._proj, always_xy=True)
            self._tr = (to_ll, from_ll)
        return self._tr

    def to_lonlat(self, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        if self.kind == "geographic":
            return np.c_[x, y]
        if self.kind == "webmercator":
            R = 6378137.0
            return np.c_[np.degrees(x * self.unit / R), np.degrees(2 * np.arctan(np.exp(y * self.unit / R)) - math.pi / 2)]
        if self.kind == "lcc":
            return lcc_inverse(x * self.unit, y * self.unit, self.lon0, self.lat1, self.lat2, self.lat0, self.fe, self.fn)
        if self.kind == "aea":
            return aea_inverse(x * self.unit, y * self.unit, self.lon0, self.lat1, self.lat2, self.lat0, self.fe, self.fn)
        if self.kind == "ps":
            return ps_inverse(x * self.unit, y * self.unit, self.lon0, self.north, self.lat1, self.k0, self.fe, self.fn)
        if self.kind == "merc":
            return merc_inverse(x * self.unit, y * self.unit, self.lon0 or 0.0, self.k0 or 1.0, self.fe, self.fn)
        if self.kind == "cpp":
            return cpp_inverse(x, y, self.lon0, self.lat0)
        if self.kind == "pyproj":
            lo, la = self._transformers()[0].transform(x, y)
            return np.c_[lo, la]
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
        if self.kind == "aea":
            return aea_forward(lon, lat, self.lon0, self.lat1, self.lat2, self.lat0, self.fe, self.fn) / self.unit
        if self.kind == "ps":
            return ps_forward(lon, lat, self.lon0, self.north, self.lat1, self.k0, self.fe, self.fn) / self.unit
        if self.kind == "merc":
            return merc_forward(lon, lat, self.lon0 or 0.0, self.k0 or 1.0, self.fe, self.fn) / self.unit
        if self.kind == "cpp":
            return cpp_forward(lon, lat, self.lon0, self.lat0)
        if self.kind == "pyproj":
            x, y = self._transformers()[1].transform(lon, lat)
            return np.c_[x, y]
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
    def cpp(lon0, lat0):
        return CRS("cpp", f"CPP (equidistant cylindrical, ADCIRC) about {lon0:g}, {lat0:g}", lon0=float(lon0),
                   lat0=float(lat0), text=f"cpp {float(lon0):g} {float(lat0):g}")

    @staticmethod
    def _via_pyproj(text):
        pp = _pyproj()
        if pp is None:
            return None
        try:
            c = pp.CRS.from_user_input(text)
        except Exception:
            return None
        if c.is_geographic:
            return CRS.geographic(c.datum.name if c.datum else "WGS84", c.to_epsg())
        unit = 1.0                              # metres per native unit (US survey feet for EPSG:2263, say)
        try:
            unit = float(c.axis_info[0].unit_conversion_factor or 1.0)
        except Exception:
            pass
        return CRS("pyproj", f"{c.name} (pyproj)", epsg=c.to_epsg(), proj=c, unit=unit,
                   text=(f"EPSG:{c.to_epsg()}" if c.to_epsg() else c.to_wkt()))

    @staticmethod
    def parse(text):
        """From a short user string: 'EPSG:26918', '26918', 'utm 18N', '18N', 'geographic', 'webmercator',
        or a well-known-text (WKT) definition."""
        if isinstance(text, CRS):
            return text
        t = str(text).strip()
        if not t:
            return None
        low = t.lower()
        if low.endswith(".prj"):
            from pathlib import Path
            return CRS.from_wkt(Path(t).expanduser().read_text(errors="replace"))
        m = re.match(r"^cpp[\s:,]+([-+0-9.eE]+)[\s,]+([-+0-9.eE]+)$", low)
        if m:
            return CRS.cpp(float(m.group(1)), float(m.group(2)))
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
        c = CRS._via_pyproj(t)
        if c is not None:
            return c
        raise ValueError(f"cannot read the coordinate system {text!r}; give e.g. EPSG:26918, 'utm 18N', "
                         "'cpp -75 38', a .prj file or 'geographic' (install pyproj for any other system)")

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
        if code in _EPSG_BUILTIN:
            kind, label, kw = _EPSG_BUILTIN[code]
            return CRS(kind, f"{label} (EPSG:{code})", epsg=code, **kw)
        c = CRS._via_pyproj(f"EPSG:{code}")
        if c is not None:
            return c
        raise ValueError(f"EPSG:{code} is not built in (geographic, UTM, Web Mercator, World Mercator, the common "
                         "Albers and polar stereographic systems are); install pyproj for any EPSG code, or "
                         "reproject the file")

    @staticmethod
    def from_wkt(wkt):
        """Read a .prj file or other well-known-text (WKT 1 or 2) definition.  A projected system read without an EPSG
        code keeps its WKT as its text, so it can be written out and read back (spec(), projects)."""
        c = CRS._from_wkt(wkt)
        if c is not None and c.kind != "geographic" and not c.text and not c.epsg:
            c.text = " ".join(wkt.split())
        return c

    @staticmethod
    def _from_wkt(wkt):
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
        is_aea = "albers" in low
        is_ps = "polar_stereographic" in low or "polar stereographic" in low or "stereographic_north_pole" in low \
            or "stereographic_south_pole" in low
        is_merc = not is_tm and re.search(r'(projection|method)\s*\[\s*"(mercator(_1sp|_2sp)?|mercator \(variant [ab]\))"', low) is not None
        name = re.search(r'proj(?:cs|crs)\s*\[\s*"([^"]+)"', w, re.I)
        label = (name.group(1) if name else "projected").replace("_", " ")
        if not (is_tm or is_lcc or is_aea or is_ps or is_merc):
            c = CRS._via_pyproj(wkt)
            if c is not None:
                return c
            raise ValueError(f"projection {label!r} is not built in (transverse Mercator, Lambert conformal conic, "
                             "Albers, polar stereographic, Mercator, UTM, geographic and Web Mercator are); install "
                             "pyproj for any other, or reproject the file first")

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
        if is_aea:
            lat1 = par("standard_parallel_1", "latitude of 1st standard parallel")
            lat2 = par("standard_parallel_2", "latitude of 2nd standard parallel")
            if lon0 is None or lat1 is None:
                raise ValueError("Albers definition without central meridian or standard parallels")
            return CRS("aea", label + suffix, lon0, None, fe * unit, fn * unit, unit, datum, None, lat0, lat1,
                       lat2 if lat2 is not None else lat1)
        if is_ps:
            lat_ts = par("standard_parallel_1", "latitude of standard parallel", "latitude_of_true_scale")
            k0 = par("scale_factor", "scale factor at natural origin")
            if lat_ts is None and lat0 and abs(abs(lat0) - 90) > 1e-9:
                lat_ts = lat0                   # WKT 1 (GDAL, ESRI) gives the latitude of true scale as the origin
            ref = lat_ts if lat_ts is not None else (lat0 if lat0 else 90.0)
            north = ref > 0
            return CRS("ps", label + suffix, lon0 or par("straight_vertical_longitude_from_pole",
                                                         "longitude of origin") or 0.0,
                       k0, fe * unit, fn * unit, unit, datum, None, 90.0 if north else -90.0, lat_ts, None, north)
        if is_merc:
            lat_ts = par("standard_parallel_1", "latitude of 1st standard parallel")
            k0 = par("scale_factor", "scale factor at natural origin")
            if k0 is None:
                k0 = float(_m(math.radians(lat_ts))) if lat_ts is not None else 1.0
            return CRS("merc", label + suffix, lon0 or 0.0, k0, fe * unit, fn * unit, unit, datum)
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


_EPSG_BUILTIN = {
    3395: ("merc", "WGS 84 / World Mercator", dict(lon0=0.0, k0=1.0)),
    5070: ("aea", "NAD83 / Conus Albers", dict(lon0=-96.0, lat0=23.0, lat1=29.5, lat2=45.5, datum="NAD83")),
    6350: ("aea", "NAD83(2011) / Conus Albers", dict(lon0=-96.0, lat0=23.0, lat1=29.5, lat2=45.5, datum="NAD83")),
    3338: ("aea", "NAD83 / Alaska Albers", dict(lon0=-154.0, lat0=50.0, lat1=55.0, lat2=65.0, datum="NAD83")),
    6393: ("aea", "NAD83(2011) / Alaska Albers", dict(lon0=-154.0, lat0=50.0, lat1=55.0, lat2=65.0, datum="NAD83")),
    3577: ("aea", "GDA94 / Australian Albers", dict(lon0=132.0, lat0=0.0, lat1=-18.0, lat2=-36.0, datum="GDA94")),
    9473: ("aea", "GDA2020 / Australian Albers", dict(lon0=132.0, lat0=0.0, lat1=-18.0, lat2=-36.0, datum="GDA2020")),
    3031: ("ps", "WGS 84 / Antarctic Polar Stereographic", dict(lon0=0.0, lat0=-90.0, lat1=-71.0, north=False)),
    3976: ("ps", "WGS 84 / NSIDC Sea Ice Polar Stereographic South", dict(lon0=0.0, lat0=-90.0, lat1=-70.0, north=False)),
    3413: ("ps", "WGS 84 / NSIDC Sea Ice Polar Stereographic North", dict(lon0=-45.0, lat0=90.0, lat1=70.0, north=True)),
    3995: ("ps", "WGS 84 / Arctic Polar Stereographic", dict(lon0=0.0, lat0=90.0, lat1=71.0, north=True)),
    32661: ("ps", "WGS 84 / UPS North", dict(lon0=0.0, lat0=90.0, k0=0.994, fe=2000000.0, fn=2000000.0, north=True)),
    32761: ("ps", "WGS 84 / UPS South", dict(lon0=0.0, lat0=-90.0, k0=0.994, fe=2000000.0, fn=2000000.0, north=False)),
}

BUILTIN_EXAMPLES = ("geographic", "utm 18N", "EPSG:26918", "EPSG:5070", "EPSG:3338", "EPSG:3031", "EPSG:3413",
                    "EPSG:3395", "cpp -75 38", "a .prj file")


def mesh_crs(view: "ViewTransform"):
    """The CRS of a mesh as the viewer knows it."""
    if view.geographic:
        return CRS.geographic()
    return view.crs
