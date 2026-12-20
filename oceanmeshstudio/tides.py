"""Tidal forcing for ADCIRC: constituent frequencies, nodal factors and equilibrium arguments for a run, and
tidal elevations on the open boundaries from a global tide model (TPXO), as OceanMesh2D's tide_fac and
tidal_data_to_ob do.

The nodal factors and astronomical arguments follow UTide's ut_FUV and ut_astron (Codiga 2011, from
t_tide's t_vuf and t_astron, Pawlowicz et al. 2002), with UTide's constituent constants as OceanMesh2D carries
them (data/tide_constants.npz).  As in OceanMesh2D: nodal factor and correction averaged over the run, the
astronomical argument at its start, potential amplitude = |Doodson amplitude| x 0.2675.

Author: Keith Roberts.
"""
from __future__ import annotations

import datetime as _dt
from functools import lru_cache
from pathlib import Path

import numpy as np

MAJOR8 = ("M2", "S2", "N2", "K2", "K1", "O1", "Q1", "P1")


@lru_cache(maxsize=1)
def constants():
    return dict(np.load(Path(__file__).parent / "data" / "tide_constants.npz"))


def _datenum(t):
    """MATLAB datenum (days since year 0) of a datetime, as UTide uses.  A time with a time zone (or an ISO text
    ending in Z or +hh:mm) is taken in UTC."""
    if isinstance(t, str):
        t = _dt.datetime.fromisoformat(t.strip().replace("Z", "+00:00"))
    if t.tzinfo is not None:
        t = t.astimezone(_dt.timezone.utc).replace(tzinfo=None)
    return t.toordinal() + 366 + (t - _dt.datetime(t.year, t.month, t.day)).total_seconds() / 86400.0


def astron(jd):
    """UTide ut_astron: [tau s h p np pp] in cycles and their rates (cycles/day) at MATLAB datenums."""
    jd = np.atleast_1d(np.asarray(jd, float))
    d = jd - (_datenum(_dt.datetime(1899, 12, 31, 12)))
    D = d / 10000.0
    args = np.vstack([np.ones_like(jd), d, D * D, D ** 3])
    coef = np.array([[270.434164, 13.1763965268, -0.0000850, 0.000000039],
                     [279.696678, 0.9856473354, 0.00002267, 0.000000000],
                     [334.329556, 0.1114040803, -0.0007739, -0.00000026],
                     [-259.183275, 0.0529539222, -0.0001557, -0.000000050],
                     [281.220844, 0.0000470684, 0.0000339, 0.000000070]])
    astro = np.remainder(coef @ args / 360.0, 1.0)
    tau = np.remainder(jd, 1.0) + astro[1] - astro[0]
    astro = np.vstack([tau, astro])
    dargs = np.vstack([np.zeros_like(jd), np.ones_like(jd), 2.0e-4 * D, 3.0e-4 * D * D])
    ader = coef @ dargs / 360.0
    ader = np.vstack([1.0 + ader[1] - ader[0], ader])
    return astro, ader


def _matlab_rem(a, b):
    return np.fmod(a, b)


def fuv(t, lind, lat):
    """UTide ut_FUV with exact times: nodal factor F, nodal phase correction U and astronomical argument V
    (cycles), each (n_times, n_constituents), at MATLAB datenums t for constituent indices lind."""
    C = constants()
    t = np.atleast_1d(np.asarray(t, float))
    astro, _ = astron(t)
    if abs(lat) < 0.5:
        lat = 0.5 if lat == 0 else np.sign(lat) * 0.5
    slat = np.sin(np.pi * lat / 180.0)
    rr = C["sat_amprat"].copy()
    j = C["sat_ilatfac"] == 1
    rr[j] = rr[j] * 0.36309 * (1.0 - 5.0 * slat * slat) / slat
    j = C["sat_ilatfac"] == 2
    rr[j] = rr[j] * 2.59808 * slat
    uu = _matlab_rem(C["sat_deldood"] @ astro[3:6] + C["sat_phcorr"][:, None], 1.0)
    mat = rr[:, None] * np.exp(1j * 2 * np.pi * uu)
    nf = len(C["name"])
    F = np.ones((nf, len(t)), complex)
    ic = C["sat_iconst"].astype(int) - 1
    for i in np.unique(ic):
        F[i] = 1 + mat[ic == i].sum(axis=0)
    U = np.imag(np.log(F)) / (2 * np.pi)
    F = np.abs(F)
    V = _matlab_rem(C["doodson"] @ astro + C["semi"][:, None], 1.0)
    for k in np.flatnonzero(np.isfinite(C["ishallow"])):
        ik = int(C["ishallow"][k]) - 1 + np.arange(int(C["nshallow"][k]))
        jn = C["sh_iname"][ik].astype(int) - 1
        e1 = C["sh_coef"][ik]
        F[k] = np.prod(F[jn] ** np.abs(e1)[:, None], axis=0)
        U[k] = np.sum(U[jn] * e1[:, None], axis=0)
        V[k] = np.sum(V[jn] * e1[:, None], axis=0)
    return F[lind].T, U[lind].T, V[lind].T


def constituent_index(names):
    C = constants()
    allnames = list(C["name"])
    out = []
    for n in names:
        n = n.strip().upper()
        if n not in allnames:
            raise ValueError(f"unknown tidal constituent {n!r}")
        out.append(allnames.index(n))
    return out


def expand(names):
    out = []
    for n in names:
        if str(n).lower() == "major8":
            out += [c for c in MAJOR8 if c not in out]
        elif n.upper() not in out:
            out.append(n.upper())
    return out


def tide_fac(start, end, names, lat):
    """For each constituent (sorted by frequency, as OceanMesh2D does): name, potential amplitude (m),
    frequency (rad/s), earth tide reduction factor, nodal factor (mean over the run) and equilibrium argument
    (degrees: mean nodal correction plus the astronomical argument at the start).  As OceanMesh2D, the SA
    potential's argument is referred to the vernal equinox."""
    C = constants()
    names = expand(names)
    lind = constituent_index(names)
    lind = [lind[i] for i in np.argsort(C["freq"][lind], kind="stable")]
    ts, te = _datenum(start), _datenum(end)
    t = np.linspace(ts, te, 1000)
    F, U, V = fuv(t, lind, lat)
    Fm = F.mean(axis=0)
    phs = np.mod((U.mean(axis=0) + V[0]) * 360.0, 360.0)
    out = []
    for k, i in enumerate(lind):
        nm = str(C["name"][i])
        amp = abs(C["doodsonamp"][i]) * 0.2675
        out.append({"name": nm, "amp": float(amp), "freq": float(C["freq"][i] * 2 * np.pi / 3600.0),
                    "etrf": float(C["earthreduc"][i]), "f": float(Fm[k]), "eq": float(phs[k]),
                    "eq_potential": float(np.mod(phs[k] - 78 / 365 * 360, 360.0)) if nm == "SA" else float(phs[k])})
    return out


# ----------------------------------------------------------------------------- tide model on the boundary
def _nc_vars(path):
    """name -> array reader for a netCDF-3 or netCDF-4 file."""
    from . import h5lite
    p = Path(path)
    if h5lite.is_hdf5(p):
        f = h5lite.File(str(p))
        ds = {k.split("/")[-1]: v for k, v in f.datasets.items()}
        return {k: (lambda v=v: np.asarray(v.read())) for k, v in ds.items()}
    from scipy.io import netcdf_file
    nc = netcdf_file(str(p), "r", mmap=False)
    return {k: (lambda v=v: np.array(v[:])) for k, v in nc.variables.items()}


class _NcReader:
    """Variables of a netCDF-3 or netCDF-4 file read in part: shape(name) and read(name, [(start, stop), ...])."""

    def __init__(self, path):
        from . import h5lite
        p = Path(path)
        if h5lite.is_hdf5(p):
            f = h5lite.File(str(p))
            self.h5 = {k.split("/")[-1]: v for k, v in f.datasets.items()}
            self.nc = None
        else:
            from scipy.io import netcdf_file
            self.nc = netcdf_file(str(p), "r", mmap=True)      # slices read only what they cover
            self.h5 = None

    def shape(self, name):
        return tuple(self.h5[name].shape) if self.h5 is not None else tuple(self.nc.variables[name].shape)

    def read(self, name, sel=None):
        if self.h5 is not None:
            return np.asarray(self.h5[name].read(sel))
        v = self.nc.variables[name]
        if sel is None:
            return np.array(v[:])
        return np.array(v[tuple(slice(a, b) for a, b in sel)])


def _con_names(arr):
    a = np.asarray(arr)
    if a.dtype.kind in "SU" and a.ndim == 2:
        return ["".join(x.decode() if isinstance(x, bytes) else str(x) for x in row).strip().lower() for row in a]
    if a.dtype.kind in "SU":
        return [(x.decode() if isinstance(x, bytes) else str(x)).strip().lower() for x in a.ravel()]
    if a.ndim == 2:                                   # bytes as integers
        return ["".join(chr(int(c)) for c in row if int(c) > 0).strip().lower() for row in a]
    return [str(a).lower()]


def boundary_tides(lon, lat, names, database):
    """Amplitude (m) and phase (degrees, 0 to 360) of each constituent at boundary nodes from TPXO: a single
    file with every constituent (h_tpxo9.v*.nc: hRe, hIm in metres) or one atlas file per constituent, named
    with ** in place of the constituent (h_**_tpxo9_atlas_30.nc: millimetres), as OceanMesh2D.  The complex
    elevation Re - i Im is interpolated (linear on a Mercator plane, from wet points of the model within 1
    degree of the boundary; the nearest wet point where outside them)."""
    from scipy.interpolate import LinearNDInterpolator
    from scipy.spatial import cKDTree
    lon, lat = np.asarray(lon, float), np.asarray(lat, float)
    per_file = "**" in str(database)
    out = {}
    grid_cache, readers = {}, {}
    for nm in names:
        path = str(database).replace("**", nm.lower()) if per_file else str(database)
        if not Path(path).expanduser().exists():
            if per_file:
                out[nm] = None
                continue
            raise FileNotFoundError(f"tidal database not found: {path}")
        if path not in readers:                              # each file opened once, its grid read once
            readers[path] = _NcReader(Path(path).expanduser())
        R = readers[path]
        if path not in grid_cache:
            lo, la = R.read("lon_z"), R.read("lat_z")
            if lo.ndim == 1:
                LA, LO = np.meshgrid(la, lo)                 # TPXO arrays are (nx, ny)
                lo, la = LO, LA
            lo = np.where((lo > 180) & (lon.max() <= 180), lo - 360, lo)
            near = (lo >= lon.min() - 1) & (lo <= lon.max() + 1) & (la >= lat.min() - 1) & (la <= lat.max() + 1)
            grid_cache[path] = (lo, la, near, _con_names(R.read("con")))
        lo, la, near, cons = grid_cache[path]
        k = next((i for i, c in enumerate(cons) if c.startswith(nm.lower())), None)
        if k is None:
            out[nm] = None
            continue
        if not near.any():
            raise ValueError(f"{Path(path).name}: no wet model points near the open boundary")
        # only the window of the grid around the boundary is read, for this constituent only
        ii, jj = np.nonzero(near)
        r0, r1, c0, c1 = int(ii.min()), int(ii.max()) + 1, int(jj.min()), int(jj.max()) + 1
        shp = R.shape("hRe")
        three = len(shp) == 3
        flip = shp[-2:] != lo.shape and shp[-2:][::-1] == lo.shape      # stored (ny, nx)
        win = [(c0, c1), (r0, r1)] if flip else [(r0, r1), (c0, c1)]
        sel = ([(k, k + 1)] if three else []) + win
        re, im = R.read("hRe", sel), R.read("hIm", sel)
        if three:
            re, im = re[0], im[0]
        scale = 1.0 if three else 1e-3                      # atlas files (one constituent each): millimetres
        re = np.asarray(re, float) * scale
        im = np.asarray(im, float) * scale
        if flip:
            re, im = re.T, im.T
        lo_w, la_w, near_w = lo[r0:r1, c0:c1], la[r0:r1, c0:c1], near[r0:r1, c0:c1]
        # wet where the complex elevation is not zero (a zero real part alone is a valid 90 degree phase)
        box = near_w & np.isfinite(re) & np.isfinite(im) & ((re != 0) | (im != 0))
        if not box.any():
            raise ValueError(f"{Path(path).name}: no wet model points near the open boundary")
        lo, la = lo_w, la_w
        merc = lambda x, y: np.c_[np.radians(x), np.log(np.tan(np.pi / 4 + np.radians(np.clip(y, -89, 89)) / 2))]
        P = merc(lo[box], la[box])
        Z = re[box] - 1j * im[box]
        Q = merc(lon, lat)
        if len(P) >= 4:
            zi = LinearNDInterpolator(P, Z)(Q)
        else:
            zi = np.full(len(Q), np.nan, complex)
        bad = ~np.isfinite(zi)
        if bad.any():
            zi[bad] = Z[cKDTree(P).query(Q[bad])[1]]
        out[nm] = (np.abs(zi), np.mod(np.degrees(np.angle(zi)), 360.0))
    return out
