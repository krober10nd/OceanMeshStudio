"""ADCIRC run control (fort.15), as OceanMesh2D's Make_f15 and writefort15 make it: the defaults of Make_f15,
the time step and run length, the nodal attributes the fort.13 holds (with TAU0 = -3 when tau0 is one), tidal
potential and harmonic analysis for chosen constituents (tides.tide_fac), and tidal elevations on the open
boundaries from TPXO (tides.boundary_tides).

Author: Keith Roberts.
"""
from __future__ import annotations

import datetime as _dt
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np


@dataclass
class F15:
    rundes: str = "OceanMeshStudio"
    runid: str = "Run_001"
    nfover: int = 1
    nabout: int = 0
    nscreen: int = 0
    ihot: int = 0
    ics: int = 2
    im: int = 511112
    nolibf: int = 1
    nolifa: int = 2
    nolica: int = 1
    nolicat: int = 1
    attr_names: list = field(default_factory=list)       # NWP names
    ncor: int = 1
    ntip: int = 0
    nws: int = 0
    nramp: int = 0
    gravity: float = 9.81
    tau0: float = -1
    tau0minmax: tuple = (0.0, 0.0)
    dtdp: float = 0.0
    statim: float = 0.0
    reftim: float = 0.0
    wtiminc: str = ""
    rndy: float = 0.0
    dramp: float = 0.0
    a00b00c00: tuple = (0.0, 1.0, 0.0)
    h0: tuple = (0.1, 0, 0, 0.01)
    slam: tuple = (0.0, 0.0)
    taucf: float = 0.0025
    elsm: float = -0.05
    cori: float = 0.0
    potential: list = field(default_factory=list)       # tide_fac rows
    boundary: list = field(default_factory=list)        # tide_fac rows forced on the open boundary
    boundary_values: dict = field(default_factory=dict)  # name -> (amp, phase) arrays over the open boundary nodes
    anginn: float = 90.0
    nffr: int | None = None                             # periodic river fluxes: 0 when the mesh has rivers (fort.20), else no line
    oute: tuple = (0, 0, 0, 0)
    elev_stations: list = field(default_factory=list)   # (x, y, name)
    outv: tuple = (0, 0, 0, 0)
    vel_stations: list = field(default_factory=list)
    outm: tuple = (0, 0, 0, 0)
    met_stations: list = field(default_factory=list)
    outge: tuple = (0, 0, 0, 0)
    outgv: tuple = (0, 0, 0, 0)
    outgm: tuple = (0, 0, 0, 0)
    harmonic: list = field(default_factory=list)        # tide_fac rows for harmonic analysis
    outhar: tuple = (0, 0, 0, 0)                        # THAS, THAF, NHAINC, FMV
    outhar_flag: tuple = (0, 0, 0, 0)                   # NHASE, NHASV, NHAGE, NHAGV
    nhstar: tuple = (0, 0)
    ititer: tuple = (1, 0, 1e-10, 25)
    extra_lines: list = field(default_factory=list)
    notes: list = field(default_factory=list)


def make_f15(mesh, start, end, dt, constituents=(), tidal_database=None, attr_names=(), lonlat=None, title=None,
             nws=0, wtiminc=None, wind=None, ramp_days=0.0):
    """The OceanMesh2D Make_f15 set-up for a mesh: start and end as datetimes or ISO text, dt in seconds,
    constituents (e.g. ['major8'] or ['M2', 'K1']), a TPXO file for the open boundaries, and the names of the
    nodal attributes in the fort.13.  Auxiliary lonlat coordinates do not change the coordinate system of
    the mesh written to fort.14; tidal and wind forcing therefore require a geographic mesh.

    Wind (Make_f15's 'NWS' and 'WTIMNC'): nws 8 (symmetric Holland vortex), 20 (generalized asymmetric Holland)
    or 12 (OWI files), with either the WTIMINC line as text or `wind`, a dict for wind.wtiminc_line (storm,
    bladj, geofactor for 8 and 20; interval in seconds for 12).  As in Make_f15, NWS other than 0 needs WTIMINC.
    ramp_days > 0 ramps every forcing up over that many days (NRAMP 1, DRAMP)."""
    from . import tides
    P = F15()
    ll = mesh.xy if lonlat is None else np.asarray(lonlat, float)
    P.rundes = title or mesh.title or "OceanMeshStudio"
    geo = bool(mesh.geographic)
    if not geo and (constituents or tidal_database):
        raise ValueError("tidal forcing requires a geographic mesh; auxiliary lonlat coordinates do not change the fort.14 coordinates")
    if not geo and nws:
        raise ValueError("wind forcing requires a geographic mesh (the storm track and wind files are in longitude/latitude); "
                         "project the mesh to longitude/latitude first")
    P.ics, P.ncor = (2, 1) if geo else (1, 0)
    P.slam = (float(np.mean(mesh.xy[:, 0])), float(np.mean(mesh.xy[:, 1])))
    s = _dt.datetime.fromisoformat(str(start)) if not isinstance(start, _dt.datetime) else start
    e = _dt.datetime.fromisoformat(str(end)) if not isinstance(end, _dt.datetime) else end
    if e <= s:
        raise ValueError("the end of the run must be after its start")
    P.dtdp = float(dt)
    P.rndy = (e - s).total_seconds() / 86400.0
    if nws:
        from .wind import NWS_TYPES, wtiminc_line
        if int(nws) not in NWS_TYPES or int(nws) == 0:
            raise ValueError(f"NWS {nws} is not supported here; choose 8, 12 or 20")
        P.nws = int(nws)
        P.wtiminc = str(wtiminc).strip() if wtiminc not in (None, "") else wtiminc_line(P.nws, s, **(wind or {}))
        if not P.wtiminc:
            raise ValueError(f"Must specify WTIMNC option with NWS = {P.nws}")
        P.notes.append(f"wind: NWS {P.nws} ({NWS_TYPES[P.nws]}), WTIMINC {P.wtiminc}")
    if ramp_days and float(ramp_days) > 0:
        P.nramp, P.dramp = 1, float(ramp_days)
        P.notes.append(f"forcing ramped up over {float(ramp_days):g} days")
    from .rivers import river_boundaries
    n_riv = len(river_boundaries(mesh))
    if n_riv:                                          # ADCIRC reads NFFR when there is a boundary of type 2, 12, 22, 32 or 52
        P.nffr = 0
        P.notes.append(f"{n_riv} river{'s' if n_riv != 1 else ''}: NFFR 0, so ADCIRC reads their fluxes from fort.20")
    P.attr_names = list(attr_names)
    if any("primitive" in a for a in P.attr_names):
        P.tau0 = -3
    if constituents:
        rows = tides.tide_fac(s, e, constituents, float(np.mean(ll[:, 1])))
        P.harmonic = rows
        P.potential = [r for r in rows if np.isfinite(r["amp"]) and r["amp"] > 0]
        P.ntip = 1
        P.notes.append(f"tidal potential for {len(P.potential)} constituents, harmonic analysis for {len(rows)} "
                       f"(start {s:%Y-%m-%d %H:%M}, {P.rndy:g} days)")
        if tidal_database:
            opn = [b for b in mesh.boundaries if b.kind == "open"]
            if not opn:
                raise ValueError("the mesh has no open boundary to force with tides")
            nodes = np.concatenate([b.nodes for b in opn])
            vals = tides.boundary_tides(ll[nodes, 0], ll[nodes, 1], [r["name"] for r in rows], tidal_database)
            P.boundary = [r for r in rows if vals.get(r["name"]) is not None]
            P.boundary_values = {k: v for k, v in vals.items() if v is not None}
            missing = [r["name"] for r in rows if vals.get(r["name"]) is None]
            P.notes.append(f"open-boundary tides from {Path(str(tidal_database)).name} on {len(nodes):,} nodes"
                           + (f"; not in the database: {', '.join(missing)}" if missing else ""))
    return P


def _fmt(v):
    return f"{v:d}" if isinstance(v, (int, np.integer)) else f"{v:g}"


def write_fort15(path, P: F15, overwrite=False):
    """Write a fort.15 in the layout of OceanMesh2D's writefort15."""
    p = Path(path).expanduser()
    if p.exists() and not overwrite:
        raise FileExistsError(f"{p} exists; tick overwrite to replace it")
    L = []
    w = L.append
    w(P.rundes); w(P.runid)
    for v, n in ((P.nfover, "NFOVER"), (P.nabout, "NABOUT"), (P.nscreen, "NSCREEN"), (P.ihot, "IHOT"), (P.ics, "ICS"),
                 (P.im, "IM"), (P.nolibf, "NOLIBF"), (P.nolifa, "NOLIFA"), (P.nolica, "NOLICA"), (P.nolicat, "NOLICAT")):
        w(f"{v:d}        \t ! {n} ")
    w(f"{len(P.attr_names):d}        \t ! NWP ")
    for a in P.attr_names:
        w(a)
    w(f"{P.ncor:d}   \t \t ! NCOR "); w(f"{P.ntip:d}   \t \t ! NTIP "); w(f"{P.nws:d}   \t \t ! NWS ")
    w(f"{P.nramp:d}   \t \t ! NRAMP "); w(f"{P.gravity:f}   \t ! G  "); w(f"{P.tau0:g}   \t \t ! TAU0 ")
    if P.tau0 == -5:
        w(f"{P.tau0minmax[0]:f} {P.tau0minmax[1]:f}   \t ! Tau0FullDomainMin, Tau0FullDomainMax ")
    w(f"{P.dtdp:g}  \t \t ! DTDP "); w(f"{P.statim:g}  \t \t ! STATIM "); w(f"{P.reftim:g}  \t \t ! REFTIM ")
    if P.nws != 0:
        w(f"{P.wtiminc}  \t ! WTIMINC ")
    w(f"{P.rndy:g}   \t \t ! RNDY ")
    w(f"{P.dramp:g} \t \t ! DRAMP ")
    w("%g %g %g  \t ! A00, B00, C00 " % tuple(P.a00b00c00))
    w(" ".join(_fmt(v) for v in P.h0) + "    \t ! H0, 2*dummy, VELMIN ")
    w(f"{P.slam[0]:f} {P.slam[1]:f}  \t \t ! SLAM0, SFEA0 ")
    if P.nolibf <= 2:
        w(f"{P.taucf:f}     \t ! CF ")
    if P.im <= 2 or P.im == 10 or P.im >= 111111:
        w(f"{P.elsm:f}     \t ! ELSM ")
    w(f"{P.cori:f}   \t ! CORI ")
    w(f"{len(P.potential):d}   \t \t ! NTIF ")
    for r in P.potential:
        w(f"{r['name']} ")
        w(f"{r['amp']:f} {r['freq']:16.9e} {r['etrf']:f} {r['f']:f} {r['eq_potential']:f}   \t !  TPK, AMIGT, ETRF, FFT, FACET ")
    w(f"{len(P.boundary):d}   \t \t ! NBFR ")
    for r in P.boundary:
        w(f"{r['name']}  ")
        w(f"{r['freq']:16.9e} {r['f']:f} {r['eq']:f} ")
    for r in P.boundary:
        amp, ph = P.boundary_values[r["name"]]
        w(f"{r['name']} ")
        for a, b in zip(amp, ph):
            w(f"{a:16.9e} {b:16.10g} ")
    w(f"{P.anginn:g}   \t \t ! ANGINN ")
    if P.nffr is not None:
        w(f"{P.nffr:d}   \t \t ! NFFR ")
    def out(vals, tag):
        w("%d %g %g %d" % tuple(vals) + f"   \t ! {tag} ")
    def stations(lst, tag):
        w(f"{len(lst):d}  \t \t ! {tag} ")
        for x, y, nm in lst:
            w(f"{x:f} {y:f} {nm} ")
    out(P.oute, "NOUTE, TOUTSE, TOUTFE, NSPOOLE"); stations(P.elev_stations, "NSTAE")
    out(P.outv, "NOUTV, TOUTV, TOUTFV, NSPOOLV"); stations(P.vel_stations, "NSTAV")
    if P.nws != 0:
        out(P.outm, "NOUTM, TOUTM, TOUTFM, NSPOOLM"); stations(P.met_stations, "NSTAM")
    out(P.outge, "NOUTGE, ..."); out(P.outgv, "NOUTGV, ...")
    if P.nws != 0:
        out(P.outgm, "NOUTGM, ...")
    w(f"{len(P.harmonic):d}  \t \t ! NFREQ ")
    for r in P.harmonic:
        w(f"{r['name']} ")
        w(f"{r['freq']:16.9e} {r['f']:f} {r['eq']:f} ")
    w("%g %g %d %g  \t ! THAS, THAF, NHAINC, FMV " % tuple(P.outhar))
    w(" ".join(f"{int(v):d}" for v in P.outhar_flag) + "   \t ! NHASE, NHASV, NHAGE, NHAGV ")
    w("%d %d  \t ! NHSTAR, NHSINC " % tuple(P.nhstar))
    w("%d %d  %16.9e %d  \t ! ITITER, ISLDIA, CONVCR, ITMAX " % tuple(P.ititer))
    L += list(P.extra_lines)
    p.write_text("\n".join(L) + "\n")
    return p
