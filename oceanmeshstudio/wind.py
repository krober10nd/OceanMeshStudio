"""Wind forcing for ADCIRC (basic): parametric hurricane vortices from a best track (NWS 8, symmetric Holland;
NWS 20, generalized asymmetric Holland) and gridded Oceanweather (OWI) winds (NWS 12).

* read_best_track: an ATCF best track (the National Hurricane Center's b-deck, comma separated).
* write_fort22_track: the track rows that cover a run, as ADCIRC reads them for NWS 8 and 20 (lines kept as
  they are in the file).  For NWS 20 the fort.22 must then be prepared with ADCIRC's aswip program (isotach
  radii and Holland B per quadrant); aswip is not part of OceanMeshStudio.
* read_owi_header / write_fort22_owi: the time span and record interval of OWI files, and the short fort.22
  that tells ADCIRC how to read fort.221 and fort.222 (NWS 12).
* wtiminc_line: the WTIMINC line of fort.15 for each.

Author: Keith Roberts.
"""
from __future__ import annotations

import datetime as _dt
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

NWS_TYPES = {
    0: "none",
    8: "parametric vortex: symmetric Holland (best track)",
    12: "gridded winds and pressure: Oceanweather (OWI) files",
    20: "parametric vortex: generalized asymmetric Holland (best track prepared with aswip)",
}


@dataclass
class Track:
    """An ATCF best track: one entry per time (the 34/50/64 knot rows of a time are kept together)."""
    times: list                      # datetimes
    lon: np.ndarray                  # degrees east
    lat: np.ndarray                  # degrees north
    vmax_kt: np.ndarray              # maximum sustained wind (knots)
    pc_mb: np.ndarray                # central pressure (mb); NaN if not given
    rmax_nm: np.ndarray              # radius of maximum winds (nautical miles); NaN if not given
    basin: str = ""
    number: int = 0
    name: str = ""
    lines: list = field(default_factory=list)      # the file's rows for each time (text as read)

    def summary(self):
        if not self.times:
            return "an empty track"
        return (f"{self.name or 'storm'} ({self.basin}{self.number:02d}): {len(self.times)} times from "
                f"{self.times[0]:%Y-%m-%d %H:%M} to {self.times[-1]:%Y-%m-%d %H:%M}, "
                f"winds up to {np.nanmax(self.vmax_kt):.0f} knots, lowest pressure {np.nanmin(self.pc_mb):.0f} mb")


def _coord(tok):
    """'283N' -> 28.3; '945W' -> -94.5 (tenths of a degree)."""
    tok = tok.strip().upper()
    m = re.fullmatch(r"(\d+(?:\.\d+)?)([NSEW])", tok)
    if not m:
        raise ValueError(f"not a best-track position: {tok!r}")
    v = float(m.group(1))
    v = v / 10.0 if "." not in m.group(1) else v
    return -v if m.group(2) in "SW" else v


def _num(tok):
    try:
        v = float(tok)
        return np.nan if v <= 0 else v
    except ValueError:
        return np.nan


def read_best_track(path):
    """Read an ATCF best track (comma-separated b-deck: basin, cyclone number, YYYYMMDDHH, technique number,
    technique, forecast hour, latitude, longitude, maximum wind, central pressure, ..., radius of maximum winds in
    field 20, storm name in field 28)."""
    text = Path(path).expanduser().read_text(errors="replace").splitlines()
    by_time = {}
    basin, number, name = "", 0, ""
    for ln in text:
        f = [x.strip() for x in ln.split(",")]
        if len(f) < 9 or not re.fullmatch(r"\d{10}", f[2] or ""):
            continue
        try:
            t = _dt.datetime.strptime(f[2], "%Y%m%d%H") + _dt.timedelta(hours=float(f[5] or 0))
            lat, lon = _coord(f[6]), _coord(f[7])
        except ValueError:
            continue
        basin = basin or f[0]
        number = number or int(f[1] or 0)
        if len(f) > 27 and f[27] and not name:
            name = f[27]
        e = by_time.setdefault(t, {"lat": lat, "lon": lon, "vmax": _num(f[8]), "pc": _num(f[9]) if len(f) > 9 else np.nan,
                                   "rmw": _num(f[19]) if len(f) > 19 else np.nan, "lines": []})
        e["lines"].append(ln.rstrip())
    if not by_time:
        raise ValueError(f"{Path(path).name}: no best-track rows (expected the comma-separated ATCF format)")
    ts = sorted(by_time)
    col = lambda k: np.array([by_time[t][k] for t in ts], float)
    return Track(ts, col("lon"), col("lat"), col("vmax"), col("pc"), col("rmw"), basin, number, name,
                 [by_time[t]["lines"] for t in ts])


def track_cover(track, start, end):
    """Problems with a track for a run from start to end (empty if it covers the run)."""
    msgs = []
    if not track.times:
        return ["the track is empty"]
    if track.times[0] > start:
        h = (track.times[0] - start).total_seconds() / 3600
        msgs.append(f"the track starts {h:g} hours after the run start ({track.times[0]:%Y-%m-%d %H:%M})")
    if track.times[-1] < end:
        h = (end - track.times[-1]).total_seconds() / 3600
        msgs.append(f"the track ends {h:g} hours before the run end ({track.times[-1]:%Y-%m-%d %H:%M})")
    return msgs


def clip_track(track, start, end):
    """Indices of the track times that cover start..end: those inside, plus one before and one after."""
    t = track.times
    keep = [i for i, x in enumerate(t) if start <= x <= end]
    before = [i for i, x in enumerate(t) if x < start]
    after = [i for i, x in enumerate(t) if x > end]
    return sorted(set(keep + before[-1:] + after[:1]))


def write_fort22_track(path, track, start, end, overwrite=False):
    """fort.22 for NWS 8 or 20: the best-track rows covering the run, unchanged."""
    p = Path(path).expanduser()
    if p.exists() and not overwrite:
        raise FileExistsError(f"{p} exists; tick overwrite to replace it")
    idx = clip_track(track, start, end)
    rows = [ln for i in idx for ln in track.lines[i]]
    p.write_text("\n".join(rows) + "\n")
    return p, len(idx)


_OWI_HEAD = re.compile(r"Oceanweather.*?(\d{10})\s+(\d{10})", re.I)
_OWI_DT = re.compile(r"DT=\s*(\d{12})")


def read_owi_header(path, max_snaps=3):
    """Start, end and record interval (seconds) of an Oceanweather (OWI) WIN or PRE file, from its header line
    and the times of its first snapshots."""
    p = Path(path).expanduser()
    start = end = None
    stamps = []
    with p.open(errors="replace") as fh:
        for ln in fh:
            if start is None:
                m = _OWI_HEAD.search(ln)
                if m:
                    start = _dt.datetime.strptime(m.group(1), "%Y%m%d%H")
                    end = _dt.datetime.strptime(m.group(2), "%Y%m%d%H")
                    continue
            m = _OWI_DT.search(ln)
            if m:
                stamps.append(_dt.datetime.strptime(m.group(1), "%Y%m%d%H%M"))
                if len(stamps) >= max_snaps:
                    break
    if start is None:
        raise ValueError(f"{p.name}: not an Oceanweather (OWI) file (no 'Oceanweather' header line)")
    interval = (stamps[1] - stamps[0]).total_seconds() if len(stamps) > 1 else None
    return {"start": start, "end": end, "interval": interval, "first": stamps[0] if stamps else None}


def write_fort22_owi(path, n_sets=1, blank_snaps=0, multiplier=1.0, overwrite=False):
    """fort.22 for NWS 12: number of wind sets (1: basin files fort.221/fort.222), blank snaps to skip at the
    start, and the wind multiplier."""
    p = Path(path).expanduser()
    if p.exists() and not overwrite:
        raise FileExistsError(f"{p} exists; tick overwrite to replace it")
    p.write_text(f"{int(n_sets):d}   ! NWSET: number of wind sets (1: basin, fort.221 and fort.222)\n"
                 f"{int(blank_snaps):d}   ! NWBS: number of blank snaps at the start\n"
                 f"{float(multiplier):g}   ! DWM: wind multiplier\n")
    return p


def wtiminc_line(nws, start=None, storm=1, bladj=0.9, geofactor=1, interval=None):
    """The WTIMINC line of fort.15: NWS 8 and 20 'YYYY MM DD HH StormNumber BLAdj geofactor' (the run start);
    NWS 12 the record interval in seconds."""
    if nws in (8, 20):
        if start is None:
            raise ValueError("the run start is needed for the WTIMINC line")
        return f"{start:%Y %m %d %H} {int(storm):d} {float(bladj):g} {int(geofactor):d}"
    if nws == 12:
        if not interval or interval <= 0:
            raise ValueError("NWS 12 needs the record interval of the OWI files (seconds)")
        return f"{float(interval):g}"
    raise ValueError(f"NWS {nws} is not one of the supported types: {', '.join(map(str, NWS_TYPES))}")
