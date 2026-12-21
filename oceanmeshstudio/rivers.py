"""River discharge: series per river boundary, shared over its nodes, and the ADCIRC fort.20.

As OceanMesh2D (Riverflux_distribution, Make_f20_volume_flow): the discharge of a river (cubic metres per second,
positive into the mesh) is shared over the nodes of its boundary by flow area, taken from the depths with the
trapezoidal rule over half of each neighbouring edge, and each node's share is divided by its width, which gives the
flux per metre that fort.20 holds.  The discharge is kept on the boundary (BoundaryString.flow), so it goes with it.

A flow is a dictionary: name, times (seconds since 1970, UTC; None for a constant), q (m3/s) and source.

Author: Keith Roberts.
"""
from __future__ import annotations

import datetime as _dt
import math
import re
from pathlib import Path

import numpy as np

from .boundary import RIVER_TYPES, _edge_m, _with_strings
from .mesh import BoundaryString, Mesh

_EPOCH = _dt.datetime(1970, 1, 1)
MAX_VALUES = 50_000_000             # values in one fort.20 (about 700 MB)


# ----------------------------------------------------------------------------- times
def seconds(t):
    """Seconds since 1970 of a datetime or ISO text; a time with an offset is taken to UTC, one without is UTC."""
    if isinstance(t, (int, float, np.integer, np.floating)):
        return float(t)
    if not isinstance(t, _dt.datetime):
        s = str(t).strip().replace("/", "-")
        s = s[:-1] + "+00:00" if s.endswith(("Z", "z")) else s
        t = _dt.datetime.fromisoformat(s)
    if t.tzinfo is not None:
        t = t.astimezone(_dt.timezone.utc).replace(tzinfo=None)
    return (t - _EPOCH).total_seconds()


def when(s):
    """'2026-01-31 06:00' for seconds since 1970."""
    return f"{_EPOCH + _dt.timedelta(seconds=float(s)):%Y-%m-%d %H:%M}"


def duration(s):
    s = float(s)
    for n, w in ((86400, "day"), (3600, "hour"), (60, "minute")):
        if s >= n:
            return f"{s / n:.3g} {w}{'' if abs(s / n - 1) < 5e-3 else 's'}"
    return f"{s:.3g} seconds"


# ----------------------------------------------------------------------------- the rivers of a mesh
def is_river(b: BoundaryString):
    return b.kind == "land" and b.back is None and b.ibtype in RIVER_TYPES


def river_boundaries(mesh: Mesh):
    """Indexes into mesh.boundaries of the river boundaries, in the order fort.14 lists them (fort.20's order)."""
    return [i for i, b in enumerate(mesh.boundaries) if is_river(b)]


def river_name(mesh: Mesh, i):
    f = mesh.boundaries[i].flow
    return (f or {}).get("name") or f"river {river_boundaries(mesh).index(i) + 1}"


def node_shares(mesh: Mesh, b: BoundaryString):
    """(width, share, flow area) of each node of a river boundary: its representative width in metres, the part of
    the discharge it carries (they add up to 1) and its flow area (m2), as Riverflux_distribution."""
    if mesh.depth is None:
        raise ValueError("the mesh has no depths: interpolate bathymetry before writing river discharge")
    n = np.asarray(b.nodes)
    if len(n) < 2:
        raise ValueError("a river boundary needs at least two nodes")
    z = np.asarray(mesh.depth, float)[n]
    half = 0.5 * _edge_m(mesh, n[:-1], n[1:])
    mid = 0.5 * (z[:-1] + z[1:])
    width, area = np.zeros(len(n)), np.zeros(len(n))
    width[:-1] += half
    width[1:] += half
    area[:-1] += 0.5 * (z[:-1] + mid) * half
    area[1:] += 0.5 * (z[1:] + mid) * half
    tot = area.sum()
    return width, area / tot if tot > 0 else np.full(len(n), np.nan), area


def dry_nodes(mesh: Mesh, b: BoundaryString):
    """Nodes of the boundary with a depth of zero or less (or none)."""
    z = np.asarray(mesh.depth, float)[b.nodes]
    return b.nodes[~(z > 0)]


def make_flow(q, times=None, name="", source=""):
    """A flow, checked: a constant, or a series sorted by time.  Missing values (NaN) are left out."""
    q = np.atleast_1d(np.asarray(q, float))
    if times is None:
        if len(q) != 1 or not np.isfinite(q[0]):
            raise ValueError("a constant discharge is one number, in cubic metres per second")
        return {"name": name, "times": None, "q": q, "source": source or "constant"}
    t = np.array([seconds(x) for x in times], float)
    if len(t) != len(q):
        raise ValueError("the series needs one discharge for every time")
    ok = np.isfinite(q)
    t, q = t[ok], q[ok]
    if len(t) < 2:
        raise ValueError("a series needs at least two times with a discharge (or give a constant)")
    o = np.argsort(t, kind="stable")
    t, q = t[o], q[o]
    same = np.flatnonzero(np.diff(t) <= 0)
    if len(same):
        raise ValueError(f"the series has two values for {when(t[same[0]])}")
    return {"name": name, "times": t, "q": q, "source": source or "typed"}


def set_flow(mesh: Mesh, flows):
    """The mesh with the discharge of some rivers set: {index into mesh.boundaries: flow or None}."""
    bounds = [b.copy() for b in mesh.boundaries]
    for i, f in flows.items():
        if not 0 <= int(i) < len(bounds) or not is_river(bounds[int(i)]):
            raise ValueError(f"boundary {i} is not a river")
        bounds[int(i)].flow = f
    return _with_strings(mesh, bounds)


# ----------------------------------------------------------------------------- reading series
def _cells(line):
    sep = next((s for s in (",", ";", "\t") if s in line), None)
    return [c.strip().strip('"') for c in (line.split(sep) if sep else line.split())]


def _num(c):
    if c.lower() in ("", "nan", "na", "null", "-"):
        return math.nan
    return float(c)


def read_series(path=None, text=None):
    """Discharge series from a table: one row per time, separated by commas, semicolons, tabs or spaces, with

    * year, month, day, hour, minute, second, then one discharge per river (OceanMesh2D's file; the year, month
      and so on may be left empty when they are the same as in the row above), or
    * a date (2026-01-31 06:00, in one or two columns), then one discharge per river.

    A heading row gives the rivers' names; lines starting with # are left out.  Returns {names, times (seconds since
    1970), q (times x rivers), source}."""
    if text is None:
        p = Path(path)
        text, source = p.read_text(encoding="utf-8-sig", errors="replace"), p.name
    else:
        source = "typed"
    rows = [(k + 1, ln.strip()) for k, ln in enumerate(text.splitlines()) if ln.strip() and not ln.lstrip().startswith("#")]
    if not rows:
        raise ValueError("the table is empty")
    head = None
    first = _cells(rows[0][1])
    if not re.match(r"^\d", first[0]):
        head, rows = first, rows[1:]
        if not rows:
            raise ValueError("the table has a heading and no rows")
        first = _cells(rows[0][1])
    parts = re.fullmatch(r"\d{4}", first[0]) is not None
    if parts and len(first) < 7:
        raise ValueError(f"line {rows[0][0]}: expected year, month, day, hour, minute, second and at least one discharge")
    two = not parts and len(first) > 1 and re.fullmatch(r"\d{1,2}:\d{2}(:\d{2}(\.\d*)?)?Z?", first[1]) is not None
    lead = 6 if parts else 2 if two else 1
    nq = len(first) - lead
    if nq < 1:
        raise ValueError(f"line {rows[0][0]}: no discharge after the date")
    times, q, last = [], [], None
    for k, ln in rows:
        c = _cells(ln)
        if len(c) != lead + nq:
            raise ValueError(f"line {k} has {len(c)} columns, the first row has {lead + nq}")
        try:
            if parts:
                v = [int(float(x)) if x else None for x in c[:6]]
                blank = [x is None for x in v]
                if any(blank) and last is None:
                    raise ValueError("the first row needs a full date")
                v = [last[i] if b else x for i, (x, b) in enumerate(zip(v, blank))]
                t = _dt.datetime(*v)
                if last is not None and blank[1] and t <= _dt.datetime(*last):       # the day ran into the next month
                    v[0], v[1] = (v[0] + (v[1] == 12) if blank[0] else v[0]), v[1] % 12 + 1
                    t = _dt.datetime(*v)
                last = v
                times.append(seconds(t))
            else:
                times.append(seconds(" ".join(c[:lead])))
            q.append([_num(x) for x in c[lead:]])
        except ValueError as e:
            hint = "" if parts else "; write dates as 2026-01-31 06:00"
            raise ValueError(f"line {k} could not be read ({e}){hint}") from None
    names = [h for h in head[-nq:]] if head and len(head) >= nq + 1 else [f"column {i + 1}" for i in range(nq)]
    return {"names": names, "times": np.array(times), "q": np.array(q, float), "source": source}


# ----------------------------------------------------------------------------- the table fort.20 holds
def series_step(flow):
    return None if flow is None or flow["times"] is None else float(np.median(np.diff(flow["times"])))


def flow_problem(flow, start, end):
    """Why a flow cannot drive a run from start to end, or None."""
    if flow is None:
        return "has no discharge (give 0 if it should be closed)"
    if flow["times"] is None:
        return None
    a, b = flow["times"][0], flow["times"][-1]
    miss = []
    if a > start + 0.5:
        miss.append(f"{when(start)} to {when(a)}")
    if b < end - 0.5:
        miss.append(f"{when(b)} to {when(end)}")
    return f"has no discharge from {' and from '.join(miss)}" if miss else None


def flux_table(mesh: Mesh, start, end, step=None):
    """The flux per metre (m2/s) at every river node, for a run from start to end: {step, values (times x nodes, in
    fort.14's order), times, notes}.  Raises ValueError naming the river when one cannot be written."""
    s, e = seconds(start), seconds(end)
    if e <= s:
        raise ValueError("the end of the run must be after its start")
    idx = river_boundaries(mesh)
    if not idx:
        raise ValueError("the mesh has no river boundaries")
    bad = []
    for i in idx:
        b, nm = mesh.boundaries[i], river_name(mesh, i)
        if b.ibtype == 32:
            bad.append(f"{nm}: type 32 also needs water levels, which are not supported here; use type 22")
            continue
        p = flow_problem(b.flow, s, e)
        if p:
            bad.append(f"{nm} {p}")
        if mesh.depth is None:
            raise ValueError("the mesh has no depths: interpolate bathymetry before writing river discharge")
        dry = dry_nodes(mesh, b)
        if len(dry):
            bad.append(f"{nm} has {len(dry):,} node{'s' if len(dry) != 1 else ''} with a depth of zero or less (node {dry[0] + 1:,}"
                       + (", ..." if len(dry) > 1 else "") + "): deepen them or take them out of the river")
    if bad:
        raise ValueError("river discharge not written: " + "; ".join(bad))
    own = [x for x in (series_step(mesh.boundaries[i].flow) for i in idx) if x]
    if step in (None, "", 0):
        step = min(own) if own else e - s
    step = float(step)
    if not step > 0:
        raise ValueError("the time step of the discharge must be more than zero")
    # one time past the end: ADCIRC stops if it asks for a set that is not there
    nt = int(math.ceil((e - s) / step - 1e-9)) + 2
    nn = sum(len(mesh.boundaries[i].nodes) for i in idx)
    if nt * nn > MAX_VALUES:
        raise ValueError(f"a step of {step:g} s would write {nt * nn:,} values: choose a longer one")
    t = s + step * np.arange(nt)
    cols, notes = [], []
    for i in idx:
        b = mesh.boundaries[i]
        width, share, _ = node_shares(mesh, b)
        f = b.flow
        q = np.full(nt, f["q"][0]) if f["times"] is None else np.interp(t, f["times"], f["q"])
        cols.append(q[:, None] * (share / width)[None, :])
        run = q[t <= e + 0.5]
        notes.append(f"{river_name(mesh, i)}: {len(b.nodes)} nodes, " + (f"{q[0]:,.6g} m3/s" if f["times"] is None else
                                                                          f"{run.min():,.6g} to {run.max():,.6g} m3/s"))
    if own and step > 1.01 * min(own):
        notes.append(f"warning: the step ({duration(step)}) is longer than the series' own ({duration(min(own))}), so peaks can be missed")
    return {"step": step, "values": np.hstack(cols), "times": t, "notes": notes}


def write_fort20(path, table, overwrite=False):
    """Write fort.20: the time step (seconds), then the flux per metre of every river node, time after time."""
    p = Path(path).expanduser()
    if p.exists() and not overwrite:
        raise FileExistsError(f"{p} exists; tick overwrite to replace it")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{table['step']:.10g}\n")
        np.savetxt(fh, table["values"].ravel(), fmt="%.8f")
    return p


# ----------------------------------------------------------------------------- following a boundary through changes
def adopt_flows(new: Mesh, olds):
    """Give the river boundaries of `new` the discharge of the rivers of `olds` that lie at the same place (after a
    merge, a remesh or a change of labels).  Each flow goes to one river: the one that holds most of its nodes."""
    from scipy.spatial import cKDTree
    have = [(m, m.boundaries[i]) for m in olds if m is not None for i in river_boundaries(m) if m.boundaries[i].flow is not None]
    to = [i for i in river_boundaries(new) if new.boundaries[i].flow is None]
    if not have or not to:
        return new
    P = lambda m, n: m.xy[n] * ([math.cos(math.radians(float(np.mean(m.xy[n, 1])))), 1.0] if m.geographic else [1.0, 1.0])
    pairs = []
    for a, (m, b) in enumerate(have):
        X = P(m, b.nodes)
        tol = 0.75 * float(np.median(np.hypot(*np.diff(X, axis=0).T))) if len(X) > 1 else 0.0
        for i in to:
            d, _ = cKDTree(P(new, new.boundaries[i].nodes)).query(X)
            hit = int((d <= tol).sum())
            if hit >= 2 or hit == len(X):
                pairs.append((-hit, a, i))
    used, given = set(), {}
    for _, a, i in sorted(pairs):
        if a not in used and i not in given:
            used.add(a)
            given[i] = have[a][1].flow
    return set_flow(new, given) if given else new


# ----------------------------------------------------------------------------- project files
def flows_to_json(mesh: Mesh):
    """The discharge of every river, in fort.14's order, for a project file."""
    out = []
    for i in river_boundaries(mesh):
        f = mesh.boundaries[i].flow
        out.append(None if f is None else {"name": f["name"], "source": f["source"], "q": np.asarray(f["q"], float).tolist(),
                                           "times": None if f["times"] is None else np.asarray(f["times"], float).tolist()})
    return out


def flows_from_json(mesh: Mesh, rows):
    idx = river_boundaries(mesh)
    if not rows or len(rows) != len(idx):
        return mesh
    flows = {i: {**r, "q": np.asarray(r["q"], float), "times": None if r["times"] is None else np.asarray(r["times"], float)}
             for i, r in zip(idx, rows) if r}
    return set_flow(mesh, flows) if flows else mesh
