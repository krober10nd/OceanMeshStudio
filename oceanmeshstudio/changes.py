"""What was done to a mesh on the command line, kept beside the mesh file so that the viewer can show it on the map.

<file>.changes.json holds, for every place that was changed or left for a person to look at: where it is, what was done, why, how it was before and after, and the edges that are gone.  It knows the
mesh file it belongs to by the file's contents: when that was changed by something else since, read() says so (stale).

    from oceanmeshstudio import changes
    c = changes.read("better.14")                    # None when nothing is kept
    [(q["kind"], q["state"], q["at"], q["what"]) for q in c.places]

Author: Keith Roberts.
"""
from __future__ import annotations

import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np

SUFFIX = ".changes.json"
FORMAT = "OceanMeshStudio changes"
KINDS = ("quality", "timestep", "channel")
MOST_EDGES = 3000                                    # old edges kept for a place
MOST_LEFT = 200                                      # places listed of a mesh that was not refined
ALL_EDGES = 300_000                                  # and in all


def path_of(mesh_path):
    """The file beside a mesh file that keeps what was done to it."""
    p = Path(mesh_path)
    return p.with_name(p.name + SUFFIX)


def _print(path):
    """A fingerprint of a file's contents."""
    h = hashlib.blake2b(digest_size=16)
    with open(path, "rb") as fh:
        while True:
            b = fh.read(1 << 22)
            if not b:
                return h.hexdigest()
            h.update(b)


class Changes:
    """runs: [{when, command, from, steps: [{kind, message, ...}]}].  places: [{kind, state ("done" or "left"), at, box or outline, what, why, before, after, old, run}]; positions are in the
    mesh's own coordinates, or longitude and latitude where `ll` is set."""

    def __init__(self, runs=(), places=(), stale=False):
        self.runs, self.places, self.stale = list(runs), list(places), stale
        self._edges = sum(len(q.get("old") or ()) for q in self.places)

    def __len__(self):
        return len(self.places)

    def begin(self, command, source=None):
        from . import version_text
        self.runs.append({"when": time.strftime("%Y-%m-%d %H:%M"), "command": command, "from": str(source) if source else "", "software": version_text(), "steps": []})
        return self

    def step(self, kind, message, **more):
        """A step of the run.  What an earlier run left of this kind has been looked at again, so it goes."""
        now = len(self.runs) - 1
        self.places = [q for q in self.places if q["kind"] != kind or q["state"] == "done" or q["run"] == now]
        self.runs[-1]["steps"].append({"kind": kind, "message": message, **_plain(more)})

    def add(self, kind, state, at, what, why="", old=None, **more):
        q = {"kind": kind, "state": state, "at": at, "what": what, "why": why, "run": len(self.runs) - 1, **more}
        if old is not None and len(old) and self._edges < ALL_EDGES:
            old = np.asarray(old, float).reshape(-1, 4)[:MOST_EDGES]
            self._edges += len(old)
            q["old"] = old.round(8)
        self.places.append(_plain(q))

    def count(self, kind=None, state=None):
        return sum(1 for q in self.places if kind in (None, q["kind"]) and state in (None, q["state"]))

    def of(self, kind, state="done"):
        return [q for q in self.places if q["kind"] == kind and q["state"] == state]

    def save(self, mesh_path):
        """Write it beside a mesh file that has just been written.  With nothing to tell, a file from before is removed.  Returns the path, or None."""
        p = path_of(mesh_path)
        if not self.places:
            p.unlink(missing_ok=True)
            return None
        doc = {"format": FORMAT, "version": 1, "mesh": {"name": Path(mesh_path).name, "print": _print(mesh_path)}, "runs": self.runs, "places": self.places}
        t = p.with_name(p.name + ".tmp")
        t.write_text(json.dumps(doc, separators=(",", ":")), encoding="utf-8")
        os.replace(t, p)
        return p


def _plain(v):
    if isinstance(v, dict):
        return {k: _plain(w) for k, w in v.items()}
    if isinstance(v, (list, tuple)):
        return [_plain(w) for w in v]
    if isinstance(v, np.ndarray):
        return _plain(v.tolist())
    if isinstance(v, np.generic):
        v = v.item()
    return None if isinstance(v, float) and not np.isfinite(v) else v


def _good(q):
    pair = lambda p, n: isinstance(p, list) and len(p) == n and all(isinstance(v, (int, float)) for v in p)
    return (isinstance(q, dict) and q.get("kind") in KINDS and q.get("state") in ("done", "left") and pair(q.get("at"), 2) and isinstance(q.get("run"), int) and isinstance(q.get("what", ""), str)
            and isinstance(q.get("why", ""), str) and (q.get("box") is None or pair(q["box"], 4)) and all(pair(p, 2) for p in q.get("outline") or []) and all(pair(p, 4) for p in q.get("old") or []))


def read(mesh_path):
    """What is kept beside a mesh file, or None.  Its `stale` says that the mesh file is not the one it was written with."""
    p = path_of(mesh_path)
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
        if d.get("format") != FORMAT:
            return None
        runs = [r for r in d["runs"] if isinstance(r, dict)]
        places = [q for q in d["places"] if _good(q) and 0 <= q["run"] < len(runs)]
        return Changes(runs, places, d["mesh"]["print"] != _print(mesh_path))
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return None


def before(mesh_path):
    """What was done to a mesh so far, to go on from: empty when there is nothing, or when the mesh has been changed since."""
    c = read(mesh_path)
    return Changes() if c is None or c.stale else c


def edges_gone(a, b):
    """The edges of one mesh that another does not have at the same place, (n, 4)."""
    def ends(m):
        e = m.edges
        P, Q = m.xy[e[:, 0]], m.xy[e[:, 1]]
        s = (P[:, 0] > Q[:, 0]) | ((P[:, 0] == Q[:, 0]) & (P[:, 1] > Q[:, 1]))
        return np.where(s[:, None], np.c_[Q, P], np.c_[P, Q]) + 0.0
    row = lambda x: np.ascontiguousarray(x).view([("", float)] * 4).ravel()
    p = ends(a)
    return p[~np.isin(row(p), row(ends(b)))]


# ----------------------------------------------------------------------------- how each kind of fix is written down
def _n(n, one, many=None):
    return f"{n:,} {one if n == 1 else many or one + 's'}"


def against(v):
    """What the mesh carries against the elevation model, in words."""
    return f"carries {abs(v):.0f}% {'less' if v < 0 else 'more'} than in the elevation model"


def add_steps(c, r, target, cr):
    """What stepfix.fix_all did."""
    i = r.info
    c.step("timestep", i["message"], target=target, cr=cr, before=i["before"], after=i["after"])
    for f in i["fits"]:
        v = int(np.argmin(f.start))                   # its tightest node
        c.add("timestep", "done", f.area.mesh.xy[v], f.words(), f"a side too short for {target:.3g} s" if f.done else f"a side too short for {target:.3g} s, and still not long enough",
              edges_gone(f.area.mesh, f.mesh), outline=f.outline, before={"Largest time step (s)": f.was, "Worst quality": f.quality[0]}, after={"Largest time step (s)": f.dt, "Worst quality": f.quality[1]},
              target=target, cr=cr)
    for q in i["left"]:
        c.add("timestep", "left", q["at"], f"allows {q['limit']:.3g} s, not {target:.3g} s", q["why"], target=target, cr=cr)


def add_refined(c, r, was, places, target, cr):
    """What coarse.refine did.  was: the mesh before; places: [(elements, Sizes.places row)]."""
    from .coarse import sizes
    i, now = r.info, r.mesh
    c.step("timestep", i["message"], target=target, cr=cr, model="schism", before=i["before"], after=i["after"])
    if i["refused"]:
        for _, p in places[:MOST_LEFT]:
            c.add("timestep", "left", p["xy"], f"too coarse for {target:.3g} s: Courant number {p['courant']:.2g}, not {cr:g}", "refining for this time step would add too many nodes", target=target, cr=cr, model="schism")
        return
    S = sizes(now, cr)
    mid, new = now.xy[now.tri].mean(axis=1), np.zeros(now.n_nodes, bool)
    row = lambda x: np.ascontiguousarray(x + 0.0).view([("", float)] * 2).ravel()
    new[~np.isin(row(now.xy), row(was.xy))] = True
    gone = edges_gone(was, now)
    m2 = (gone[:, :2] + gone[:, 2:]) / 2
    into = lambda q, lo, hi: ((q >= lo) & (q <= hi)).all(axis=1)
    for E, p in places:
        P = was.xy[was.tri[E]].reshape(-1, 2)
        lo, hi = P.min(axis=0), P.max(axis=0)
        k = np.flatnonzero(into(mid, lo, hi))
        k = k if len(k) else np.flatnonzero(into(now.xy, lo, hi)[now.tri].any(axis=1))
        t = float(S.elem[k].max()) if len(k) else p["limit"]
        many = int((new & into(now.xy, lo, hi)).sum())
        c.add("timestep", "done", p["xy"], f"refined: {_n(p['elems'], 'element')} too coarse, {_n(many, 'new or moved node')}", f"a side too long for {target:.3g} s", gone[into(m2, lo, hi)],
              box=[*lo, *hi], before={"Smallest Courant number": round(p["courant"], 3)}, after={"Smallest Courant number": round(cr * target / t, 3)}, target=target, cr=cr, model="schism")
    for q in i["left"]:
        c.add("timestep", "left", q["at"], f"still too coarse for {target:.3g} s: Courant number {cr * target / q['limit']:.2g}, not {cr:g}", q["why"], target=target, cr=cr, model="schism")


def add_channels(c, r, dems, limit, left=(), files=()):
    """What carry.carry did, and what is left: [(position, words, why)]."""
    c.step("channel", r.info["message"], limit=limit, dems=[str(f) for f in files])
    worst = lambda C: float(C.change[np.argmax(np.abs(C.change))]) if len(C) else None
    for f in r.info.get("fits", []):
        by = np.asarray(f.by)[:f.n_old]
        down, up = int((by > 0.05).sum()), int((by < -0.05).sum())
        what = ([f"{_n(down, 'node')} deeper (at most {by.max():.1f} m)"] if down else []) + ([f"{_n(up, 'node')} shallower (at most {-by.min():.1f} m)"] if up else []) + ([f"{_n(len(f.added), 'node')} added"] if len(f.added) else [])
        if not what:
            continue
        k = np.flatnonzero(np.abs(by) > 0.005)
        ll = f.region.outline
        at = f.region.lines[0].mean(axis=0) if len(f.region.lines) else ll.mean(axis=0)
        c.add("channel", "done", at, ", ".join(what), f"a channel {f.region.width:,.0f} m wide that did not carry what it does in the elevation model", edges_gone(f.area.mesh, f.mesh) if len(f.added) else None,
              outline=ll, ll=True, before={"Flow against the elevation model (%)": worst(f.before)}, after={"Flow against the elevation model (%)": worst(f.after)},
              depths=np.c_[f.area.mesh.xy[k], by[k]].round(8)[:MOST_EDGES] if len(k) else [])
    for at, words, why in left:
        c.add("channel", "left", at, words, why, ll=True)
