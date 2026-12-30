"""The viewer's side of what was done to a mesh on the command line (changes.py): the places for the map, one of them in full, and which of those left for a person have been settled since.

Author: Keith Roberts.
"""
from __future__ import annotations

import dataclasses

import numpy as np

from .. import changes as CH
from ..issues import find_issues
from .carrying import _list, _merc


class Done:
    """Part of State: done_info, done_places, done_one, done_settle."""
    done = None                                       # changes.Changes of the mesh in view, or None
    _done_view = None                                 # how the mesh lay on the map when it was opened: positions are in those coordinates, also after the mesh was projected to others
    _done_seen = None                                 # (mesh version, rows that are settled)

    def done_read(self, path):
        """Look beside a mesh file that has just been opened."""
        c = CH.read(path) if path else None
        self.done, self._done_view, self._done_seen = c if c is not None and len(c) else None, self.view, None
        s = next((s for r in reversed(c.runs) for s in reversed(r.get("steps") or []) if s.get("kind") == "timestep"), None) if self.done is not None else None
        if s and s.get("model") == "schism" and not self.thresholds.dt:          # checked for what it was refined for
            self.thresholds = dataclasses.replace(self.thresholds, model="schism", dt=float(s["target"]), min_courant=float(s["cr"]))
            self.report = find_issues(self.mesh, self.thresholds)

    def done_save(self, path):
        """Keep it beside a mesh file that has just been written: what was settled in the viewer is no longer left."""
        if self.done is None:
            return
        gone = self._done_settled()
        places = [q for i, q in enumerate(self.done.places) if i not in gone]
        if self._done_key(self.view) != self._done_key(self._done_view):
            places = [self._done_moved(q) for q in places]
        CH.Changes(self.done.runs, places).save(path)

    @staticmethod
    def _done_key(v):
        return bool(v.geographic), None if v.geographic else str(v.utm)

    def _done_moved(self, q):
        """A place in the coordinates the mesh has now."""
        if q.get("ll"):
            keys = ("old", "depths")
        else:
            keys = ("at", "box", "outline", "old", "depths")
        now = lambda p: self.view.from_merc(self._done_view.to_merc(np.asarray(p, float).reshape(-1, 2)))
        q = dict(q)
        for k in keys:
            if not q.get(k):
                continue
            if k == "at":
                q[k] = now(q[k])[0].tolist()
            elif k == "box":
                x0, y0, x1, y1 = q[k]
                p = now([[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
                q[k] = [*p.min(axis=0).tolist(), *p.max(axis=0).tolist()]
            elif k == "outline":
                q[k] = now(q[k]).tolist()
            elif k == "old":
                q[k] = now(q[k]).reshape(-1, 4).tolist()
            else:
                d = np.asarray(q[k], float)
                q[k] = np.c_[now(d[:, :2]), d[:, 2]].tolist()
        return q

    def done_info(self):
        """For the page's summary of the mesh."""
        c = self.done
        if c is None:
            return None
        return {"stale": c.stale, "count": {f"{k}.{s}": c.count(k, s) for k in CH.KINDS for s in ("done", "left")}, "runs": [{k: r.get(k) for k in ("when", "command", "from")} | {"said": [
            {"kind": s.get("kind"), "message": s.get("message")} for s in r.get("steps") or []]} for r in c.runs]}

    def _done_map(self, q, p):
        """Positions of a place, on the map."""
        p = np.asarray(p, float).reshape(-1, 2)
        if q.get("ll"):
            return _merc(p) if self.view.georef else np.zeros((0, 2))
        return self._done_view.to_merc(p)

    def _done_settled(self):
        """Rows of places left for a person where there is nothing in the way any more.  For a channel only the person can say."""
        if self._done_seen is None or self._done_seen[0] != self.version:
            self._done_seen = (self.version, self._done_look())
        return self._done_seen[1] | {i for i, q in enumerate(self.done.places) if q.get("settled")}

    def _done_look(self):
        from .. import timestep as TS
        m, out = self.mesh, set()
        left = [(i, q) for i, q in enumerate(self.done.places) if q["state"] == "left"]
        Q = [(i, q) for i, q in left if q["kind"] == "quality" and q.get("box")]
        if Q:
            P = self.merc[m.tri[self.report.element_mask(m)]].mean(axis=1)
            for i, q in Q:
                b = q["box"]
                c = self._done_map(q, [[b[0], b[1]], [b[2], b[1]], [b[2], b[3]], [b[0], b[3]]])
                (x0, y0), (x1, y1) = c.min(axis=0), c.max(axis=0)
                if not ((P[:, 0] >= x0) & (P[:, 0] <= x1) & (P[:, 1] >= y0) & (P[:, 1] <= y1)).any():
                    out.add(i)
        T = [(i, q) for i, q in left if q["kind"] == "timestep" and q.get("target")]
        if T and self._real_depth(m) is not None:
            seen = {}
            for i, q in [t for t in T if t[1].get("model") == "schism"]:
                from .. import coarse as CO
                cr = float(q.get("cr") or CO.LIMIT)
                if ("fine", cr) not in seen:
                    seen["fine", cr] = CO.sizes(m, cr, self.thresholds.velocity)
                v = int(((self.merc - self._done_map(q, q["at"])) ** 2).sum(axis=1).argmin())
                if seen["fine", cr].elem[m.ring_elements(np.array([v]), 1)].max(initial=0.0) <= float(q["target"]) * (1 + 1e-6):
                    out.add(i)
            for i, q in [t for t in T if t[1].get("model") != "schism"]:
                cr = float(q.get("cr") or TS.LIMIT)
                S = seen.setdefault(cr, None) or TS.steps(m, cr, self.thresholds.velocity)
                seen[cr] = S
                v = int(((self.merc - self._done_map(q, q["at"])) ** 2).sum(axis=1).argmin())
                near = np.unique(m.tri[m.ring_elements(np.array([v]), 1)])
                if S.node[near].min(initial=np.inf) >= float(q["target"]) * (1 - 1e-6):
                    out.add(i)
        return out

    def done_places(self):
        """Every place, without what only its card shows."""
        with self.lock:
            if self.done is None or self.mesh is None:
                return {"ok": True, "places": [], "version": self.version}
            gone, out = self._done_settled(), []
            for i, q in enumerate(self.done.places):
                p = self._done_map(q, q["at"])
                if len(p):
                    out.append({"i": i, "kind": q["kind"], "state": "settled" if i in gone else q["state"], "at": _list(p)[0], "what": q["what"]})
            return {"ok": True, "places": out, "version": self.version, **self.done_info()}

    def done_one(self, req):
        """One place in full, for its card and the map: the outline of what was worked on, the edges that are gone, the nodes that got another depth."""
        with self.lock:
            i = int(req["i"])
            if self.done is None or not 0 <= i < len(self.done.places):
                return {"ok": False, "message": "This place is not there any more."}
            q = self.done.places[i]
            run = self.done.runs[q["run"]]
            box = q.get("box")
            ring = q.get("outline") or ([[box[0], box[1]], [box[2], box[1]], [box[2], box[3]], [box[0], box[3]]] if box else [])
            flat = {**q, "ll": False}                 # edges and nodes are in the mesh's own coordinates
            d = np.asarray(q.get("depths") or [], float).reshape(-1, 3)
            old = np.asarray(q.get("old") or [], float).reshape(-1, 4)
            if not len(ring):                         # a point: what lies three rings round it
                v = int(((self.merc - self._done_map(q, q["at"])) ** 2).sum(axis=1).argmin())
                p = self.merc[np.unique(self.mesh.tri[self.mesh.ring_elements(np.array([v]), 3)])]
                view = _list([p.min(axis=0), p.max(axis=0)])
            else:
                view = _list(self._done_map(q, ring))
            step = next((s for s in run.get("steps") or [] if s.get("kind") == q["kind"]), {})
            return {"ok": True, "i": i, "kind": q["kind"], "state": "settled" if i in self._done_settled() else q["state"], "at": _list(self._done_map(q, q["at"]))[0], "what": q["what"], "why": q["why"],
                    "before": q.get("before") or {}, "after": q.get("after") or {}, "outline": _list(self._done_map(q, ring)), "view": view, "old": _list(self._done_map(flat, old).reshape(-1, 4)) if len(old) else [],
                    "depths": np.c_[self._done_map(flat, d[:, :2]), d[:, 2]].round(12).tolist() if len(d) else [], "target": q.get("target"), "cr": q.get("cr"), "model": q.get("model"), "when": run.get("when"),
                    "command": run.get("command"), "dems": step.get("dems") or [], "limit": step.get("limit")}

    def done_settle(self, req):
        """Take a place left for a person as dealt with (on: false: not after all)."""
        with self.lock:
            i = int(req["i"])
            if self.done is None or not 0 <= i < len(self.done.places) or self.done.places[i]["state"] != "left":
                return {"ok": False, "message": "This place is not there any more."}
            self.done.places[i]["settled"] = bool(req.get("on", True))
            return {"ok": True}
