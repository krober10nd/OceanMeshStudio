"""The viewer's side of making the mesh allow a time step (stepfix.py): one place at a time with a preview that can be adjusted, or all at once.

Author: Keith Roberts.
"""
from __future__ import annotations

import time

import numpy as np

from .. import progress as PROGRESS
from ..domain import inpoly, ring_edges
from ..mesh import WORK_ATTR as WORK
from .carrying import _list, _merc


class Stepping:
    """Part of State: step_fit, step_apply, step_all."""
    _stepped = None                                    # what the page is looking at: (Fix, mesh version)
    _step_seen = None                                 # what is worked out once for each version of the mesh: ((version, cr, velocity), Steps, {outline: area})

    def _step_asked(self, req):
        """The target, the Courant number and what may be done, from a request; or what is missing."""
        from .. import stepfix as SF
        from .. import timestep as TS
        m = self.mesh
        if m is None:
            return "There is no mesh yet."
        if self._real_depth(m) is None:
            return "The time step depends on the depth: interpolate the depths first."
        dt, cr = float(req.get("target") or 0), float(req.get("cr") or TS.LIMIT)
        if not dt > 0:
            return "Say which time step the mesh should allow."
        if not cr > 0:
            return "The largest Courant number must be more than zero."
        num = lambda k, d: d if req.get(k) in (None, "") else float(req[k])
        return dt, cr, {"move": bool(req.get("move", True)), "flip": bool(req.get("flip", True)), "remove": bool(req.get("remove", True)), "bed": bool(req.get("bed", False)), "coast": bool(req.get("coast", True)),
                        "max_turn": num("turn", 25.0), "quality": num("quality", SF.QUALITY), "most": num("most", SF.SHALLOWER), "fade": num("fade", None)}

    def step_fit(self, req):
        """Work out one place and tell the page what it would look like.  req: target (seconds), cr; node (one of the place's, from 0) and version (of the mesh the number holds for); outline (map
        coordinates) instead of the place's own, or reach (rings of elements round the place); move, flip, remove, bed (what may be done), quality, coast, turn, most, fade: as for stepfix.fit."""
        from .. import stepfix as SF
        from .. import timestep as TS
        t0 = time.time()
        with self.lock:
            asked = self._step_asked(req)
            if isinstance(asked, str):
                return {"ok": False, "message": asked}
            if int(req.get("version", self.version)) != self.version:
                return {"ok": False, "stale": True, "message": "The mesh has changed since: look at the places again."}
            dt, cr, opt = asked
            m, key = self.mesh, (self.version, cr, self.thresholds.velocity)
            if self._step_seen is None or self._step_seen[0] != key:
                self._step_seen = (key, TS.steps(m, cr, self.thresholds.velocity), {})
            S, areas = self._step_seen[1:]
            if req.get("outline"):
                q = np.asarray(req["outline"], float).reshape(-1, 2)
                if len(q) < 3:
                    return {"ok": False, "message": "An outline needs three corners or more."}
                line = self.view.from_merc(q)
            else:
                v = int(req.get("node") or 0)
                g = next((g for g in S.groups(dt) if (g == v).any()), None)
                if g is None:
                    return {"ok": False, "stale": True, "message": "Nothing is in the way there any more."}
                line = SF.outline_of(m, g, int(float(req.get("reach") or SF.RINGS)))
            name = line.tobytes()
            if name not in areas:
                if len(areas) > 30:
                    areas.clear()
                areas[name] = SF.area_of(m, line)
            if areas[name][0] is None:
                return {"ok": False, "message": "There is no node of the mesh inside this outline."}
            try:
                F = SF.fit(m, line, dt, cr=cr, velocity=self.thresholds.velocity, area=areas[name], **opt)
            except ValueError as e:
                return {"ok": False, "message": str(e)[:1].upper() + str(e)[1:] + "."}
            self._stepped = (F, self.version)
            mine = np.zeros(m.n_nodes, bool)
            mine[F.area.nodes[np.unique(F.area.mesh.tri[~F.area.mesh.frozen])]] = True             # all their elements are in the area
            here = TS.steps(F.mesh, cr, self.thresholds.velocity).node[np.unique(F.mesh.tri[~F.mesh.frozen])]
            others = S.node[~mine]
            after = min(float(here.min()), float(others.min()) if len(others) else np.inf)
            flow = SF.flow(F, m, self.view.lonlat, float(req.get("level") or 0)) if F.changed and self.view.georef else None
            return {**self._step_told(F, S), "whole": [S.now, after], "flow": flow, "seconds": round(time.time() - t0, 3)}

    def _step_told(self, F, S):
        from .. import timestep as TS
        from ..operators import _quality
        from ..quality import edge_lengths
        a, b = F.area.mesh, F.mesh
        P0, P1 = (self.view.to_merc(q.xy) for q in (a, b))
        ids = b.node_attrs[WORK] - 1
        was, now = (TS.steps(q, F.cr, F.velocity).node for q in (a, b))
        out = {}
        for k, q, P, lim in (("before", a, P0, was), ("after", b, P1, now)):
            t = q.tri[~q.frozen]
            used, inv = np.unique(t, return_inverse=True)
            out[k] = {"nodes": _list(P[used]), "tri": inv.reshape(-1, 3).tolist(), "limit": _list(np.minimum(lim[used], 1e6), 3)}
        # edges that are gone or new, by their nodes and where those were
        ea, eb = a.edges, b.edges
        na, nb = np.sort(F.area.nodes[ea], axis=1), np.sort(ids[eb], axis=1)
        moved = np.zeros(int(F.area.nodes.max()) + 2, bool)
        moved[ids[F.shift > 0]] = True
        code = lambda n: n[:, 0].astype(np.int64) * (int(F.area.nodes.max()) + 2) + n[:, 1]
        ka, kb = code(na), code(nb)
        gone = ~np.isin(ka, kb) | moved[na].any(axis=1)
        new = ~np.isin(kb, ka) | moved[nb].any(axis=1)
        pair = lambda P, e: _list(P[e].reshape(-1, 4)) if len(e) else []
        left = np.setdiff1d(F.area.nodes, ids)
        s = np.flatnonzero(F.shift > 0)
        low = lambda q: float(edge_lengths(q)[~q.frozen[np.maximum(q.edge_elems, 0)].any(axis=1)].min())
        bed = F.bed if F.bed is not None else np.zeros(b.n_nodes)
        kept = sum(1 for o in self.flow_kept if inpoly(_merc(self.view.lonlat(F.outline)), ring_edges([_merc(o["outline"])])).any() or
                   inpoly(_merc(o["outline"]), ring_edges([_merc(self.view.lonlat(F.outline))])).any()) if self.view.georef and self.flow_kept and F.changed else 0
        return {"ok": True, "outline": _list(self.view.to_merc(F.outline)), "target": F.target, "cr": F.cr, "limit": [F.was, F.dt], "done": F.done, **out, "gone": pair(P0, ea[gone]), "new": pair(P1, eb[new]),
                "moves": np.c_[P0[F._row[s]], P1[s]].round(12).tolist(), "removed_at": _list(P0[np.searchsorted(F.area.nodes, left)]) if len(left) else [],
                "bed": [[*p, round(float(v), 3)] for p, v in zip(P1[bed > 0.005].round(12).tolist(), bed[bed > 0.005])], "moved": F.moved, "farthest": round(float(F.shift.max(initial=0)), 2), "turned": F.turned, "removed": F.removed, "coastal": F.coastal,
                "shallower": F.shallower, "most": round(float(bed.max(initial=0)), 2), "share": round(float((100 * bed / np.maximum(np.asarray(b.depth) + bed, 1e-9)).max(initial=0)), 1), "quality": [round(v, 3) for v in F.quality],
                "edge": [round(low(a), 2), round(low(b), 2)], "left": F.left, "kept": kept, "changed": F.changed, "along": self._step_along(F, P0, P1)}

    def _step_along(self, F, P0, P1, n=161):
        """The bed along the longer way through the region, over the place that changes most: of the mesh now and as it would be, and of the elevation model."""
        from ..conveyance import Locator
        from ..transect import elevations
        ring = self.view.to_merc(F.outline)
        a, b = F.area.mesh, F.mesh
        d = np.abs(F.by) if (np.abs(F.by) > 0).any() else -self._step_seen[1].node[F.area.nodes[F._row]]
        c = P1[int(np.argmax(d))]
        u = np.linalg.svd(ring - ring.mean(axis=0), full_matrices=False)[2][0]
        reach = float(np.abs((ring - c) @ u).max())
        t = np.linspace(-reach, reach, 801)
        p = c + t[:, None] * u
        ok = inpoly(p, ring_edges([ring]))
        i = np.argmin(np.abs(np.where(ok, t, np.inf)))
        lo, hi = i, i
        while lo > 0 and ok[lo - 1]:
            lo -= 1
        while hi < len(t) - 1 and ok[hi + 1]:
            hi += 1
        p = c + np.linspace(t[lo], t[hi], n)[:, None] * u

        def bed(q, P):
            e, w = Locator(P[q.tri])(p)
            return np.where(e >= 0, -(np.asarray(q.depth, float)[q.tri[np.maximum(e, 0)]] * w).sum(axis=1), np.nan)
        if self.view.georef:
            ll = self.view.lonlat(self.view.from_merc(p))
            k = np.radians(ll)
            g = np.hypot(np.diff(k[:, 0]) * np.cos(k[1:, 1]), np.diff(k[:, 1])) * 6371000.0
            dems = self._dem_stack()
            model = elevations(dems, ll) if dems else np.full(n, np.nan)
        else:
            g, model = np.hypot(*np.diff(self.view.from_merc(p), axis=0).T), np.full(n, np.nan)
        return {"s": _list(np.r_[0, np.cumsum(g)], 2), "at": _list(p), "mesh": _list(bed(a, P0), 3), "new": _list(bed(b, P1), 3), "model": _list(model, 3)}

    def step_apply(self, req=None):
        """Put what the page is looking at into the mesh, as one undo step."""
        with self.lock:
            if self._stepped is None or self._stepped[1] != self.version:
                return {"ok": False, "stale": True, "message": "The mesh has changed since: look at the place again."}
            F = self._stepped[0]
            if not F.changed:
                return {"ok": False, "message": "There is nothing to apply: the mesh would stay as it is."}
            msg = f"Time step: the place allows {F.dt:.3g} s now (it was {F.was:.3g} s): " + self._step_words(F)
            r = {"ok": True, "changed": F.changed, "message": msg}
            if self._is_large():
                r = self._put(F.area, F.mesh, r)
                r.pop("_node_of", None)
                self.log.append(msg)
            else:
                r = {**r, **self._replace_mesh(F.put(self.mesh), msg), "changed": F.changed}
            self._stepped = None
            return r

    @staticmethod
    def _step_words(F):
        s = lambda n, one: f"{n:,} {one}{'s' if n != 1 else ''}"
        bits = [s(F.moved, "node") + " moved"] * (F.moved > 0) + [s(F.turned, "edge") + " turned"] * (F.turned > 0) + [s(F.removed, "node") + " removed"] * (F.removed > 0) + \
               [s(F.shallower, "node") + f" shallower (at most {float(F.bed.max()):.2g} m)" if F.shallower else ""] * (F.shallower > 0)
        return ", ".join(bits)

    def step_all(self, req):
        """A fix for every place in the way, without looking at each.  req: target, cr and what may be done, as for step_fit."""
        from .. import stepfix as SF
        t0 = time.time()
        with self.lock:
            asked = self._step_asked(req)
            if isinstance(asked, str):
                return {"ok": False, "message": asked}
            dt, cr, opt = asked
            try:
                r = SF.fix_all(self.mesh, dt, cr=cr, velocity=self.thresholds.velocity, say=lambda i, n: PROGRESS.stage(f"Place {i:,} of {n:,}"), **opt)
            except ValueError as e:
                return {"ok": False, "message": str(e)[:1].upper() + str(e)[1:] + "."}
            i, why = r.info, {}
            for q in i["left"]:
                why[q["why"]] = why.get(q["why"], 0) + 1
            out = {"left": why, "seconds": round(time.time() - t0, 2)}
            msg = "Time step: " + i["message"][:1].lower() + i["message"][1:]
            if not r.changed:
                self.log.append(msg)
                return {"ok": True, "changed": 0, "message": msg, **out}
            return {**self._replace_mesh(r.mesh, msg), **out, "changed": r.changed, "version": self.version}
