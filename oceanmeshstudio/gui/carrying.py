"""The viewer's side of matching the mesh to its channels (carry.py): one region at a time with a preview that can be adjusted, or all at once; corrections of the elevation model; and
what of it stays with the project.

Author: Keith Roberts.
"""
from __future__ import annotations

import time

import numpy as np

from ..crs import lonlat_to_merc, merc_to_lonlat
from ..domain import inpoly, ring_edges

SECTIONS = 60                                        # cross-sections of a region sent to the page with their profiles


def _merc(ll):
    ll = np.asarray(ll, float).reshape(-1, 2)
    return lonlat_to_merc(ll[:, 0], ll[:, 1])


def _list(a, n=12):
    """A table for the page: None where there is no value."""
    a = np.round(np.asarray(a, float), n)
    return np.where(np.isfinite(a), a, None).tolist()


class Carrying:
    """Part of State: channel_fit, channel_apply, carry_channels, flow_doubt."""
    flow_cuts = ()                                    # corrections laid over the elevation models: conveyance.Cut
    flow_right = ()                                   # places (longitude, latitude) where the elevation model is right although it looks wrong
    flow_kept = ()                                    # regions the user has applied, with their settings: matched again whenever the mesh takes its depths
    flow_again = None                                 # the request that matched every flagged channel, if one did: made again too
    _cut_layers = None
    _regions = ()                                     # of the last check
    _regions_of = None                                # the version of the mesh they still hold for: applying one leaves the others as they are
    _fit = None                                       # what the page is looking at: (Fit, mesh version, cut, what to keep)
    _flow_seen = None                                 # what is worked out once for each version of the mesh

    # -- the regions of a check
    def _find_regions(self, C, dems, limit):
        from .. import carry as CA
        self._fit, self._regions_of = None, self.version
        self._regions = tuple(CA.regions(C, dems, limit)) if self._real_depth(self.mesh) is not None else ()

    def _regions_told(self):
        C = self.flow_check[0]
        from ..carry import _length
        return [{"outline": _list(_merc(r.outline)), "axis": _list(_merc(r.axis)), "at": _list(_merc(r.axis[len(r.axis) // 2:][:1])[0]), "width": round(r.width, 1), "length": round(_length(r.axis), 1),
                 "flagged": int(len(r.rows)), "worst": round(r.worst, 1), "doubts": [{"row": int(j), "words": C.doubts[j].words(), "width": round(C.doubts[j].width, 1), "depth": round(C.doubts[j].depth, 2),
                                                                                    "at": _list(_merc(C.doubts[j].at)[0])} for j in r.doubts]} for r in self._regions]

    # -- one region, looked at before anything is changed
    def channel_fit(self, req):
        """Work out one region and tell the page what it would look like.  req: row (of the check's regions); outline (map coordinates) instead of the region's own, or reach (channel widths that it goes on past the flagged part); flow, deepest, add, keep_step,
        pins ([x, y, metres below the level]); cut ({"row": which doubt, "width", "depth"}) to open the channel where the elevation model closes it."""
        from .. import carry as CA
        from .. import conveyance as CV
        t0 = time.time()
        with self.lock:
            m = self.mesh
            if m is None:
                return {"ok": False, "message": "There is no mesh yet."}
            if self._real_depth(m) is None:
                return {"ok": False, "message": "This changes the depths: interpolate the depths first."}
            if self.flow_check is None or self._regions_of != self.version:
                return {"ok": False, "stale": True, "message": "The mesh has changed since the channels were checked: check them again."}
            C, _, limit, _ = self.flow_check
            k = int(req.get("row") or 0)
            if not 0 <= k < len(self._regions):
                return {"ok": False, "message": "There is no such channel."}
            region, dems, cuts = self._regions[k], self._dem_stack(), []
            c = req.get("cut")
            if c:
                d = C.doubts[int(c["row"])]
                w, h = float(c.get("width") or d.width), float(c.get("depth") or d.depth)
                if not (w > 0 and h > 0):
                    return {"ok": False, "message": "The channel's width and depth must be more than zero."}
                cuts = [CV.Cut(d.path, w, h, d.level)]
                dems = CV.corrected(dems, cuts)
            if req.get("reach") is not None and float(req["reach"]) != CA.REACH and not req.get("outline"):
                region = CA.regrow(C, region, dems, max(float(req["reach"]), 0.0)) or region
            if req.get("outline"):
                q = np.asarray(req["outline"], float).reshape(-1, 2)
                if len(q) < 3:
                    return {"ok": False, "message": "An outline needs three corners or more."}
                new = CA.region_in(merc_to_lonlat(q[:, 0], q[:, 1]), dems, C.level, C.cell, region.width)
                if new is None or len(new.axis) < 2:
                    return {"ok": False, "message": "There is no water inside this outline."}
                region = CA.Region(new.outline, new.axis, new.width, region.rows, region.doubts, region.worst, region.lines)
            place = self.view.lonlat
            seen = self._flow_seen
            if seen is None or seen[0] != self.version:
                from ..timestep import steps
                seen = self._flow_seen = (self.version, steps(m), CA.Finder(m, place), {})
            S, finder, areas = seen[1:]
            key = region.outline.tobytes()
            if key not in areas:
                if len(areas) > 30:
                    areas.clear()
                areas[key] = CA.area_of(m, region, place, finder)
            if areas[key] is None:
                return {"ok": False, "message": "The mesh has no elements inside this outline."}
            pins = [(*merc_to_lonlat(np.array([p[0]]), np.array([p[1]]))[0], max(float(p[2]), 0.0)) for p in req.get("pins") or []]
            opt = {"flow": float(req["flow"] if req.get("flow") is not None else CA.FLOW), "deepest": float(req.get("deepest") or CA.DEEPEST), "add": bool(req.get("add", True))}
            keep = bool(req.get("keep_step", True))
            try:
                F = CA.fit(m, dems, region, level=C.level, limit=limit, widest=float(req.get("widest") or CV.WIDEST), step=S.now if keep else 0, place=place, pins=pins, cuts=cuts, right=self.flow_right,
                           area=areas[key], **opt)
            except ValueError as e:
                return {"ok": False, "message": str(e)[:1].upper() + str(e)[1:] + "."}
            self._fit = (F, self.version, cuts, {"outline": region.outline.tolist(), "axis": region.axis.tolist(), "width": region.width, "lines": region.lines.tolist(), "keep_step": keep, "limit": limit, "level": C.level,
                                                 "pins": [list(map(float, p)) for p in pins], **opt})
            core = np.zeros(m.n_nodes, bool)
            core[F.area.nodes] = True
            others = S.node[~core]
            dt = min(F.dt, float(others.min()) if len(others) else np.inf)
            return {**self._fit_told(F, dems, limit), "row": k, "dt": [S.now, dt], "seconds": round(time.time() - t0, 3)}

    def _fit_told(self, F, dems, limit):
        from .. import carry as CA
        place, lv = self.view.lonlat, F.before.level
        P = _merc(place(F.mesh.xy))
        T = F.mesh.tri[~F.mesh.frozen]
        used, inv = np.unique(T, return_inverse=True)
        by = F.by
        s, at, zd, z0, z1 = CA.profile(F, dems, lv, place)
        A, B = F.before, F.after
        k = np.arange(len(A)) if len(A) == len(B) else np.zeros(0, int)
        ends = [_merc(q) if len(q) else np.zeros((0, 2)) for q in (A.a, A.b)]
        # in order along the channel
        q = _merc(F.region.axis)
        d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
        t = np.linspace(0, d[-1], 400)
        line = np.c_[np.interp(t, d, q[:, 0]), np.interp(t, d, q[:, 1])]
        out = []
        if len(k):
            from scipy.spatial import cKDTree
            mid = (ends[0] + ends[1]) / 2
            where = t[cKDTree(line).query(mid)[1]] / max(d[-1], 1e-300)
            k = np.argsort(where, kind="stable")
            if len(k) > SECTIONS:                      # those that are flagged, and the rest evenly
                bad = np.isin(k, np.union1d(CA.flagged(A, limit), CA.flagged(B, limit)))
                rest = np.flatnonzero(~bad)
                k = k[np.sort(np.r_[np.flatnonzero(bad)[:SECTIONS], rest[np.linspace(0, len(rest) - 1, max(SECTIONS - int(bad.sum()), 0)).astype(int)]])] if len(rest) else k[:SECTIONS]
            f = np.linspace(0, 1, 81)
            X = (ends[0][k][:, None] + f[None, :, None] * (ends[1] - ends[0])[k][:, None]).reshape(-1, 2)
            Z = [v.reshape(len(k), -1) for v in (CA.elevations(dems, merc_to_lonlat(X[:, 0], X[:, 1])), CA._read(F.area.mesh, X, place), CA._read(F.mesh, X, place))]
            L = np.hypot(*(ends[1] - ends[0])[k].T) * CA._metres(mid[k])
            out = [{"a": _list(ends[0][i]), "b": _list(ends[1][i]), "s": round(float(where[i] * s[-1]), 1), "length": round(float(L[j]), 1), "width": round(float(A.width[i]), 1), "was": round(float(A.change[i]), 1),
                    "now": round(float(B.change[i]), 1), "doubt": bool(A.doubted[i]), "model": _list(Z[0][j], 2), "mesh": _list(Z[1][j], 2), "new": _list(Z[2][j], 2)} for j, i in enumerate(k)]
        bad = lambda C: int(len(CA.flagged(C, limit)))
        worst = lambda C: round(float(C.change[np.argmax(np.abs(np.where(C.doubted & (C.change > 0), 0, C.change)))]), 1) if len(C) else None
        n = F.n_old
        moved = np.abs(by[:n]) > 1e-3
        return {"ok": True, "outline": _list(_merc(F.region.outline)), "axis": _list(q), "width": round(F.region.width, 1), "level": lv, "limit": limit,
                "nodes": _list(P[used]), "tri": inv.reshape(-1, 3).tolist(), "by": _list(by[used], 3), "added": _list(P[F.added]) if len(F.added) else [], "n_added": int(len(F.added)),
                "deeper": int((by[:n][moved] > 0).sum()), "shallower": int((by[:n][moved] < 0).sum()), "most": [round(float(max(by[:n].max(), 0)), 2), round(float(max(-by[:n].min(), 0)), 2)],
                "flagged": [bad(A), bad(B)], "worst": [worst(A), worst(B)], "ruled": F.ruled, "changed": F.changed,
                "along": {"s": _list(s, 1), "at": _list(at), "model": _list(zd, 2), "mesh": _list(z0, 2), "new": _list(z1, 2)}, "sections": out}

    def channel_apply(self, req=None):
        """Put what the page is looking at into the mesh, as one undo step."""
        with self.lock:
            if self._fit is None or self._fit[1] != self.version:
                return {"ok": False, "stale": True, "message": "The mesh has changed since: look at the channel again."}
            F, _, cuts, keep = self._fit
            if not F.changed and not cuts:
                return {"ok": False, "message": "There is nothing to apply: the mesh would stay as it is."}
            before = self._flow_state()
            k, a = F.changed, len(F.added)
            lost = lambda C: max(0.0, -float(C.change.min())) if len(C) else 0.0
            msg = (f"Channel matched: the largest loss was {lost(F.before):.0f}% and is {lost(F.after):.0f}%; {k - a:,} node{'s' if k - a != 1 else ''} changed depth" + (f", {a:,} added" if a else "")
                   + ("; the channel was opened in the elevation models" if cuts else ""))
            r = {"ok": True, "changed": k, "message": msg}
            if k:
                if self._is_large():
                    r = self._put(F.area, F.mesh, r)
                    r.pop("_node_of", None)
                    self.log.append(msg)
                else:
                    r = {**r, **self._replace_mesh(F.put(self.mesh), msg), "changed": k}
                self.undo[-1][0]._flow = before
            else:
                self.log.append(msg)
            self.flow_cuts = (*self.flow_cuts, *cuts)
            self.fields.pop("elevation", None)
            q = _merc(F.region.outline)
            same = lambda o: inpoly(_merc(o["outline"]), ring_edges([q])).mean() > 0.8           # the same channel once more: the latest counts
            self.flow_kept = (*(o for o in self.flow_kept if not same(o)), keep) if k else self.flow_kept
            self._fit, self._regions_of = None, self.version
            return {**r, "flow": self.flow_info()}

    # -- all at once
    def carry_channels(self, req):
        """Match every flagged channel without looking at each (carry.py).  req: as check_channels, and flow, deepest, add, keep_step, keep (do it again whenever the mesh takes its depths);
        or again: the regions that were applied, and all others if that was asked."""
        from .. import carry as CA
        t0 = time.time()
        with self.lock:
            m = self.mesh
            if m is None:
                return {"ok": False, "message": "There is no mesh yet."}
            again = bool(req.get("again"))
            if again and not self.flow_again and not self.flow_kept:
                return {"ok": True, "changed": 0, "message": "Nothing is kept to be done again."}
            if self._real_depth(m) is None:
                return {"ok": False, "message": "This changes the depths: interpolate the depths first."}
            now, i, said = m, None, []
            steps = [None] if not again else ([self.flow_kept] if self.flow_kept else []) + ([None] if self.flow_again else [])
            ask = dict(self.flow_again or {}) if again else req
            how = self._flow_how(ask)
            if isinstance(how, str):
                return {"ok": False, "message": how}
            dems, how, asked, limit = how
            last = self.flow_check
            C = last[0] if last and last[1] == self.version and last[3] == asked else None
            try:
                for kept in steps:
                    only = opt = None
                    if kept is not None:
                        now_step = None
                        only = [(CA.Region(np.asarray(o["outline"], float), np.asarray(o["axis"], float), float(o["width"]), lines=np.asarray(o.get("lines") or [], float).reshape(-1, 2, 2)),
                                 {"flow": o["flow"], "deepest": o["deepest"], "add": o["add"], "pins": o["pins"], **({} if o["keep_step"] else {"step": 0}), "limit": o["limit"], "level": o["level"]}) for o in kept]
                        opt = {"limit": limit}
                    else:
                        now_step = None if ask.get("keep_step", True) else 0
                        opt = {"limit": limit, "flow": float(ask["flow"] if ask.get("flow") is not None else CA.FLOW), "deepest": float(ask.get("deepest") or CA.DEEPEST), "add": bool(ask.get("add", True))}
                    r = CA.carry(now, dems, C if now is m else None, step=now_step, place=self.view.lonlat, only=only, **opt, **how)
                    now, i = r.mesh, r.info
                    said.append(i["message"])
            except ValueError as e:
                return {"ok": False, "message": str(e)[:1].upper() + str(e)[1:] + "."}
            before = self._flow_state()
            if not again:
                self.flow_again = {k: req[k] for k in ("level", "widest", "limit", "lines", "deepest", "flow", "add", "keep_step") if req.get(k) is not None} if req.get("keep") and not req.get("region") else None
            msg = "Channels: " + said[-1] if len(said) < 2 or "nothing to change" not in said[-1] else "Channels: " + said[0]
            n = min(m.n_nodes, now.n_nodes)
            changed = int((np.abs(np.asarray(now.depth)[:n] - np.asarray(m.depth)[:n]) > 1e-3).sum()) + now.n_nodes - m.n_nodes
            out = {"left": i["left"], "flow": self.flow_info(), "seconds": round(time.time() - t0, 2)}
            if not changed:
                self.log.append(msg)
                return {"ok": True, "changed": 0, "message": msg, **out}
            back = self._replace_mesh(now, msg)
            self.undo[-1][0]._flow = before
            return {**back, **out, "changed": changed, "n_added": now.n_nodes - m.n_nodes, "version": self.version}

    # -- where the elevation model seems wrong
    def _with_cuts(self, dems):
        """Elevation models with the channel corrections over them."""
        from ..conveyance import corrected
        if not self.flow_cuts or not dems:
            return dems
        key = (tuple(id(L) for L in dems), self.flow_cuts)
        if self._cut_layers is None or self._cut_layers[0] != key:
            self._cut_layers = (key, corrected(dems, self.flow_cuts))
        return self._cut_layers[1]

    def flow_doubt(self, req):
        """Settle doubtful places of the last check.  req: do "right" (the elevation model is right) for the rows `which` (all without it); or "forget", with the row to take back: cut, right or
        kept, or again (true)."""
        with self.lock:
            if req.get("do") == "forget":
                if req.get("again"):
                    self.flow_again = None
                    return {"ok": True, "changed": 0, "message": "Not matched again; the mesh keeps what it has.", "flow": self.flow_info()}
                for name, k in (("flow_cuts", req.get("cut")), ("flow_right", req.get("right")), ("flow_kept", req.get("kept"))):
                    if k is not None and 0 <= int(k) < len(getattr(self, name)):
                        setattr(self, name, tuple(v for i, v in enumerate(getattr(self, name)) if i != int(k)))
                self.fields.pop("elevation", None)
                return {"ok": True, "changed": 0, "message": "Taken back. Depths the mesh has taken stay until they are interpolated again (or Ctrl+Z).", "flow": self.flow_info()}
            if self.flow_check is None:
                return {"ok": False, "message": "Check the channels first."}
            D = self.flow_check[0].doubts
            some = [D[int(i)] for i in (req["which"] if req.get("which") is not None else range(len(D))) if 0 <= int(i) < len(D)]
            if not some:
                return {"ok": False, "message": "There is no doubtful place to settle."}
            self.flow_right = (*self.flow_right, *(tuple(float(v) for v in d.at) for d in some))
            return {"ok": True, "changed": 0, "message": f"The elevation model is taken as right at {len(some):,} place{'s' if len(some) != 1 else ''}.", "flow": self.flow_info()}

    # -- what stays
    def flow_info(self):
        """For the page: the corrections, the places taken as right, and what is done again."""
        return {"cuts": [{"path": _list(_merc(c.path)), "width": round(c.width, 1), "depth": round(c.depth, 2)} for c in self.flow_cuts],
                "right": [_list(_merc(p)[0]) for p in self.flow_right], "kept": [{"outline": _list(_merc(o["outline"])), "width": round(o["width"], 1)} for o in self.flow_kept], "again": self.flow_again}

    def _flow_state(self):
        return self.flow_cuts, self.flow_right, self.flow_kept, self.flow_again

    def _flow_back(self, src, dst, step):
        """Undo or redo a step (step()), and with it the corrections and regions that came with it."""
        top = src[-1][0] if src else None
        was, now = getattr(top, "_flow", None), self._flow_state()
        if was is not None:
            del top._flow
        r = step()
        if was is not None and r.get("ok"):
            self.flow_cuts, self.flow_right, self.flow_kept, self.flow_again = was
            self.fields.pop("elevation", None)
            if dst:
                dst[-1][0]._flow = now
        return r

    def flow_forget(self):
        self.flow_cuts, self.flow_right, self.flow_kept, self.flow_again, self.flow_check, self._regions, self._fit, self._flow_seen = (), (), (), None, None, (), None, None

    def flow_doc(self):
        """For the project file."""
        return {"cuts": [{"path": np.asarray(c.path).tolist(), "width": c.width, "depth": c.depth, "level": c.level} for c in self.flow_cuts], "right": [list(p) for p in self.flow_right],
                "kept": list(self.flow_kept), "again": self.flow_again}

    def flow_load(self, doc, idmap):
        from ..conveyance import Cut
        self.flow_forget()
        d = doc.get("channels") if isinstance(doc.get("channels"), dict) else {}
        self.flow_cuts = tuple(Cut(np.asarray(c["path"], float).reshape(-1, 2), float(c["width"]), float(c["depth"]), float(c.get("level") or 0)) for c in d.get("cuts") or [])
        self.flow_right = tuple(tuple(float(v) for v in p) for p in d.get("right") or [])
        self.flow_kept = tuple(d.get("kept") or [])
        a = d.get("again")
        if a and a.get("lines"):
            a = {**a, "lines": [idmap[str(i)] for i in a["lines"] if str(i) in idmap]}
            if not a["lines"]:
                a = None                               # its lines are gone: the channels found from the banks are not what was asked
        self.flow_again = a or None
