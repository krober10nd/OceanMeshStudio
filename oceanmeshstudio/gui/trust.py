"""The viewer's side of what tells whether a mesh can be relied on: the channels (conveyance.py; matching the mesh to them: carrying.py), the time step (timestep.py) and the quality report
(quality_report.py).

Author: Keith Roberts.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from .. import progress as PROGRESS
from ..crs import lonlat_to_merc, merc_to_lonlat
from ..domain import inpoly, ring_edges

SHOWN = 400                                          # rows sent to the page's lists


class Trust:
    """Part of State: check_channels, time_steps, report_file."""
    flow_check = None                                 # the last check: (Conveyance, mesh version, limit, what was asked)
    step_cr = 0.5
    report_page = None                                # the last report written, for the page to show

    def check_channels(self, req):
        """Cross-sections of the channels in the drawn area or a box.  req: region ({"type": "polygon" or "bbox", "coords": map coordinates}), level, widest, limit
        (percent), lines (layers to go square across, instead of finding the channels), or path (with overwrite) to write the last check."""
        from .. import conveyance as CV
        from .server import clean_path
        if req.get("path"):
            if self.flow_check is None:
                return {"ok": False, "message": "Check the channels first."}
            p = Path(clean_path(req["path"]))
            try:
                self.flow_check[0].write(p, overwrite=bool(req.get("overwrite")))
            except FileExistsError:
                return {"ok": False, "message": f"{p} exists; tick overwrite to replace it."}
            return {"ok": True, "path": str(p), "message": f"{len(self.flow_check[0]):,} cross-sections written to {p}"}
        t0 = time.time()
        with self.lock:
            m = self.mesh
            if m is None:
                return {"ok": False, "message": "There is no mesh yet."}
            if not self.view.georef:
                return {"ok": False, "message": "The mesh has no coordinate system: say which it is in first."}
            how = self._flow_how(req)
            if isinstance(how, str):
                return {"ok": False, "message": how}
            dems, how, asked, limit = how
            try:
                C = CV.check(m, dems, lonlat=self.view.lonlat(m.xy), **how)
            except ValueError as e:
                return {"ok": False, "message": str(e)[:1].upper() + str(e)[1:] + "."}
            self.flow_check = (C, self.version, limit, asked)
            self._find_regions(C, dems, limit)
        k = np.argsort(C.change, kind="stable")
        a, b = (lonlat_to_merc(p[k, 0], p[k, 1]).round(12).tolist() for p in (C.a, C.b)) if len(C) else ([], [])
        num = lambda v, n=2: np.asarray(v)[k].round(n).tolist() if len(C) else []
        msg = CV.summary(C, limit)
        self.log.append("channels: " + msg)
        return {"ok": True, "message": msg, "a": a, "b": b, "width": num(C.width, 1), "area": num(C.area_change, 1), "change": num(C.change, 1), "deep_model": num(C.deep_model), "deep_mesh": num(C.deep_mesh),
                "across": num(C.across, 1), "outside": num(C.outside, 1), "limit": limit, "level": C.level, "cell": C.cell, "source": C.source, "version": self.version, "more": C.more,
                "models": [L.name for L in dems if not getattr(L, "correction", False)], "doubt": np.asarray(C.doubt)[k].tolist() if len(C) else [],
                "doubts": [{"kind": d.kind, "words": d.words(), "path": lonlat_to_merc(*d.path.T).round(12).tolist(), "at": lonlat_to_merc(*d.at[None].T)[0].round(12).tolist(), "width": round(d.width, 1),
                            "depth": round(d.depth, 2)} for d in C.doubts], "regions": self._regions_told(), "flow": self.flow_info(), "seconds": round(time.time() - t0, 2)}

    def _flow_how(self, req):
        """What a request asks of the channel check: (elevation models, arguments, a key of them, limit), or what is missing."""
        from .. import conveyance as CV
        if not self.view.georef:
            return "The mesh has no coordinate system: say which it is in first."
        dems = self._dem_stack()
        if not dems:
            return "Add the elevation model the mesh should carry: the channels are compared with it."
        region, box, wanted = req.get("region") or {}, None, None
        if region.get("coords"):
            q = np.asarray(region["coords"], float).reshape(-1, 2)
            ll = merc_to_lonlat(q[:, 0], q[:, 1])
            box = [*ll.min(axis=0), *ll.max(axis=0)]
            if region.get("type") == "polygon" and len(q) > 2:
                edges = ring_edges([q])
                wanted = lambda p: inpoly(lonlat_to_merc(p[:, 0], p[:, 1]), edges)
        lines = None
        if req.get("lines"):
            lines = [np.asarray(p, float) for L in self._lines(req["lines"]) for p in L.parts]
        how = {"box": box, "lines": lines, "level": float(req.get("level") or 0), "widest": float(req.get("widest") or CV.WIDEST), "wanted": wanted, "right": self.flow_right}
        asked = json.dumps([region, req.get("lines"), how["level"], how["widest"], [np.asarray(c.path).tolist() for c in self.flow_cuts], [list(p) for p in self.flow_right], [L.name for L in dems]])
        return dems, how, asked, float(req.get("limit") or CV.LIMIT)

    def time_steps(self, req):
        """What holds the time step down.  req: cr (largest Courant number), target (seconds; empty: a suggestion)."""
        from .. import timestep as TS
        with self.lock:
            m = self.mesh
            if m is None:
                return {"ok": False, "message": "There is no mesh yet."}
            if self._real_depth(m) is None:
                return {"ok": False, "message": "The time step depends on the depth: interpolate the depths first."}
            if req.get("model") == "schism":
                return self._too_coarse(req)
            cr = float(req.get("cr") or TS.LIMIT)
            if not cr > 0:
                return {"ok": False, "message": "The largest Courant number must be more than zero."}
            if cr != self.step_cr:
                self.step_cr = cr
                self.fields.pop("timestep", None)
            S = TS.steps(m, cr, self.thresholds.velocity)
            target = req.get("target")
            asked = target not in (None, "")
            target = float(target) if asked else S.suggest()
            P, n, nodes = S.places(target, SHOWN)
            for p in P:
                p["merc"] = [float(v) for v in self.merc[p["node"]]]
                del p["xy"]
            return {"ok": True, "now": S.now, "cr": cr, "target": target, "suggested": not asked, "places": P, "n_places": n, "n_nodes": nodes, "ladder": S.ladder(), "nodes": int(len(S.order)), "version": self.version}

    def _too_coarse(self, req):
        """The other way round, for a model such as SCHISM: where the mesh is too coarse for the time step `target` (the one of the check, or 100 s, when it is empty)."""
        from .. import coarse as CO
        cr, dt = float(req.get("cr") or CO.LIMIT), req.get("target")
        if not cr > 0:
            return {"ok": False, "message": "The smallest Courant number must be more than zero."}
        asked = dt not in (None, "")
        dt = float(dt) if asked else self.thresholds.dt or 100.0
        S = CO.sizes(self.mesh, cr, self.thresholds.velocity)
        P, n, elems = S.places(dt, SHOWN)
        groups = S.groups(dt)[:len(P)]
        for p, g in zip(P, groups):
            q = self.merc[self.mesh.tri[g]].reshape(-1, 2)
            p["merc"], p["box"] = [float(v) for v in self.merc[self.mesh.tri[p["elem"]]].mean(axis=0)], [float(v) for v in (*q.min(axis=0), *q.max(axis=0))]
            del p["xy"]
        return {"ok": True, "model": "schism", "now": S.now, "cr": cr, "target": dt, "suggested": not asked, "places": P, "n_places": n, "n_elems": elems, "adds": S.nodes(dt),
                "dems": len(self._dem_stack()), "version": self.version}

    def _refine(self, m, req):
        """coarse.refine for the page.  req: dt, cr; elem and version: only the place this element is in; dems: whether new nodes take their depth from the elevation models."""
        from .. import coarse as CO
        dt, cr, only = float(req["dt"]), float(req.get("cr") or CO.LIMIT), None
        if req.get("elem") is not None:
            if req.get("version") != self.version:
                return {"ok": False, "stale": True, "message": "The mesh has changed since: look at the places again."}
            only = next((g for g in CO.sizes(m, cr, self.thresholds.velocity).groups(dt) if int(req["elem"]) in g), None)
            if only is None:
                return {"ok": False, "message": "This place is fine enough."}
        dems = self._dem_stack() if req.get("dems", True) and (m.geographic or self.view.georef) else []
        return CO.refine(m, dt, cr=cr, velocity=self.thresholds.velocity, only=only, dems=dems, place=None if m.geographic else self.view.lonlat, thresholds=self.thresholds,
                         say=lambda k, new, left: PROGRESS.stage(f"Round {k}: {new:,} nodes added, {left:,} elements too coarse"))

    def report_file(self, req):
        """Write the quality report.  req: path, overwrite, title, by, note, draft, channels (compare them too), pictures ([caption, PNG as a data address])."""
        from .. import quality_report as QR
        from .server import clean_path
        t0 = time.time()
        with self.lock:
            m = self.mesh
            if m is None:
                return {"ok": False, "message": "There is no mesh yet."}
            p = Path(clean_path(str(req.get("path") or "")))
            if not str(req.get("path") or "").strip():
                return {"ok": False, "message": "Say where the report goes."}
            if p.suffix.lower() not in (".html", ".htm"):
                p = p.with_name(p.name + ".html")
            if p.exists() and not req.get("overwrite"):
                return {"ok": False, "message": f"{p} exists; tick overwrite to replace it."}
            H = self.mesh_history
            C = self.flow_check[0] if self.flow_check and self.flow_check[1] == self.version else None
            try:
                text = QR.page(m, title=req.get("title"), by=str(req.get("by") or ""), note=str(req.get("note") or ""), draft=bool(req.get("draft")), thresholds=self.thresholds, issues=self.report,
                               made=(H[0].get("settings") if H else None), history=H, dems=self._dem_stack() if req.get("channels") else (), channels=C if req.get("channels") else None,
                               lonlat=self.view.lonlat(m.xy) if self.view.georef and not m.geographic else None, cr=self.step_cr, file=str(self.path) if self.path else None,
                               coordinates=None if m.geographic else (self.utm or None), extra=[tuple(x) for x in req.get("pictures") or []][:4])
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(text, encoding="utf-8")
            except (OSError, ValueError) as e:
                return {"ok": False, "message": f"The report was not written: {getattr(e, 'strerror', None) or e}"}
            self.report_page = text
        msg = f"Report written to {p} ({len(text) / 1e6:.1f} MB, {time.time() - t0:.1f} s)"
        self.log.append(msg)
        return {"ok": True, "path": str(p), "message": msg}

    def made_with(self, req):
        """What a mesh was made with, kept with its history: the nests with their sizes, the layers they use, weirs."""
        used, nests = {}, []

        def use(ids, role):
            for i in ids or []:
                L = self.layers.get(int(i)) if str(i).lstrip("-").isdigit() else None
                if L is None:
                    continue
                e = used.setdefault(str(int(i)), {"name": L.name, "role": role, "file": Path(str(L.path)).name if getattr(L, "path", None) else "", "crs": L.info.get("crs") or "",
                                                  "resolution": L.info.get("resolution_text") or ""})
                if role not in e["role"].split(", "):
                    e["role"] += ", " + role
        for n in req.get("nests") or []:
            if not n.get("enabled", True):
                continue
            nests.append({"name": n.get("name"), "h0": n.get("h0"), "floodplain": n.get("floodplain"), "flood": n.get("flood"), "size": {k: v for k, v in (n.get("size") or {}).items() if isinstance(v, (int, float, str, bool))}})
            use([n.get("outline")], "outline")
            use(n.get("shorelines"), "shoreline")
            use([n["flood"]] if n.get("flood") not in (None, "") else [], "floodplain")
            use(n.get("dems"), "elevation")
            use(n.get("constraints"), "kept as edges")
        for key, role in (("features", "refinement"), ("weirs", "weir")):
            use([f.get("id") for f in req.get(key) or []], role)
        use(req.get("channels"), "channel")
        return {"nests": nests, "layers": used, "weirs": [{"id": w.get("id"), "crest": w.get("crest") if w.get("crest") is not None else 1.0} for w in req.get("weirs") or []]}

