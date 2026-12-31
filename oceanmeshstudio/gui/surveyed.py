"""The viewer's side of heights from surveyed points (heights.py): looking, setting, and setting them again when the mesh or its depths are made anew.

Author: Keith Roberts.
"""
from __future__ import annotations

import os
from dataclasses import asdict
from pathlib import Path

import numpy as np

from ..crs import CRS, lonlat_to_merc
from ..heights import TO, UNITS, read_xyz, set_heights
from ..issues import Thresholds, find_issues

SHOWN = 6000                                         # points and places sent to the page to draw


def _num(v, default=None):
    return default if v in (None, "") else float(v)


def _options(req):
    """What set_heights takes, from a request (also as kept in a project)."""
    return {"to": req.get("to") or "weirs", "crs": (str(req.get("crs") or "").strip() or None), "within": _num(req.get("within"), 30.0), "take": req.get("take") or "at",
            "units": req.get("units") or "m", "down": bool(req.get("down")), "add": _num(req.get("add"), 0.0), "clear": _num(req.get("clear"))}


class Heights:
    """Part of State.  heights_kept: requests that are carried out again, one for each kind of target."""
    heights_kept = ()
    _xyz_read = None

    def _xyz(self, path):
        p = Path(path)
        key = (str(p), p.stat().st_mtime_ns if p.exists() else None)
        if self._xyz_read is None or self._xyz_read[0] != key:
            self._xyz_read = (key, read_xyz(p))
        return self._xyz_read[1]

    def heights(self, req):
        """Give weir crests or nodes the heights of an xyz file.  req: path, to ("weirs", "lines", "nodes"), crs, within, take, units, down, add, clear; region (a drawn
        area to stay in); dry (only look); keep (again when the mesh is generated or takes its depths)."""
        from .server import clean_path
        if not str(req.get("path") or "").strip():
            return {"ok": False, "message": "Choose the file with the points first."}
        path = clean_path(str(req["path"]))
        with self.lock:
            m = self.mesh
            if m is None:
                return {"ok": False, "message": "There is no mesh yet."}
            only = None
            if req.get("region"):
                only = np.zeros(m.n_nodes, bool)
                only[m.tri[self.region_mask(req["region"], 0)]] = True
            try:
                opt = _options(req)
                xyz = self._xyz(path)
                r = set_heights(m, xyz, lonlat=None if m.geographic else self.view.lonlat(m.xy) if self.view.georef else None, only=only, dry=bool(req.get("dry")), **opt)
            except (OSError, ValueError) as e:
                t = str(e)
                return {"ok": False, "message": t[:1].upper() + t[1:] + ("" if t.endswith(".") else ".")}
            i = r.info
            out = {"ok": True, "message": f"{Path(path).name}: {i['message']}", "set": i["set"], "missing": i["missing"], "low": i["low"], "raised": i["raised"], "now": i["now"], "was": i["was"],
                   "read": int(len(xyz)), "name": Path(path).name}
            if req.get("dry"):
                return {**out, "changed": 0, **self._heights_picture(xyz, opt, i)}
            self._push_undo()
            self._put_heights(r.mesh, opt["to"])
            rest = [k for k in self.heights_kept if k.get("to") != opt["to"]]
            if req.get("keep") and not req.get("region"):
                rest.append({"path": str(Path(path).resolve()), **opt})
            self.heights_kept = tuple(rest)
            self.log.append(out["message"])
            return {**out, "changed": r.changed, "layers": self._bc_layers() if opt["to"] == "weirs" else None, "values_changed": opt["to"] != "weirs",
                    "changed_categories": ["courant", "too_coarse", "steep_slope"], "kept": self.heights_info()}

    def _put_heights(self, mesh, to):
        self.mesh = mesh
        if to != "weirs":
            for k in ("depth", "courant", "timestep", "fine", "slope", "issues", "elevation"):
                self.fields.pop(k, None)
            self.report.issues.update(find_issues(mesh, Thresholds(**{**asdict(self.thresholds), "checks": ("courant", "too_coarse", "steep_slope")})).issues)
        self.version += 1

    def _heights_picture(self, xyz, opt, info):
        """The points and the places that take a height, on the map."""
        thin = lambda n: np.unique(np.linspace(0, n - 1, min(n, SHOWN)).astype(int))
        k = thin(len(xyz))
        if self.view.georef:
            c = CRS.parse(opt["crs"]) if opt["crs"] else None
            ll = xyz[k, :2] if c is None else np.asarray(c.to_lonlat(xyz[k, 0], xyz[k, 1]), float)
            P = lonlat_to_merc(ll[:, 0], np.clip(ll[:, 1], -84, 84))
        else:
            P = self.view.to_merc(xyz[k, :2])
        v, pairs = info["values"], info["pairs"]
        near = np.isfinite(v)
        if info["to"] == "weirs":                     # those without a height are shown too: they keep their crest
            near = np.ones(len(v), bool)
        q = np.flatnonzero(near)
        q = q[thin(len(q))]
        Q = self.merc[pairs[q]].mean(axis=1)
        return {"points": np.asarray(P).round(12).tolist(), "places": Q.round(12).tolist(), "values": [None if not np.isfinite(x) else round(float(x), 3) for x in v[q]]}

    def heights_info(self):
        return [{"to": k["to"], "what": TO[k["to"]], "name": Path(k["path"]).name} for k in self.heights_kept]

    def heights_forget(self, req):
        """Do not set them again: all, or one kind (to)."""
        self.heights_kept = tuple(k for k in self.heights_kept if req.get("to") and k["to"] != req["to"])
        return {"ok": True, "kept": self.heights_info()}

    def heights_again(self, mesh, lonlat=None, kinds=tuple(TO)):
        """The kept heights set on a mesh that was just made, or took its depths.  Returns (mesh, [(message, went well)])."""
        said = []
        for k in self.heights_kept:
            if k["to"] not in kinds:
                continue
            name = Path(k["path"]).name
            try:
                r = set_heights(mesh, self._xyz(k["path"]), lonlat=None if mesh.geographic else lonlat, **_options(k))
                mesh = r.mesh
                said.append((f"{name}: {r.info['message']}", True))
            except (OSError, ValueError) as e:
                said.append((f"the heights of {name} were not set again: {e}", False))
        return mesh, said

    def heights_doc(self, folder=None):
        """For the project file: where the points are, also relative to it."""
        out = []
        for k in self.heights_kept:
            e = dict(k)
            if folder is not None:
                try:
                    e["path_rel"] = Path(os.path.relpath(k["path"], Path(folder).resolve())).as_posix()
                except ValueError:                       # another drive
                    pass
            out.append(e)
        return out

    def heights_load(self, doc, find):
        """From a project file; returns the names of files that are gone."""
        kept, gone = [], []
        for e in doc.get("heights") or []:
            if not isinstance(e, dict) or e.get("to") not in TO or not e.get("path") or e.get("units", "m") not in UNITS:
                continue
            p = find(e)
            if p is None:
                gone.append(Path(str(e["path"]).replace("\\", "/")).name)
            kept.append({**{k: v for k, v in e.items() if k != "path_rel"}, "path": str(p or e["path"])})
        self.heights_kept = tuple(kept)
        return gone
