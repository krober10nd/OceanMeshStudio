"""Autosave: a copy of the viewer's unsaved work in the cache folder (see recovery.py), and offering it again after a crash.

What counts as unsaved is decided from the content: the mesh, and `rest` (nests with the layers they use, drawn or edited lines, constraint
sets, nodal attributes, discharge, the plan of nested meshes).  Both are compared with what they were when last opened or saved.

Author: Keith Roberts.
"""
from __future__ import annotations

import copy
import json
import threading
import time
import zlib

import numpy as np

from .. import debuglog as DEBUG
from .. import recovery as RC
from .. import rivers as RV

ROLES = ("role", "both", "fh", "fr", "fmax", "crest", "weirWidth", "weirSpacing")     # settings of a layer that change the build


def _crc(arrays):
    c = 0
    for a in arrays:
        c = zlib.crc32(np.ascontiguousarray(a).tobytes(), c)
    return c


class Autosave:
    """Mixed into server.State."""

    app, quitting, pages, pages_lock = False, False, 0, threading.Lock()       # run as an app (app.py); ending; pages open now (counted for an app)

    def at_work(self):
        from .. import progress as PROGRESS
        return bool((self.job and self.job.get("running")) or PROGRESS.active())

    def keep_copy(self):
        """Before an app ends by itself: copy the unsaved work once more.  False when there is some that has no copy."""
        req = self.__dict__.get("_last_req")
        if req is None or req.get("sample"):
            return True
        r = self.autosave(req)
        return bool(r.get("ok") and not r.get("busy") and (not r.get("unsaved") or r.get("at")))

    def _own_lines(self):
        """The line layers whose points are in no file: drawn on the map, or edited and not saved.  {layer id: [points]}."""
        out = {}
        for i, L in self.layers.items():
            if L.kind != "lines" or getattr(L, "generated", None) or L.info.get("levels"):       # contours are made again
                continue
            if getattr(L, "edited", False) or not L.info.get("path"):
                out[i] = list(L.parts)
        return out

    def _lines_key(self, i, parts):
        """A checksum of a layer's points; for a very large one, worked out again only after another edit."""
        last = (self.layers[i].__dict__.get("_edits") or [None])[-1]
        C = self.__dict__.setdefault("_line_keys", {})
        if last is not None and i in C and C[i][0] is last and C[i][1] == len(parts):       # the edit is held here, so nothing else is taken for it
            return C[i][2]
        k = _crc(parts)
        if last is not None:
            C[i] = (last, len(parts), k)
        return k

    def _attributes_key(self):
        """A short form of the nodal attributes, worked out once for each version of the mesh."""
        if getattr(self, "_f13_key", (None,))[0] != self.version:
            m = self.mesh
            names = [k for k in sorted(m.node_attrs) if k.startswith("f13:")] if m is not None else []
            self._f13_key = (self.version, [names, _crc(m.node_attrs[k] for k in names)] if names else None)
        return [self._f13_key[1], repr(sorted(self.f13_default_set))] if self._f13_key[1] else None

    def _rest(self, req, crcs):
        """Everything but the mesh that would be lost, as text to compare; "" when there is nothing."""
        st, ui = req.get("state") or {}, req.get("ui_layers") or {}
        sets = (self.build.get("csets") or {}).get("sets", [])
        flows = RV.flows_to_json(self.mesh) if self.mesh is not None else []
        r = {"nests": st.get("nests"), "merge": st.get("nest_plan"), "lines": crcs, "attributes": self._attributes_key(),
             "sets": [[int(q["nest"]), _crc([q["ll"], q["segs"]])] for q in sets], "flows": flows if any(flows) else None}
        if not any(r.values()):
            return ""
        if r["nests"]:
            r["layers"] = [[i, L.info.get("path"), {k: (ui.get(str(i)) or {}).get(k) for k in ROLES}] for i, L in self.layers.items() if not getattr(L, "generated", None)]
            r["views"] = st.get("views")
            r["stack"] = [st.get("dem_order"), st.get("dem_off")]
        return json.dumps(r, sort_keys=True, default=str)

    def unsaved(self, req):
        """What is not saved: {mesh, work}; work is the nests, the lines drawn, and the rest a project file keeps.  req: the page's project settings."""
        with self.lock:
            own = self._own_lines()
            rest, now = self._rest(req, {i: self._lines_key(i, q) for i, q in own.items()}), self.version if self.mesh is not None else None
            base = self.__dict__.get("_base") or {"mesh": now, "rest": rest}
            return {"mesh": now is not None and now != base["mesh"], "work": bool(rest and rest != base["rest"] and not req.get("sample"))}

    def quit(self, req):
        """End the viewer.  req: the page's project settings; discard: give up what is not saved (and its copy); sample: the layers and nests are only the sample's.
        With work that is not saved, or a mesh being made, nothing ends and the answer says so.  What is being written is finished first."""
        from .. import cancel as CANCEL
        if not req.get("discard"):
            running = bool(self.job and self.job.get("running"))
            if self.at_work():
                return {"ok": False, "running": "A mesh is being made" if running else "Something is still being worked on", "unsaved": {"mesh": False, "work": False}}
            u = self.unsaved(req)
            if u["mesh"] or u["work"]:
                return {"ok": False, "running": "", "unsaved": u, "title": self.mesh.title if self.mesh is not None else "", "nodes": int(self.mesh.n_nodes) if self.mesh is not None else 0}
        end = time.time() + 60
        while self.at_work():                                                         # stop what runs; a file being written is finished (cancel.unbroken)
            CANCEL.request()
            if time.time() > end:
                return {"ok": False, "message": "What is running does not stop. Try again in a moment" + ("." if self.app else ", or press Ctrl+C in the window the viewer was started from.")}
            time.sleep(0.05)
        copies = self.__dict__.setdefault("_autosaving", threading.Lock())
        with copies, self.lock:
            self.__dict__.setdefault("_session", RC.Session()).clear()
        DEBUG.record("note", message="viewer ended from the page")
        self.quitting = True
        return {"ok": True}

    def autosave(self, req):
        """Keep a copy of the unsaved work, if there is any and it changed since the last copy.  req: the page's project settings, and mark:
        'start' (a page opened), 'saved' (the project was saved or opened, or everything given up) or 'mesh' (the mesh was saved or opened).
        off: no copy is wanted; replaces: the restored copy this one takes the place of.  Returns {unsaved, at: time of the copy}, or {busy} when another action holds the session."""
        if self.quitting:
            return {"ok": True, "busy": True}
        self._last_req = {k: v for k, v in req.items() if k not in ("mark", "replaces")}
        if not self.__dict__.setdefault("_autosaving", threading.Lock()).acquire(blocking=False):
            return {"ok": True, "busy": True}
        try:
            return self._autosave(req)
        except OSError as e:                                            # a full disk, a folder that cannot be written
            DEBUG.error("autosave", e)
            return {"ok": False, "message": f"The unsaved work could not be copied to {RC.folder()} ({e.strerror or e}). Save it yourself; autosave will go on trying."}
        finally:
            self._autosaving.release()

    def _autosave(self, req):
        S = self.__dict__.setdefault("_session", RC.Session())
        K = self.__dict__.setdefault("_copy", {"mesh": None, "rest": None, "at": None, "file": None, "lines": {}})     # what the copy holds
        mark = req.get("mark")

        def drop(unsaved=False):
            S.clear()
            K.update(mesh=None, rest=None, at=None, file=None, lines={})
            return {"ok": True, "unsaved": unsaved, "at": None}
        # what there is, under the lock and quickly; the mesh is copied because large ones are edited in place
        if not self.lock.acquire(timeout=5.0 if mark else 0.25):
            return {"ok": True, "busy": True}
        try:
            own = self._own_lines()
            crc_lines = {i: self._lines_key(i, q) for i, q in own.items()}
            rest = self._rest(req, crc_lines)
            now = self.version if self.mesh is not None else None
            base = self.__dict__.get("_base")
            if base is None or mark == "saved":
                base = self._base = {"mesh": now, "rest": rest}
            elif mark == "mesh":
                base["mesh"] = now
            if req.get("off"):
                return drop(bool((now is not None and now != base["mesh"]) or (rest and rest != base["rest"])))
            if not ((now is not None and now != base["mesh"]) or (rest and rest != base["rest"])):
                return drop()
            if (now, rest) == (K["mesh"], K["rest"]) and S.dir is not None:
                return {"ok": True, "unsaved": True, "at": K["at"], "written": False}
            pdir, writes = S.open(), []
            number = self._copies = getattr(self, "_copies", 0) + 1          # files are never written over: the copy before stays whole

            def keep(e, L):
                i = e["id"]
                if K["lines"].get(i, (None,))[0] != crc_lines.get(i, -1):
                    K["lines"][i] = (crc_lines.get(i, -1), f"lines_{i}_{number}.npz")
                    writes.append((K["lines"][i][1], list(L.parts)))
                e["lines"] = K["lines"][i][1]
            layers, _ = self._project_layers(pdir, req.get("ui_layers") or {}, keep)
            mesh, arrays, file = None, None, None
            if self.mesh is not None:
                file = K["file"] if now == K["mesh"] and K["file"] else f"mesh_{number}.npz"
                if file != K["file"]:
                    arrays = RC.mesh_arrays(self.mesh)
                mesh = {"file": file, "nodes": int(self.mesh.n_nodes), "source": str(self.path) if self.path else "",
                        "nodal": {"within": True, **self._nodal_meta()}}
            doc = copy.copy(self._project_doc(req, layers, mesh))
            doc["mesh_history"], doc["earlier_meshes"] = copy.deepcopy(doc["mesh_history"]), copy.deepcopy(doc["earlier_meshes"])
            about = {"saved": time.time(), "title": self.mesh.title if self.mesh is not None else "", "nodes": int(self.mesh.n_nodes) if self.mesh is not None else 0,
                     "nests": len((req.get("state") or {}).get("nests") or []), "layers": len(layers), "project": str(getattr(self, "project_path", None) or "")}
        finally:
            self.lock.release()
        # written without the lock: editing goes on meanwhile
        t0 = time.time()
        try:
            for name, parts in writes:
                RC.write_lines(pdir / name, parts)
            if arrays is not None:
                RC.write_mesh_copy(pdir / file, arrays)
            S.finish(doc, about)
        except OSError:
            K["lines"] = {}                                             # some may not be there: all are written again next time
            raise
        K.update(mesh=now, rest=rest, at=about["saved"], file=file)
        if req.get("replaces"):                                          # the restored work has its own copy now
            try:
                RC.discard(req["replaces"])
            except ValueError:
                pass
        return {"ok": True, "unsaved": True, "at": about["saved"], "written": True, "seconds": round(time.time() - t0, 3)}

    def recovery(self, req):
        """The work of viewers that have ended (newest first), or discard one.  ask: only once for each viewer, so that a page that is
        reloaded does not ask again."""
        if req.get("discard"):
            try:
                RC.discard(req["discard"])
            except ValueError as e:
                return {"ok": False, "message": str(e)}
        if req.get("ask"):
            if getattr(self, "_asked", False):
                return {"ok": True, "work": []}
            self._asked = True
        return {"ok": True, "work": [{k: r[k] for k in ("id", "saved", "title", "nodes", "nests", "layers", "project")} for r in RC.ended()]}
