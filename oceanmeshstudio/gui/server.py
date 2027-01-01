"""Lightweight mesh quality viewer: a standard-library HTTP server and one WebGL2 page.

    python -m oceanmeshstudio gui fort.14 [--port 8765] [--utm 18N] [--dt 2.0]

The server keeps the mesh in memory and sends it to the browser in spatial chunks of flat float32 arrays
(three vertices per element, positions relative to each chunk's origin in Web Mercator), so meshes of several
million elements draw at interactive rates on an ordinary graphics card.  Element colours (quality, angles,
area change, valence, size, depth, Courant number, slope, or the worst issue) are sent as one float per
element.  Issues are drawn as markers.  Basemaps are raster tiles fetched by the browser.

Edits (one operator, or a hill-climbing sequence, on a drawn polygon, a box, the view or the issues) are run
on patches; only the chunks the edit touched are sent again.  Every edit can be undone.

Author: Keith Roberts.
"""
from __future__ import annotations

import base64
import json
import re
import shutil
import math
import threading
import time
import traceback
from dataclasses import asdict
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np

from .. import operators as O
from .. import quality as Q
from ..crs import ViewTransform, lonlat_to_merc, merc_to_lonlat, mesh_crs
from .. import geodata as G
from .. import meshgen as MG
from .. import domain as ED
from .. import edgefx as EF
from .. import globe
from .. import boundary as BC
from .. import meshops as MO
import os
import select
import string
from ..io import read_mesh, write_mesh
from ..issues import CATEGORY_INFO, Thresholds, find_issues, update_report
from ..mesh import Mesh
from ..patch import points_in_polygon, select_elements
from ..weirs import check_weirs, cut_back
from ..pipeline import DEFAULT_SEQUENCE, Objective, apply_on_region, improve

HERE = Path(__file__).resolve().parent

FIELD_RANGES = {"quality": (0.0, 1.0), "min_angle": (0.0, 60.0), "max_angle": (60.0, 180.0), "area_change": (0.0, 1.0),
                "valence": (3.0, 10.0), "courant": (0.0, 1.0), "fine": (0.0, 0.8), "slope": (0.0, 0.1)}
# draw order and code of the "issues" colouring (most severe first)
ISSUE_ORDER = ["inverted", "nonmanifold_edge", "pinched_boundary", "dangling", "one_element_hole", "duplicate_node",
               "duplicate_elem", "disconnected", "bridge", "tiny_island", "low_quality", "small_angle", "large_angle",
               "high_valence", "low_valence", "courant", "too_coarse", "area_change", "steep_slope", "unused_node"]


ENDED = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>OceanMeshStudio has ended</title><style>
body { margin:0; height:100vh; display:grid; place-content:center; text-align:center; font:15px system-ui, sans-serif; background:#eef1f3; color:#1d2a33; } b { font-size:20px; } p { color:#51606b; }
@media (prefers-color-scheme: dark) { body { background:#151b20; color:#e6ebee; } p { color:#a4b0b8; } }
</style></head><body><main><b>OceanMeshStudio has ended</b><p>You can close this window. To start it again, start the program as before.</p></main></body></html>"""


class ChunkTree:
    """k-d split of element centroids into leaves of at most `leaf` elements.  The split planes are fixed at
    build time so that chunk identities survive edits."""

    def __init__(self, pts, leaf=150000):
        self.axis, self.value, self.left, self.right, self.leaf_of = [], [], [], [], []
        self.n_leaves = 0
        self.of = np.zeros(len(pts), np.int64)                   # the leaf of each point it was made from
        parts = self._split(pts, np.arange(len(pts)), leaf, 0)
        self._number(parts)

    def _split(self, pts, idx, leaf, depth):
        """(axis, value, both sides), or the points of a leaf; the sides of the first few planes at the same time."""
        if len(idx) <= leaf or depth > 20:
            return idx
        p = PAR.take(pts, idx)
        wide = [p[:, k].max() - p[:, k].min() for k in (0, 1)]
        ax = int(wide[1] > wide[0])
        x = p[:, ax].copy()
        v = float(np.median(x))
        lo = x < v
        if lo.all() or (~lo).all():
            return idx
        sides = (idx[lo], idx[~lo])
        go = lambda i: self._split(pts, sides[i], leaf, depth + 1)
        return (ax, v, *(PAR.over(go, (0, 1)) if depth < 6 else (go(0), go(1))))

    def _number(self, part):
        node = len(self.axis)
        self.axis.append(-1); self.value.append(0.0); self.left.append(-1); self.right.append(-1); self.leaf_of.append(-1)
        if not isinstance(part, tuple):
            self.leaf_of[node] = self.n_leaves
            self.of[part] = self.n_leaves
            self.n_leaves += 1
            return node
        self.axis[node], self.value[node] = part[0], part[1]
        self.left[node] = self._number(part[2])
        self.right[node] = self._number(part[3])
        return node

    def assign(self, pts):
        node = np.zeros(len(pts), np.int64)
        axis, value = np.array(self.axis), np.array(self.value)
        left, right, leaf_of = np.array(self.left), np.array(self.right), np.array(self.leaf_of)
        for _ in range(64):
            inner = axis[node] >= 0
            if not inner.any():
                break
            k = np.flatnonzero(inner)
            go_left = pts[k, axis[node[k]]] < value[node[k]]
            node[k] = np.where(go_left, left[node[k]], right[node[k]])
        return leaf_of[node]


from .. import cancel as CANCEL
from .. import progress as PROGRESS
from .. import debuglog as DEBUG
from .. import wind as W
from .. import recovery as RC
from .. import rivers as RV
from .. import parallel as PAR
from .. import speed as SPEED
from .. import workarea as A
from .autosave import Autosave
from .batch import Batch
from . import files as FILES
from .files import Files
from .surveyed import Heights
from .carrying import Carrying
from .done import Done
from .stepping import Stepping
from .trust import Trust
from .localedit import LocalEdits


def _stop_check_safe():
    try:
        CANCEL.check()
    except AttributeError:
        pass


def _build():
    from .. import build_info, version_text
    return {**build_info(), "text": version_text()}


ICON_FILES = {"favicon.ico": "image/x-icon", "icon-192.png": "image/png", "apple-touch-icon.png": "image/png"}
QUICK_PATHS = {"/api/build/forming", "/api/done", "/api/done/one", "/api/done/settle", "/api/cancel", "/api/hover", "/api/inspect", "/api/node_at", "/api/pick", "/api/build/size_at", "/api/edge_labels", "/api/size_check",
               "/api/debug/client", "/api/debug/report", "/api/node_plan", "/api/interp/note", "/api/build/transition",
               "/api/bc/hover", "/api/bc/at", "/api/bc/list", "/api/rivers", "/api/build/time", "/api/files", "/api/examples/find", "/api/cores", "/api/autosave", "/api/quit", "/api/recovery", "/api/transect", "/api/channels/check", "/api/channels/fit", "/api/timestep", "/api/timestep/fit", "/api/report/file", "/api/recent", "/api/dropped"}          # never reset a pending stop
CONTOUR_WINDOW_CELLS = 25_000_000                   # grids larger than this are contoured over the area in view


BAD_NAME = re.compile(r'[<>:"/\\\\|?*\x00-\x1f]')
RESERVED = {"con", "prn", "aux", "nul", *(f"{d}{i}" for d in ("com", "lpt") for i in range(1, 10))}


def mesh_name(text):
    """A mesh name that is also a file name on Windows, macOS and Linux; ValueError says what is wrong with it."""
    s = " ".join(str(text or "").split())
    if s.lower().endswith((".14", ".grd")):
        s = s[: s.rindex(".")].rstrip()
    if not s:
        raise ValueError("Give the mesh a name.")
    bad = BAD_NAME.findall(s)
    if bad:
        raise ValueError("The name cannot hold " + " ".join(dict.fromkeys(bad)) + " because it is also the file's name.")
    if len(s) > 80 or s.endswith(".") or s.startswith(".") or s.split(".")[0].lower() in RESERVED:
        raise ValueError("That name cannot be used for a file: choose another (at most 80 characters, no full stop at either end).")
    return s


def free_path(folder, name, ext=".14"):
    """folder/name.14, or name_2, name_3 ... when that file is there already."""
    p, k = Path(folder) / f"{name}{ext}", 1
    while p.exists():
        k += 1
        p = Path(folder) / f"{name}_{k}{ext}"
    return p


def shared_edges(tri, n_nodes):
    """Pairs (rows of tri) that share an edge."""
    t = np.asarray(tri, np.int64)
    he = np.concatenate([t[:, [1, 2]], t[:, [2, 0]], t[:, [0, 1]]])
    key = np.minimum(he[:, 0], he[:, 1]) * n_nodes + np.maximum(he[:, 0], he[:, 1])
    o = np.argsort(key, kind="stable")
    k = np.flatnonzero(key[o][1:] == key[o][:-1])
    return np.c_[o[k] % len(t), o[k + 1] % len(t)] if len(t) else np.zeros((0, 2), np.int64)


def _whole_box(bbox):
    """A view's box; sides without an end (a sphere seen from far out: sent as null) reach everywhere."""
    return [d if v is None else v for v, d in zip(bbox, (-1e30, -1e30, 1e30, 1e30))]


class State(LocalEdits, Batch, Autosave, Files, Trust, Carrying, Stepping, Done, Heights):
    """The mesh being viewed, its issue report, and the derived data the page needs.  Node moves and patch
    edits update everything locally (issues, colour values, chunks); only loading and undo/redo redo the
    whole mesh."""

    def __init__(self, mesh, path, utm=None, thresholds=None, undo_depth=5, leaf=65536):
        self.lock = threading.RLock()
        self.path = Path(path) if path else None
        self.utm = utm
        self.f13_meta = {}                       # nodal attributes read from a fort.13 that are not built in
        self.f13_default_set = set()             # attributes whose default the user set (written as the fort.13 default)
        self.dem_order = None                    # the elevation model stack: layer ids, coarsest first (later wins)
        self.nest_plan = {}                      # nested meshes to merge: step id -> {mesh, path, name, layer}
        self._nest_seq = 0
        self.thresholds = thresholds or Thresholds()
        self.undo, self.redo = [], []
        self.undo_depth = undo_depth
        self.version = 0
        self.log = []
        self.leaf = leaf
        self.fields = {}
        self.layers, self._layer_seq = {}, 0
        self.build = {"domain": None, "efx": None, "invert": False}
        self.mesh_history = []              # what was done to the mesh in view, in order (Layers: its branch)
        self.earlier_meshes = []            # earlier meshes of this session or project: {title, nodes, history}
        self.job = None
        self.forming = None                            # the points of a generation that runs, for its pictures (forming.py)
        self.mesh = None
        self.report = None
        self.view = ViewTransform(np.zeros((1, 2)), True, None)
        self.merc = np.zeros((0, 2))
        self.chunk_elems, self.chunk_box, self.chunk_version = [], [], []
        if mesh is not None:
            self.set_mesh(mesh, path)

    def set_mesh(self, mesh, path=None, history=None):
        """Show a (new) mesh: loading, opening another file, or the result of mesh generation.  The mesh it
        replaces keeps its history as an earlier mesh; `history` starts the new one's."""
        with self.lock:
            if self.mesh is not None and getattr(self, "mesh_history", None):
                self.earlier_meshes = ([{"title": self.mesh.title, "nodes": int(self.mesh.n_nodes),
                                         "history": list(self.mesh_history)}] + list(getattr(self, "earlier_meshes", [])))[:6]
            self.mesh_history = list(history) if history else [{"step": "opened", "label": f"opened {Path(path).name}" if path else "opened",
                                                                   "time": time.strftime("%Y-%m-%d %H:%M")}]
            self.mesh = mesh.oriented()
            if path:
                self.path = Path(path)
            self.view = ViewTransform(self.mesh.xy, self.mesh.geographic, self.utm)
            self.undo, self.redo = [], []
            self.fields = {}
            self.report = find_issues(self.mesh, self.thresholds)
            self.chunk_version = []
            self._full_prepare(first=True)
            self.version += 1
            self.done_read(path if history is None else None)

    def clear_mesh(self, everything=False):
        """Remove the mesh from the viewer (the data layers, nests and size function stay), or, with
        everything, start over: no mesh, no layers, nothing built."""
        with self.lock:
            had = self.mesh is not None
            n_nodes = self.mesh.n_nodes if had else 0
            self.mesh, self.report, self.path = None, None, None
            self.view = ViewTransform(np.zeros((1, 2)), True, None)
            self.merc = np.zeros((0, 2))
            self.chunk_elems, self.chunk_box, self.chunk_version = [], [], []
            self.undo, self.redo = [], []
            self.fields = {}
            for k in ("tree", "chunk_of", "size_flags", "_clusters", "_bcc", "_dist_key", "_dist"):
                if hasattr(self, k):
                    setattr(self, k, None)
            self.generated_from = self.done = None
            self._drop_generated(("bc",))                      # boundary layers belong to the mesh
            if everything:
                self.layers.clear()
                self.build = {"domain": None, "efx": None, "invert": False}
                self.project_path = None
                self.heights_kept = ()
                self.flow_forget()
            self.version += 1
            msg = ("Started over: no mesh, no layers" if everything
                   else (f"Cleared the mesh ({n_nodes:,} nodes); the data layers, nests and size function stay" if had else "There was no mesh to clear"))
            self.log.append(msg)
            return {"ok": True, "message": msg, "layers_left": len(self.layers),
                    "built": {"domain": self.build.get("domain") is not None, "efx": self.build.get("efx") is not None}}

    # -- whole-mesh preparation (load, undo, redo)
    @CANCEL.unbroken
    def _full_prepare(self, first=False):
        t0 = time.time()
        m = self.mesh
        self.merc = self.view.to_merc(m.xy)
        cen = PAR.rows(lambda s: self._tri_merc(m.tri[s]).mean(axis=1), m.n_elems)
        if first:
            self.tree = ChunkTree(cen, self.leaf)
            self.chunk_version = [self.version + 1] * self.tree.n_leaves
        else:
            self.chunk_version = [v + 1 for v in self.chunk_version]
        self.chunk_of = self.tree.of if first else PAR.rows(lambda s: self.tree.assign(cen[s]), m.n_elems)
        self.tree.of = None
        self._rebuild_chunk_lists()
        self.chunk_box = PAR.over(self._box, self.chunk_elems)
        self.fields = {}
        self._summary_key = None
        self._tile_sums = {}
        self._tparts = {}
        self._hook()
        self.prepare_seconds = time.time() - t0

    def _tri_merc(self, rows):
        """Map coordinates (m, 3, 2) of the corners of elements (rows of node numbers); those of an element across 180 degrees
        lie together, past the right edge of the map."""
        T = self.merc[rows]
        if self.mesh is not None and self.mesh.crosses and T.ndim == 3 and len(T):
            far = np.ptp(T[:, :, 0], axis=1) > 0.5
            if far.any():
                w = T[far]
                w[:, :, 0] += w[:, :, 0] < 0.5
                T[far] = w
        return T

    def _rebuild_chunk_lists(self):
        order, starts = PAR.order(self.chunk_of, self.tree.n_leaves)
        order = order.astype(np.int64, copy=False)
        self.chunk_elems = [order[starts[i]:starts[i + 1]] for i in range(self.tree.n_leaves)]

    def _box(self, e):
        if len(e) == 0:
            return [0.0, 0.0, 0.0, 0.0]
        p = self._tri_merc(self.mesh.tri[e]).reshape(-1, 2)
        return [float(p[:, 0].min()), float(p[:, 1].min()), float(p[:, 0].max()), float(p[:, 1].max())]

    def _touch(self, chunks):
        for c in chunks:
            self.chunk_version[c] += 1
            self.chunk_box[c] = self._box(self.chunk_elems[c])

    def _touched_categories(self, before_counts, E):
        """Categories whose counts changed or that have entries in the touched elements (markers to redraw)."""
        N = np.unique(self.mesh.tri[E].ravel()) if len(E) else np.zeros(0, np.int64)
        out = []
        for k, iss in self.report.issues.items():
            if iss.count != before_counts.get(k, 0):
                out.append(k)
            elif iss.count and ((iss.kind in ("element", "group") and np.isin(iss.index, E).any())
                                or (iss.kind == "node" and np.isin(iss.index, N).any())):
                out.append(k)
        return out

    def after_cancel(self):
        """A stopped action leaves things as they were: drop an undo step it may have pushed for the mesh that
        is still current."""
        if self.undo and self.mesh is not None and self.undo[-1][0] is self.mesh:
            self.undo.pop()
        self.log.append("stopped by the user")

    def debug_summary(self):
        """What the session holds, for a debug report: the mesh's counts, the layers (names, kinds, roles, files,
        sizes), the nests and what is built, the constraint sets, the job, the settings.  No data."""
        m = self.mesh
        out = {"mesh": None if m is None else {"title": m.title, "nodes": int(m.n_nodes), "elements": int(m.n_elems),
                                                "geographic": bool(m.geographic), "boundaries": len(m.boundaries),
                                                "constraint edges": int(len(m.constraints)), "file": str(self.path or ""),
                                                "attributes": sorted(m.node_attrs)},
               "issues": self.report.counts() if self.report is not None else None,
               "layers": [{k: L.info.get(k) for k in ("id", "kind", "name", "role", "path", "crs", "cells", "cell_size", "vertices",
                                                       "parts", "resolution_text", "generated", "fast_copy", "made_from")}
                          for L in self.layers.values()],
               "build": {"domain": self.build.get("domain") is not None, "size function": self.build.get("efx") is not None,
                         "nests": self.build.get("nests")},
               "constraint sets": [{"nest": r["nest"], "nodes": len(r["ll"]), "edges": len(r["segs"]), "edited": r.get("edited", 0),
                                    "out of date": self._cset_stale(r)} for r in (self.build.get("csets") or {}).get("sets", [])],
               "job": None if not self.job else {k: self.job.get(k) for k in ("running", "done", "error", "progress")} | {"log": (self.job.get("log") or [])[-20:]},
               "history": self.mesh_history, "undo steps": len(self.undo), "utm": self.utm,
               "project": str(getattr(self, "project_path", "") or ""), "thresholds": asdict(self.thresholds),
               "progress": PROGRESS.snapshot(), "log": self.log[-40:]}
        return out

    HISTORY = {"/api/interp": "bathymetry", "/api/bc": "boundaries", "/api/run": "improved", "/api/walk/batch": "improved", "/api/meshop": "mesh operation", "/api/heights": "heights",
               "/api/move": "edit", "/api/delete": "edit", "/api/flip": "edit", "/api/add_node": "edit", "/api/node_insert": "edit",
               "/api/add_element": "edit", "/api/renumber": "renumbered", "/api/reproject": "projected",
               "/api/mesh/title": "renamed", "/api/patch": "patch", "/api/channels": "channels", "/api/channels/carry": "channels", "/api/channels/apply": "channels", "/api/timestep/apply": "time step", "/api/timestep/all": "time step"}

    def note_history(self, path, req, res):
        """Add a step to the mesh's history after an action that changed it (hand edits are counted together)."""
        step = self.HISTORY.get(path)
        if step is None or self.mesh is None or not res.get("ok") or res.get("changed", 1) == 0:
            return
        H = self.mesh_history
        when = time.strftime("%Y-%m-%d %H:%M")
        if step == "edit":
            if H and H[-1]["step"] == "edits":
                H[-1]["count"] += 1
                H[-1]["label"] = f"{H[-1]['count']} hand edits"
                H[-1]["time"] = when
            else:
                H.append({"step": "edits", "count": 1, "label": "1 hand edit", "time": when})
            return
        inputs = []
        if step == "bathymetry":
            ids = req.get("layers") if req.get("layers") is not None else ([req.get("layer")] if req.get("layer") not in (None, "stack") else
                                                                          [i for i, L in self.layers.items() if L.kind == "raster" and not L.info.get("generated")])
            inputs = [int(i) for i in ids or [] if str(i).lstrip("-").isdigit() and int(i) in self.layers]
            label = "bathymetry from " + (", ".join(self.layers[i].name for i in inputs) or "the elevation models") + \
                (", cell averaging" if req.get("method") == "ca" else ", bilinear")
        elif step == "boundaries":
            label = "boundaries made"
        else:
            msg = str(res.get("message") or step)
            label = msg.split(";")[0][:120]
        H.append({"step": step, "label": label, "inputs": inputs, "time": when})
        del H[:-200]

    def _push_undo(self):
        self.mesh.drop_caches()                  # memory: rebuilt on demand if the edit is undone
        self.mesh._f13_state = (dict(self.f13_meta), set(self.f13_default_set))   # attribute metadata goes with the mesh
        self._remember((self.mesh, self.report))

    def set_title(self, req):
        """Rename the mesh: the layer's name and the title line of fort.14, SCHISM and 2dm files (undoable)."""
        import dataclasses
        name = " ".join(str(req.get("title") or "").split())[:80]
        if not name:
            return {"ok": False, "message": "Give the mesh a name."}
        with self.lock:
            if name == self.mesh.title:
                return {"ok": True, "title": name, "changed": False}
            old = self.mesh.title
            self._push_undo()
            self.mesh = dataclasses.replace(self.mesh, title=name)     # shares the arrays; only the title differs
            self.version += 1
            msg = f"renamed the mesh from {old!r} to {name!r} (the title line written in its files)"
            self.log.append(msg)
            return {"ok": True, "title": name, "changed": True, "message": msg}

    def node_name(self, v):
        """The number of a node as shown (in a piece of a large mesh: its number in the full mesh)."""
        return int(v) + 1

    def elem_name(self, e):
        return int(e) + 1

    # -- colour fields
    def issue_codes(self, elems=None):
        m, rep = self.mesh, self.report
        E = np.arange(m.n_elems) if elems is None else np.asarray(elems, np.int64)
        code = np.zeros(len(E), np.float32)
        tE = m.tri[E]
        for k in reversed(ISSUE_ORDER):
            iss = rep.issues.get(k)
            if iss is None or iss.count == 0:
                continue
            if iss.kind == "element":
                hit = np.isin(E, iss.index)
            elif iss.kind == "node":
                hit = np.isin(tE, iss.index).any(axis=1)
            elif iss.kind == "group":
                hit = np.isin(E, np.concatenate(iss.members)) if iss.members else np.zeros(len(E), bool)
            else:
                ee = m.edge_elems[iss.index].ravel()
                hit = np.isin(E, ee[ee >= 0])
            code[hit] = ISSUE_ORDER.index(k) + 1
        return code

    def _dem_stack(self, ids=None, cuts=True):
        """The elevation models of the stack in order (coarsest first by default; later ones take precedence):
        the given layer ids, else the stack as last set by the viewer, else every elevation model coarsest first.
        cuts: with the channel corrections (trust.py) laid over them."""
        Ls = self._dem_layers(ids)
        return self._with_cuts(Ls) if cuts else Ls

    def _dem_layers(self, ids):
        R = {i: L for i, L in self.layers.items() if L.kind == "raster" and not getattr(L, "generated", None)}
        if ids is not None:
            return [R[int(i)] for i in ids if int(i) in R]
        if self.dem_order is not None:
            return [R[i] for i in self.dem_order if i in R]
        return G.coarse_to_fine(list(R.values()))

    def set_dem_order(self, req):
        """The elevation model stack as arranged in the viewer: included layer ids, coarsest first."""
        ids = [int(i) for i in req.get("order") or []]
        with self.lock:
            bad = [i for i in ids if i not in self.layers or self.layers[i].kind != "raster"]
            if bad:
                return {"ok": False, "message": f"layer(s) {bad} are not elevation models"}
            if ids != self.dem_order:
                self.dem_order = ids
                self.fields.pop("elevation", None)
            return {"ok": True, "order": ids}

    def _topobathy_layers(self):
        """Elevation models that can colour the mesh, highest precedence first (later ones in the stack win, so
        each one here only fills where those before it have no data)."""
        return list(reversed(self._dem_stack()))

    @staticmethod
    def _real_depth(mesh):
        """The mesh's depths, unless it has none or only zeros (a fort.14 always has a depth column)."""
        d = mesh.depth
        return d if d is not None and np.any(np.asarray(d) != 0) else None

    def elevation_source(self):
        if self.mesh is None:
            return None
        if self._real_depth(self.mesh) is not None:
            return "from the mesh's depths"
        R = self._topobathy_layers()
        return ("sampled from " + ", ".join(L.name for L in R[:3]) + (" ..." if len(R) > 3 else "")) if R else None

    def _elevation(self, mesh):
        """Elevation of each element (metres, positive up; 0 is the vertical datum): minus the mean depth of its
        nodes, or, for a mesh without depths, the elevation models sampled at its nodes (NaN off them)."""
        if self._real_depth(mesh) is not None or (mesh is not self.mesh and mesh.depth is not None and self._real_depth(self.mesh) is not None):
            return -np.asarray(mesh.depth, float)[mesh.tri].mean(axis=1)
        zn = np.full(mesh.n_nodes, np.nan)
        mc = mesh_crs(self.view)
        if mc is not None:
            for L in self._topobathy_layers():
                miss = np.flatnonzero(~np.isfinite(zn))
                if not len(miss):
                    break
                K, v = G.grid_data(mesh, L, mc, nodes=miss, method="linear")
                zn[K] = v
        with np.errstate(invalid="ignore"):
            return zn[mesh.tri].mean(axis=1)

    def _field_values(self, mesh, name):
        if name.startswith("f13:"):
            from .. import nodal as N
            nm, _, part = name[4:].partition(":")
            v = N.get(mesh, nm, self.f13_meta)
            if v is None:
                return np.full(mesh.n_elems, np.nan, np.float32)
            node = v.max(axis=1) if part == "max" else (v.mean(axis=1) if part in ("mean", "") else v[:, int(part)])
            return node[mesh.tri].mean(axis=1).astype(np.float32)
        if name == "size_ratio":
            return self._size_ratio(mesh)
        if name == "elevation":
            return self._elevation(mesh).astype(np.float32)
        return Q.element_field(mesh, name, dt=self.thresholds.dt or 1.0, velocity=self.thresholds.velocity, cr=self.step_cr).astype(np.float32)

    def field(self, name):
        if name not in self.fields:
            self.fields[name] = self.issue_codes() if name == "issues" else self._field_values(self.mesh, name)
        return self.fields[name]

    def _update_fields(self, E, elem_map=None):
        """Remap cached fields to the new numbering and recompute them on the touched elements."""
        m = self.mesh
        if elem_map is not None:
            for k, v in list(self.fields.items()):
                nv = np.full(m.n_elems, np.nan, np.float32)
                ok = elem_map >= 0
                nv[elem_map[ok]] = v[ok]
                self.fields[k] = nv
        if len(E) == 0 or not self.fields:
            return
        sub, es, _ = m.local_submesh(E)
        inE = np.isin(es, E)
        for k in list(self.fields):
            if k == "issues":
                self.fields[k][E] = self.issue_codes(E)
            else:
                self.fields[k][es[inE]] = self._field_values(sub, k)[inE]

    # -- payloads
    def meta(self):
        m = self.mesh
        base = {
            "app": self.app, "has_mesh": m is not None, "version": self.version, "georeferenced": bool(self.view.georef),
            "fields": {k: v[0] for k, v in Q.ELEMENT_FIELDS.items()} | {"issues": "Worst issue (category)"}
                      | ({"size_ratio": "Mesh size / intended size (size function)"} if self.build.get("efx") is not None else {}),
            "field_ranges": FIELD_RANGES, "issue_order": ISSUE_ORDER,
            "categories": {k: {"severity": v[0], "label": v[1]} for k, v in CATEGORY_INFO.items()},
            "operators": {k: {"label": v[1], "params": v[2], "doc": (v[0].__doc__ or "").strip().split("\n\n")[0]}
                          for k, v in O.OPERATORS.items()},
            "default_sequence": list(DEFAULT_SEQUENCE), "thresholds": asdict(self.thresholds),
            "can_undo": bool(self.undo), "can_redo": bool(self.redo), "log": self.log[-30:],
            "n_constraints": int(len(m.constraints)) if m is not None else 0,
            "history": self.mesh_history if m is not None else [], "earlier": self.earlier_meshes,
            "start_dir": str(self.path.parent) if self.path else str(Path.home()),
            "build": _build(),
        }
        if m is None:
            return {**base, "title": "no mesh yet", "path": "", "nodes": 0, "elements": 0, "chunks": [], "counts": {},
                    "bbox": None, "has_depth": False, "real_depth": False, "geographic": True, "utm": self.utm, "summary": None}
        lo, hi = self.merc.min(0), self.merc.max(0)
        crs = self.view.crs
        plane = crs is not None and crs.kind not in ("geographic", "webmercator")
        return {**base,
            "map_key": f"mesh:{self.view.utm}" if plane else None, "map_label": crs.label if plane else None,
            "whole_globe": bool(m.geographic and m.crosses and hi[0] - lo[0] > 0.95),
            "title": m.title, "path": str(self.path), "nodes": m.n_nodes, "elements": m.n_elems, "version": self.version,
            "planar_span": None if self.view.georef else float(self.view.span), "has_boundaries": bool(m.boundaries), "heights_kept": self.heights_info(), "flow": self.flow_info(), "done": self.done_info(), "edge_marked": any(b.back is None and b.kind != "nodestring" for b in m.boundaries),
            "geographic": bool(m.geographic), "georeferenced": bool(self.view.georef), "utm": self.view.utm,
            "crs_label": ("geographic longitude/latitude" if m.geographic else (self.view.crs.label if self.view.crs else None)),
            "has_depth": m.depth is not None, "real_depth": self._real_depth(m) is not None, "bbox": [float(lo[0]), float(lo[1]), float(hi[0]), float(hi[1])],
            "chunks": [{"id": i, "count": int(len(e)), "box": self.chunk_box[i], "version": self.chunk_version[i],
                        "origin": self.chunk_box[i][:2]} for i, e in enumerate(self.chunk_elems)],
            "fields": {k: v[0] for k, v in Q.ELEMENT_FIELDS.items()} | {"issues": "Worst issue (category)"}
                      | ({"size_ratio": "Mesh size / intended size (size function)"} if self.build.get("efx") is not None else {})
                      | ({"elevation": f"Elevation (m, positive up; datum 0), {self.elevation_source()}"} if self.elevation_source() else {})
                      | self._f13_fields(m),
            "topobathy": bool(self.elevation_source()),
            "field_ranges": FIELD_RANGES,
            "issue_order": ISSUE_ORDER,
            "categories": {k: {"severity": v[0], "label": v[1]} for k, v in CATEGORY_INFO.items()},
            "operators": {k: {"label": v[1], "params": v[2], "doc": (v[0].__doc__ or "").strip().split("\n\n")[0]}
                          for k, v in O.OPERATORS.items()},
            "default_sequence": list(DEFAULT_SEQUENCE),
            "thresholds": asdict(self.thresholds),
            "summary": self.summary(),
            "counts": self.report.counts(),
            "can_undo": bool(self.undo), "can_redo": bool(self.redo),
            "log": self.log[-30:],
        }

    def summary(self):
        key = ("summary", id(self.mesh))
        if getattr(self, "_summary_key", None) != key:
            q = self._sums("quality")
            self._summary = {"min_quality": q["min"], "mean_quality": q["mean"], "min_angle_deg": self._sums("min_angle")["min"],
                             "max_angle_deg": self._sums("max_angle")["max"],
                             "max_interior_valence": int(self.mesh.valence[~self.mesh.boundary_nodes].max(initial=0))}
            self._summary_key = key
        return self._summary

    def quick_summary(self):
        """Headline numbers for the floating quality panel (cheap: uses the cached colour fields)."""
        m = self.mesh
        if m is None:
            return {"has_mesh": False}
        q = self._sums("quality")
        counts = self.report.counts()
        err = sum(n for k, n in counts.items() if CATEGORY_INFO[k][0] == "error")
        out = {"has_mesh": True, "nodes": m.n_nodes, "elements": m.n_elems, "version": self.version,
               "q_mean": q["mean"], "q_m3s": q["mean"] - 3 * q["std"], "q_min": q["min"],
               "pct_below_03": 100.0 * q["below"] / max(m.n_elems, 1), "min_angle": self._sums("min_angle")["min"],
               "max_valence": int(m.valence[~m.boundary_nodes].max(initial=0)), "errors": int(err),
               "warnings": int(sum(n for k, n in counts.items() if CATEGORY_INFO[k][0] == "warning")),
               "counts": {k: n for k, n in counts.items() if n}}
        if self.thresholds.dt and m.depth is not None:
            if self.thresholds.model == "schism":
                out["courant_min"] = float(np.nanmin(self.field("fine")))
            else:
                out["courant_max"] = float(np.nanmax(self.field("courant")))
            out["dt"] = self.thresholds.dt
        if m.depth is not None:
            out["depth_min"], out["depth_max"] = float(np.nanmin(m.depth)), float(np.nanmax(m.depth))
        out["dist"] = self._distributions()
        return out

    # what the headline numbers and the small charts need, added up per drawing tile, so that an edit only adds up the tiles
    # it touched: name -> (lowest value and width of the fine bins, whether they are of the logarithm)
    TILE_BINS = {"quality": (0.0, 1 / 2000, False), "min_angle": (0.0, 60 / 2000, False), "size": (0.0, 1 / 800, True), "max_angle": None}

    def _sums(self, name):
        """Count, mean, standard deviation, smallest, largest, share below 0.3 and fine histogram of a colour field."""
        v = self.field(name)
        old = self._tile_sums.get(name) or [None] * len(self.chunk_elems)
        bins, rows = self.TILE_BINS[name], []
        for c, e in enumerate(self.chunk_elems):
            if old[c] is not None and old[c][0] == self.chunk_version[c]:
                rows.append(old[c])
                continue
            x = v[e].astype(float)
            x = x[np.isfinite(x)]
            if not len(x):
                rows.append((self.chunk_version[c], 0, 0.0, 0.0, np.inf, -np.inf, 0, 0, np.zeros(0, np.int64), 0))
                continue
            at, h, under = 0, np.zeros(0, np.int64), 0
            if bins is not None:
                w = np.log10(np.maximum(x, 1e-12)) if bins[2] else x
                k = np.floor((w - bins[0]) / bins[1] + 1e-9).astype(np.int64)
                if not bins[2]:
                    under = int((k < 0).sum())
                    k = np.clip(k, 0, 1999)
                at = int(k.min())
                h = np.bincount(k - at)
            rows.append((self.chunk_version[c], len(x), float(x.sum()), float((x * x).sum()), float(x.min()), float(x.max()),
                         int((x < 0.3).sum()), at, h, under))
        self._tile_sums[name] = rows
        n = sum(t[1] for t in rows)
        if not n:
            return {"n": 0, "mean": float("nan"), "std": float("nan"), "min": float("nan"), "max": float("nan"), "below": 0, "at": 0, "hist": np.zeros(0, np.int64), "under": 0}
        full = [t for t in rows if len(t[8])]
        at = min((t[7] for t in full), default=0)
        h = np.zeros(max((t[7] + len(t[8]) for t in full), default=at) - at, np.int64)
        for t in full:
            h[t[7] - at:t[7] - at + len(t[8])] += t[8]
        mean = sum(t[2] for t in rows) / n
        return {"n": n, "mean": mean, "std": math.sqrt(max(sum(t[3] for t in rows) / n - mean * mean, 0.0)), "min": min(t[4] for t in rows),
                "max": max(t[5] for t in rows), "below": sum(t[6] for t in rows), "at": at, "hist": h, "under": sum(t[9] for t in rows)}

    def _chart(self, name, coarse=40):
        """As _binned, from the sums per tile."""
        t = self._sums(name)
        if not t["n"]:
            return None
        lo0, width, log = self.TILE_BINS[name]
        if log:
            a, b = math.log10(max(t["min"], 1e-12)), math.log10(max(t["max"], 1e-12))
            lo, hi = math.floor(a * 4) / 4, math.ceil(b * 4) / 4
            hi = lo + 0.25 if hi <= lo else hi
        else:
            lo, hi = lo0, lo0 + 2000 * width
        fine = int(round((hi - lo) / width))
        k = np.clip(np.arange(len(t["hist"])) + t["at"] - int(round((lo - lo0) / width)), 0, fine - 1)
        cnt = np.bincount(k, weights=t["hist"], minlength=fine).astype(np.int64)
        cum = np.cumsum(cnt) / t["n"]
        edges = lo + (np.arange(fine) + 0.5) * width
        box = [t["min"]] + [float(10 ** x if log else x) for x in (edges[min(int(np.searchsorted(cum, f)), fine - 1)] for f in (0.05, 0.25, 0.5, 0.75, 0.95))] \
            + [t["max"], t["mean"]]
        return {"lo": lo, "hi": hi, "log": log, "counts": cnt.reshape(coarse, fine // coarse).sum(axis=1).tolist(), "under": t["under"], "box": box, "n": t["n"]}

    @staticmethod
    def _binned(v, lo, hi, fine=2000, coarse=40, log=False):
        """Histogram (coarse bins) and box-plot numbers (min, 5th, 25th, median, 75th, 95th percentiles, max,
        mean) of v, the percentiles read from a fine histogram: cheap for millions of elements."""
        v = v[np.isfinite(v)]
        if not len(v):
            return None
        w = np.log10(np.maximum(v, 1e-12)) if log else v
        if log:
            lo, hi = float(np.floor(w.min() * 4) / 4), float(np.ceil(w.max() * 4) / 4)
            if hi <= lo:
                hi = lo + 0.25
        k = np.clip(((w - lo) / (hi - lo) * fine).astype(np.int64), 0, fine - 1)
        cnt = np.bincount(k, minlength=fine)
        cum = np.cumsum(cnt) / len(w)
        edges = lo + (np.arange(fine) + 0.5) / fine * (hi - lo)
        pct = [float(edges[min(int(np.searchsorted(cum, f)), fine - 1)]) for f in (0.05, 0.25, 0.5, 0.75, 0.95)]
        box = [float(w.min())] + pct + [float(w.max()), float(w.mean())]
        if log:
            box = [10 ** x for x in box[:-1]] + [float(v.mean())]
        return {"lo": lo, "hi": hi, "log": log, "counts": cnt.reshape(coarse, fine // coarse).sum(axis=1).tolist(),
                "under": int((w < lo).sum()), "box": box, "n": int(len(w))}

    def _distributions(self):
        key = ("dist", self.version, id(self.mesh))
        if getattr(self, "_dist_key", None) == key:
            return self._dist
        m = self.mesh
        d = {"quality": self._chart("quality"), "min_angle": self._chart("min_angle"), "size": self._chart("size")}
        val = m.valence[~m.boundary_nodes & m.used_nodes] if hasattr(m, "used_nodes") else m.valence[~m.boundary_nodes]
        d["valence"] = np.bincount(np.clip(val, 0, 10), minlength=11).tolist()
        if self.thresholds.dt and m.depth is not None and self.thresholds.model != "schism":
            d["courant"] = self._binned(self.field("courant").astype(float), 0.0, max(1.0, float(np.nanpercentile(self.field("courant"), 99.9))))
        self._dist_key, self._dist = key, d
        return d

    def chunk_geom(self, cid):
        e = self.chunk_elems[cid]
        o = np.array(self.chunk_box[cid][:2])
        return (self._tri_merc(self.mesh.tri[e]).reshape(-1, 2) - o).astype(np.float32).tobytes()

    def chunk_values(self, cid, name):
        return self.field(name)[self.chunk_elems[cid]].astype(np.float32).tobytes()

    def issues_payload(self, limit=250000, cats=None):
        out = {}
        for k, iss in self.report.issues.items():
            if cats is not None and k not in cats:
                continue
            if iss.count == 0:
                out[k] = {"severity": iss.severity, "label": iss.label, "count": 0, "shown": 0, "kind": iss.kind,
                          "origin": [0.0, 0.0], "xy": [], "value": [], "index": []}
                continue
            n = min(iss.count, limit)
            mm = self.report.locations(self.mesh, k, self.merc)[:n]
            o = mm.min(0)
            out[k] = {"severity": iss.severity, "label": iss.label, "count": iss.count, "shown": n, "kind": iss.kind,
                      "origin": [float(o[0]), float(o[1])], "xy": (mm - o).astype(np.float32).ravel().tolist(),
                      "value": [float(v) for v in iss.value[:n]], "index": [int(v) for v in iss.index[:n]]}
        return out

    # -- spatial lookups without a whole-mesh search tree: chunk boxes, then brute force inside them
    def _chunks_at(self, x, y, r=0.0):
        return [i for i, b in enumerate(self.chunk_box) if b[0] - r <= x <= b[2] + r and b[1] - r <= y <= b[3] + r]

    def _same_place(self, x, y):
        """x, or x a whole turn on, whichever has an element drawn there (elements across 180 degrees are drawn past the edge)."""
        if self.mesh is not None and self.mesh.geographic and (self.mesh.crosses or self.merc[:, 0].max(initial=0) > 1):
            for t in (x, x + 1.0, x - 1.0):
                if self._elements_at(t, y):
                    return t
        return x

    def elements_at(self, x, y):
        return self._elements_at(self._same_place(x, y), y)

    def _elements_at(self, x, y):
        """Every element containing the point (more than one only where elements overlap)."""
        hits = []
        P = self.merc
        for c in self._chunks_at(x, y):
            e = self.chunk_elems[c]
            if len(e) == 0:
                continue
            a, b, cc = np.moveaxis(self._tri_merc(self.mesh.tri[e]), 1, 0)
            d1 = (b[:, 0] - a[:, 0]) * (y - a[:, 1]) - (b[:, 1] - a[:, 1]) * (x - a[:, 0])
            d2 = (cc[:, 0] - b[:, 0]) * (y - b[:, 1]) - (cc[:, 1] - b[:, 1]) * (x - b[:, 0])
            d3 = (a[:, 0] - cc[:, 0]) * (y - cc[:, 1]) - (a[:, 1] - cc[:, 1]) * (x - cc[:, 0])
            inside = ((d1 >= 0) & (d2 >= 0) & (d3 >= 0)) | ((d1 <= 0) & (d2 <= 0) & (d3 <= 0))
            hits.extend(e[inside].tolist())
        return sorted(set(int(h) for h in hits))

    def element_at(self, x, y):
        x = self._same_place(x, y)
        best, bestd = None, np.inf
        P = self.merc
        for c in self._chunks_at(x, y):
            e = self.chunk_elems[c]
            if len(e) == 0:
                continue
            a, b, cc = np.moveaxis(self._tri_merc(self.mesh.tri[e]), 1, 0)
            d1 = (b[:, 0] - a[:, 0]) * (y - a[:, 1]) - (b[:, 1] - a[:, 1]) * (x - a[:, 0])
            d2 = (cc[:, 0] - b[:, 0]) * (y - b[:, 1]) - (cc[:, 1] - b[:, 1]) * (x - b[:, 0])
            d3 = (a[:, 0] - cc[:, 0]) * (y - cc[:, 1]) - (a[:, 1] - cc[:, 1]) * (x - cc[:, 0])
            inside = ((d1 >= 0) & (d2 >= 0) & (d3 >= 0)) | ((d1 <= 0) & (d2 <= 0) & (d3 <= 0))
            if inside.any():
                return int(e[np.flatnonzero(inside)[0]])
            cen = (a + b + cc) / 3
            dd = np.hypot(cen[:, 0] - x, cen[:, 1] - y)
            k = int(np.argmin(dd))
            if dd[k] < bestd:
                best, bestd = int(e[k]), dd[k]
        if best is None:   # outside every chunk box: nearest chunk
            c = int(np.argmin([max(b[0] - x, 0, x - b[2]) + max(b[1] - y, 0, y - b[3]) for b in self.chunk_box]))
            e = self.chunk_elems[c]
            cen = self._tri_merc(self.mesh.tri[e]).mean(axis=1)
            best = int(e[np.argmin(np.hypot(cen[:, 0] - x, cen[:, 1] - y))])
        return best

    def node_at(self, x, y, r):
        e = self.element_at(x, y)
        cand = np.unique(self.mesh.tri[self.mesh.ring_elements(self.mesh.tri[e], 2)].ravel())
        unused = np.flatnonzero(~self.mesh.used_nodes)
        if len(unused):
            cand = np.r_[cand, unused]
        d = np.hypot(self.merc[cand, 0] - x, self.merc[cand, 1] - y)
        k = int(np.argmin(d))
        if d[k] > r:
            return {"ok": False, "message": "No node within reach; zoom in or click closer to a node."}
        return self.node_info(int(cand[k]))

    def node_info(self, v):
        m = self.mesh
        es = m.ring_elements([v], 1)
        if len(es) == 0:                                  # an inserted node no element uses yet
            return {"ok": True, "node": v, "id": v + 1, "merc": [float(c) for c in self.merc[v]],
                    "xy": [float(c) for c in m.xy[v]], "valence": 0, "boundary": False, "locked": False,
                    "user_fixed": False, "unused": True, "elements": [], "slot": []}
        lock = m.locked_nodes()[v]
        info = {"ok": True, "node": v, "id": v + 1, "merc": [float(c) for c in self.merc[v]],
                "xy": [float(c) for c in m.xy[v]], "valence": int(m.valence[v]),
                "boundary": bool(m.boundary_nodes[v]), "locked": bool(lock),
                "user_fixed": bool(m.fixed[v]),
                "elements": [[[float(c) for c in self.merc[i]] for i in tri] for tri in m.tri[es]],
                "slot": [int(np.flatnonzero(tri == v)[0]) for tri in m.tri[es]]}
        if m.depth is not None:
            info["depth"] = float(m.depth[v])
        return info

    def pick(self, mx, my):
        m = self.mesh
        hit = self.element_at(mx, my)
        t = m.tri[hit]
        sub = Mesh(m.xy, m.tri[[hit]], {}, {}, [], geographic=m.geographic)
        ang = Q.element_angles(sub)[0]
        info = {"element": hit + 1, "nodes": [int(v) + 1 for v in t],
                "quality": float(Q.element_quality(sub)[0]),
                "angles_deg": [round(float(a), 2) for a in ang],
                "area_change": float(self.field("area_change")[hit]),
                "size_m": float(self.field("size")[hit]),
                "valence": [int(v) for v in m.valence[t]],
                "boundary_nodes": [bool(v) for v in m.boundary_nodes[t]],
                "xy": [[float(v) for v in m.xy[i]] for i in t],
                "merc": [[float(v) for v in self.merc[i]] for i in t]}
        if m.depth is not None:
            info["depth"] = [round(float(v), 3) for v in m.depth[t]]
            if self.thresholds.dt:
                info["courant"] = float(self.field("courant")[hit])
        info["issues"] = [CATEGORY_INFO[k][1] for k in ISSUE_ORDER
                          if k in self.report.issues and self.issue_hit(k, hit)]
        return info

    def issue_hit(self, k, e):
        iss = self.report.issues[k]
        if iss.count == 0:
            return False
        if iss.kind == "element":
            return bool(np.isin(e, iss.index))
        if iss.kind == "node":
            return bool(np.isin(self.mesh.tri[e], iss.index).any())
        if iss.kind == "group":
            return any(bool(np.isin(e, g)) for g in iss.members)
        ee = self.mesh.edge_elems[iss.index].ravel()
        return bool(np.isin(e, ee))


    # -- hover, statistics, labels, flips
    def _local_quality(self, elems):
        """Element quality in a local planar frame (exact, no whole-mesh work)."""
        m = self.mesh
        elems = np.atleast_1d(np.asarray(elems, np.int64))
        sub = Mesh(m.xy, m.tri[elems], {}, {}, [], geographic=m.geographic)
        nodes = np.unique(sub.tri.ravel())
        ren = np.full(m.n_nodes, -1, np.int64); ren[nodes] = np.arange(len(nodes))
        sub = Mesh(m.xy[nodes], ren[m.tri[elems]], {}, {}, [], geographic=m.geographic)
        return Q.element_quality(sub), Q.element_angles(sub)

    def invalid_reasons(self, e):
        """Error-category issues touching element e (the reasons it is invalid for a model)."""
        return [CATEGORY_INFO[k][1] for k in ISSUE_ORDER
                if k in self.report.issues and CATEGORY_INFO[k][0] == "error" and self.issue_hit(k, e)]

    def hover(self, x, y, r):
        m = self.mesh
        hits = self.elements_at(x, y)
        bad = [h for h in hits if self.invalid_reasons(h)]
        e = bad[0] if bad else (hits[0] if hits else self.element_at(x, y))
        t = m.tri[e]
        q, ang = self._local_quality([e])
        out = {"element": {"id": e + 1, "index": e, "quality": float(q[0]), "min_angle": float(ang[0].min()),
                           "max_angle": float(ang[0].max()), "nodes": [int(v) + 1 for v in t],
                           "merc": [[float(c) for c in self.merc[v]] for v in t],
                           "issues": [CATEGORY_INFO[k][1] for k in ISSUE_ORDER if k in self.report.issues and self.issue_hit(k, e)],
                           "invalid": self.invalid_reasons(e),
                           "edges_m": [float(v) for v in self.edge_lengths_of(t[[0, 1, 2]], t[[1, 2, 0]])]}}
        if len(hits) > 1:
            out["element"]["invalid"] = out["element"]["invalid"] + [
                f"{len(hits)} elements overlap here ({', '.join(str(h + 1) for h in hits[:6])})"]
        d = np.hypot(self.merc[t, 0] - x, self.merc[t, 1] - y)
        k = int(np.argmin(d))
        if d[k] <= r:
            v = int(t[k])
            es = m.ring_elements([v], 1)
            qv, _ = self._local_quality(es)
            nd = {"id": v + 1, "index": v, "valence": int(m.valence[v]), "boundary": bool(m.boundary_nodes[v]),
                  "worst_quality": float(qv.min()), "elements": len(es), "merc": [float(c) for c in self.merc[v]]}
            if m.depth is not None:
                nd["depth"] = float(m.depth[v])
            out["node"] = nd
        return out

    def inspect(self, req):
        """Values of the colouring field at a point (map coordinates): for quantities held at nodes (elevation,
        depth, nodal attributes) the element's three node values, the nearest node's and the linear value at the
        point; for element quantities the element's value."""
        m = self.mesh
        x, y = float(req["x"]), float(req["y"])
        name = req.get("field") or "quality"
        hits = self.elements_at(x, y)                   # only elements under the point (none off the mesh)
        if not hits:
            return {"ok": False}
        e = int(hits[0])
        t = m.tri[e]
        P = self.merc[t]
        out = {"ok": True, "element": int(e) + 1, "nodes": [int(v) + 1 for v in t], "field": name,
               "label": self.meta_field_label(name), "merc": [[float(a), float(b)] for a, b in P]}
        node_vals, units = None, ""
        if name in ("elevation", "depth") or name.startswith("f13:"):
            if name.startswith("f13:"):
                from .. import nodal as N
                nm, _, part = name[4:].partition(":")
                v = N.get(m, nm, self.f13_meta)
                if v is not None:
                    node_vals = v.max(axis=1) if part == "max" else (v.mean(axis=1) if part in ("mean", "") else v[:, int(part)])
                    node_vals = node_vals[t]
                    units = N.attribute_info(nm, self.f13_meta).units
                    if v.shape[1] > 1:
                        out["all_values"] = [[float(z) for z in v[k]] for k in t]
            elif name == "depth" or self._real_depth(m) is not None:
                if m.depth is not None:
                    node_vals = np.asarray(m.depth, float)[t] * (1 if name == "depth" else -1)
                    units = "m"
                    out["source"] = "the mesh's depths"
            else:                                            # elevation from the elevation models
                mc = mesh_crs(self.view)
                if mc is not None:
                    node_vals = np.full(3, np.nan)
                    for L in self._topobathy_layers():
                        miss = np.flatnonzero(~np.isfinite(node_vals))
                        if not len(miss):
                            break
                        K, vv = G.grid_data(m, L, mc, nodes=t[miss], method="linear")
                        slot = {int(n): j for j, n in enumerate(t)}
                        for n, z in zip(K, np.asarray(vv, float)):
                            if np.isfinite(z) and not np.isfinite(node_vals[slot[int(n)]]):
                                node_vals[slot[int(n)]] = z
                    units = "m"
                    out["source"] = "the elevation models at the nodes"
        if node_vals is not None:
            a, b, c = P
            det = (b[1] - c[1]) * (a[0] - c[0]) + (c[0] - b[0]) * (a[1] - c[1])
            if abs(det) > 0:
                l1 = ((b[1] - c[1]) * (x - c[0]) + (c[0] - b[0]) * (y - c[1])) / det
                l2 = ((c[1] - a[1]) * (x - c[0]) + (a[0] - c[0]) * (y - c[1])) / det
                w = np.array([l1, l2, 1 - l1 - l2])
            else:
                w = np.full(3, 1 / 3)
            k = int(np.argmin(np.hypot(P[:, 0] - x, P[:, 1] - y)))
            fin = np.isfinite(node_vals)
            out.update(kind="node", units=units, node_values=[None if not np.isfinite(z) else float(z) for z in node_vals],
                       nearest={"node": int(t[k]) + 1, "value": None if not fin[k] else float(node_vals[k])},
                       at_point=float(w @ node_vals) if fin.all() else None)
        else:
            v = float(self.field(name)[e]) if name != "issues" else None
            out.update(kind="element", value=v if v is None or np.isfinite(v) else None)
            if name == "issues":
                out["issues"] = [CATEGORY_INFO[k][1] for k in ISSUE_ORDER if k in self.report.issues and self.issue_hit(k, e)]
        return out

    def meta_field_label(self, name):
        if name.startswith("f13:"):
            return self._f13_fields(self.mesh).get(name, name)
        if name == "elevation":
            return "Elevation (m, positive up)"
        if name == "size_ratio":
            return "Mesh size / intended size (size function)"
        if name == "issues":
            return "Worst issue"
        return Q.ELEMENT_FIELDS[name][0] if name in Q.ELEMENT_FIELDS else name

    def selection(self, region, rings=0, limit=20000):
        """Counts of the elements and nodes a region selects, and their outlines when there are few enough."""
        mask = self.region_mask(region, rings)
        E = np.flatnonzero(mask)
        nodes = np.unique(self.mesh.tri[E].ravel()) if len(E) else np.zeros(0, np.int64)
        out = {"ok": True, "elements": int(len(E)), "nodes": int(len(nodes))}
        if 0 < len(E) <= limit:
            o = self._tri_merc(self.mesh.tri[E]).reshape(-1, 2).min(axis=0)
            out["origin"] = [float(o[0]), float(o[1])]
            out["tris"] = (self._tri_merc(self.mesh.tri[E]) - o).astype(np.float32).ravel().tolist()
        return out

    def stats(self, region=None):
        """OceanMesh2D msh.clean quality statistics (mean, mean - 3 standard deviations, minimum of qm) and
        more, for the whole mesh or for a region."""
        m = self.mesh
        mask = None if not region or region.get("type", "all") == "all" else self.region_mask(region, 0)
        E = np.arange(m.n_elems) if mask is None else np.flatnonzero(mask)
        if len(E) == 0:
            return {"ok": False, "message": "The region contains no elements."}
        q = self.field("quality")[E].astype(float)
        amin, amax = self.field("min_angle")[E], self.field("max_angle")[E]
        ac = self.field("area_change")[E]
        size = self.field("size")[E]
        nodes = np.unique(m.tri[E].ravel())
        interior = nodes[~m.boundary_nodes[nodes]]
        val = m.valence[interior]
        hist, edges = np.histogram(np.clip(q, 0, 1), bins=20, range=(0, 1))
        out = {"ok": True, "scope": "whole mesh" if mask is None else "selection", "elements": int(len(E)),
               "nodes": int(len(nodes)),
               "om2d": {"mean": float(q.mean()), "mean_minus_3std": float(q.mean() - 3 * q.std()), "min": float(q.min())},
               "quality_std": float(q.std()),
               "below": {f"{t:.1f}": float((q < t).mean() * 100) for t in (0.1, 0.3, 0.5)},
               "angle_min": float(amin.min()), "angle_max": float(amax.max()),
               "pct_angle_below_30": float((amin < 30).mean() * 100),
               "area_change_max": float(ac.max()), "pct_area_change_above_50": float((ac > 0.5).mean() * 100),
               "size_min_m": float(size.min()), "size_median_m": float(np.median(size)), "size_max_m": float(size.max()),
               "valence": {str(int(k)): int(c) for k, c in zip(*np.unique(val, return_counts=True))},
               "histogram": hist.tolist(),
               "invalid_elements": int(sum(np.isin(E, self.report.issues[k].index).sum()
                                           for k in ("inverted", "dangling", "duplicate_elem")
                                           if k in self.report.issues))}
        if self.thresholds.dt and m.depth is not None:
            if self.thresholds.model == "schism":
                out["courant_min"] = float(self.field("fine")[E].min())
            else:
                out["courant_max"] = float(self.field("courant")[E].max())
        return out

    def _in_view_estimate(self, bbox):
        x0, y0, x1, y1 = bbox
        n = 0.0
        for c, b in enumerate(self.chunk_box):
            w = max(0.0, min(x1, b[2]) - max(x0, b[0]))
            h = max(0.0, min(y1, b[3]) - max(y0, b[1]))
            a = max((b[2] - b[0]) * (b[3] - b[1]), 1e-30)
            n += len(self.chunk_elems[c]) * min(1.0, w * h / a)
        return n

    def labels(self, bbox, name="quality", limit=4000):
        bbox = _whole_box(bbox)
        if self._in_view_estimate(bbox) > 3 * limit:        # far too many: answer at once
            return {"ok": False, "count": int(self._in_view_estimate(bbox))}
        x0, y0, x1, y1 = bbox
        xs, ys, rs, vs = [], [], [], []
        vals = self.field(name)
        total = 0
        for c, b in enumerate(self.chunk_box):
            if b[2] < x0 or b[0] > x1 or b[3] < y0 or b[1] > y1:
                continue
            e = self.chunk_elems[c]
            P = self._tri_merc(self.mesh.tri[e])
            cen = P.mean(axis=1)
            sel = (cen[:, 0] >= x0) & (cen[:, 0] <= x1) & (cen[:, 1] >= y0) & (cen[:, 1] <= y1)
            total += int(sel.sum())
            if total > limit:
                return {"ok": False, "count": total}
            p = P[sel]
            ar = np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 1, 1] - p[:, 0, 1]) * (p[:, 2, 0] - p[:, 0, 0])) / 2
            xs.append(cen[sel, 0]); ys.append(cen[sel, 1]); rs.append(np.sqrt(ar)); vs.append(vals[e[sel]])
        if not xs:
            return {"ok": True, "x": [], "y": [], "r": [], "v": []}
        cat = lambda a: np.concatenate(a)
        return {"ok": True, "x": cat(xs).tolist(), "y": cat(ys).tolist(), "r": cat(rs).tolist(),
                "v": [None if not np.isfinite(v) else float(v) for v in cat(vs)]}

    def edge_lengths_of(self, a, b):
        """Lengths in metres of the edges a-b (great-circle for geographic meshes, corrected for the map
        scale of projected ones), as the mesh statistics measure them."""
        m = self.mesh
        if m.geographic:
            x, y = m.xy[:, 0], m.xy[:, 1]
            return Q.haversine(x[a], y[a], x[b], y[b])
        L = np.hypot(*(m.xy[a] - m.xy[b]).T)
        if m.projection is not None:
            L = L / (0.5 * (np.cosh(m.xy[a, 0] / Q.EARTH_RADIUS) + np.cosh(m.xy[b, 0] / Q.EARTH_RADIUS)))
        return L

    def edge_labels(self, bbox, limit=6000):
        """The edges of the elements in view with their lengths (metres), for drawing along the edges."""
        x0, y0, x1, y1 = _whole_box(bbox)
        es = []
        total = 0
        for c, b in enumerate(self.chunk_box):
            if b[2] < x0 or b[0] > x1 or b[3] < y0 or b[1] > y1:
                continue
            e = self.chunk_elems[c]
            P = self._tri_merc(self.mesh.tri[e])
            lo, hi = P.min(axis=1), P.max(axis=1)
            sel = (hi[:, 0] >= x0) & (lo[:, 0] <= x1) & (hi[:, 1] >= y0) & (lo[:, 1] <= y1)
            total += int(sel.sum())
            if total > limit:
                return {"ok": False, "count": total}
            es.append(e[sel])
        if not es:
            return {"ok": True, "a": [], "b": [], "len": []}
        t = self.mesh.tri[np.concatenate(es)].astype(np.int64)
        ed = np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
        ed = np.unique(np.sort(ed, axis=1), axis=0)
        L = self.edge_lengths_of(ed[:, 0], ed[:, 1])
        return {"ok": True, "a": self.merc[ed[:, 0]].round(10).tolist(), "b": self.merc[ed[:, 1]].round(10).tolist(),
                "len": L.round(3).tolist()}

    def edge_at(self, x, y):
        m = self.mesh
        e = self.element_at(x, y)
        t = m.tri[e]
        P = self.merc[t]
        best, bd = 0, np.inf
        for k in range(3):                       # nearest edge of the element to the point
            a, b = P[(k + 1) % 3], P[(k + 2) % 3]
            ab = b - a
            s = np.clip(np.dot([x - a[0], y - a[1]], ab) / max(np.dot(ab, ab), 1e-300), 0, 1)
            d = np.hypot(*(a + s * ab - [x, y]))
            if d < bd:
                best, bd = k, d
        a, b = int(t[(best + 1) % 3]), int(t[(best + 2) % 3])
        info = O.edge_flip_info(m, a, b)
        if info["ok"]:
            info["improves"] = O.flip_improves(info)
        info["edge_merc"] = [[float(c) for c in self.merc[a]], [float(c) for c in self.merc[b]]]
        if "nodes" in info:
            info["quad_merc"] = [[float(c) for c in self.merc[v]] for v in info["nodes"]]
        info["ids"] = [a + 1, b + 1]
        return info

    def _after_local_topology(self, new, nodes, before, msg, t0):
        """Bookkeeping after edge flips (same nodes and element count, a few rows changed)."""
        self.mesh = new
        E = new.ring_elements(nodes, 2)
        self.report = update_report(self.report, new, E)
        self._update_fields(E)
        dirty = sorted(set(self.chunk_of[E].tolist()))
        self._touch(dirty)
        self.version += 1
        after = self.report.counts()
        self.log.append(msg)
        return {"ok": True, "changed": 1, "message": f"{msg} in {1000 * (time.time() - t0):.0f} ms", "dirty": dirty,
                "issue_changes": {k: [before.get(k, 0), after.get(k, 0)] for k in after if before.get(k, 0) != after.get(k, 0)},
                "changed_categories": self._touched_categories(before, E)}

    def flip(self, req):
        with self.lock:
            t0 = time.time()
            if self._is_large():
                ab = [int(req["a"]), int(req["b"])]
                r = self._finish(self._locally(self._near(ab), lambda c, area: c.flip({**req, **dict(zip("ab", self._local_ids(area, ab)))})), t0)
                if r is not None:
                    return r
            new, info = O.flip_edge(self.mesh, int(req["a"]), int(req["b"]),
                                    require_improvement=bool(req.get("require_improvement", False)))
            if not info["ok"]:
                return {"ok": True, "changed": 0, "message": f"Edge not flipped: {info.get('reason', '')}."}
            before = self.report.counts()
            self._push_undo()
            q0, q1 = min(info["q_now"]), min(info["q_flip"])
            return self._after_local_topology(new, info["nodes"], before,
                                              f"flipped edge {self.node_name(info['a'])}-{self.node_name(info['b'])}: worst quality {q0:.3f} -> {q1:.3f}", t0)

    def set_crs(self, utm):
        """State the coordinate system a planar mesh is in (a UTM zone, EPSG code, 'cpp lon0 lat0', .prj file...):
        nothing moves, the mesh is only placed on the map."""
        with self.lock:
            spec = (utm or "").strip() or None
            try:
                view = ViewTransform(self.mesh.xy, self.mesh.geographic, spec)
            except (ValueError, OSError) as e:
                return {"ok": False, "message": str(e)}
            self.utm, self.view = view.utm, view
            self._done_view = view
            self.mesh.crs_text = self.utm
            self._full_prepare(first=True)
            self.version += 1
            return {"ok": True, "message": f"The mesh's coordinates are in {view.crs.label}" if view.crs else
                    "Coordinate system cleared"}

    def map_plane(self):
        """The plane of the mesh's own coordinate system, for a map laid out in it: a table of it round the mesh."""
        from ..crs import plane_table
        v = self.view
        if self.mesh is None or v.geographic or v.crs is None:
            return {"ok": False}
        lo, hi = self.merc.min(axis=0), self.merc.max(axis=0)
        t = plane_table(v.crs, (float(lo[0]), float(lo[1]), float(hi[0]), float(hi[1])))
        if t is None:
            return {"ok": False}
        return {"ok": True, "key": f"mesh:{v.utm}", "label": v.crs.label, "n": t[1].shape[0], "box": list(t[0]),
                "xy": base64.b64encode(np.ascontiguousarray(t[1], "<f8").tobytes()).decode()}

    def _round_the_globe(self, req):
        """A click on a map that goes round the pole may name a place by its other longitude: put it on the mesh's side."""
        x = req.get("x")
        if self.mesh is not None and self.mesh.geographic and isinstance(x, (int, float)) and len(self.merc):
            lo, hi = float(self.merc[:, 0].min()), float(self.merc[:, 0].max())
            for t in (1.0, -1.0):
                if not lo - 1e-6 <= x <= hi + 1e-6 and lo <= x + t <= hi:
                    req["x"] = x + t

    def crs_info(self):
        from ..crs import BUILTIN_EXAMPLES, _pyproj
        v = self.view
        return {"ok": True, "geographic": bool(self.mesh is not None and self.mesh.geographic),
                "label": ("geographic longitude/latitude" if v.geographic else (v.crs.label if v.crs else None)),
                "spec": ("geographic" if v.geographic else v.utm), "examples": list(BUILTIN_EXAMPLES),
                "pyproj": _pyproj() is not None}

    def project(self, req):
        """Convert the mesh's node positions to another coordinate system (undoable)."""
        from ..crs import CRS
        from ..meshops import reproject
        with self.lock:
            if self.mesh is None:
                return {"ok": False, "message": "No mesh."}
            src = CRS.geographic() if self.mesh.geographic else self.view.crs
            if src is None:
                return {"ok": False, "message": "First state the coordinate system the mesh is in now."}
            try:
                dst = CRS.parse(req.get("to", ""))
                if dst is None:
                    return {"ok": False, "message": "Give the coordinate system to project to."}
                t0 = time.time()
                new = reproject(self.mesh, src, dst)
            except (ValueError, OSError) as e:
                return {"ok": False, "message": str(e)}
            self.mesh.crs_text = None if self.mesh.geographic else self.utm
            new.crs_text = None if dst.kind == "geographic" else dst.spec()
            self.utm = new.crs_text
            self.view = ViewTransform(new.xy, new.geographic, self.utm)
            name = "geographic longitude/latitude" if dst.kind == "geographic" else dst.label
            return self._replace_mesh(new, f"projected the mesh from {'geographic longitude/latitude' if src.kind == 'geographic' else src.label} "
                                           f"to {name} ({time.time() - t0:.1f} s)")


    # -- data layers
    def add_layer(self, path, crs=None):
        with self.lock:
            path = clean_path(path)
            layer = G.load_layer(path, crs or None)
            layer._crs_arg = crs or None
            if layer.kind == "raster":
                self.fields.pop("elevation", None)
            return self._register_layer(layer)

    def _pack_lines(self, layer, info, notes=None):
        """The drawn geometry of a line layer (segments in map coordinates) and its summary in `info`."""
        # very large line files are thinned for display only (the full data are used for meshing)
        nv = layer.n_vertices
        stride = max(1, int(math.ceil(nv / 2_000_000)))
        if stride > 1:
            parts = [p if len(p) <= 4 * stride else np.vstack([p[::stride], p[-1:]]) for p in layer.parts]
            shown = G.LineLayer(layer.name, layer.path, layer.crs, parts, layer.closed)
            (notes if notes is not None else []).append(f"display shows every {stride}th vertex ({nv:,} vertices in the file, all used for meshing)")
        else:
            shown = layer
        seg = globe.short_ways(shown).reshape(-1, 2)
        mm = lonlat_to_merc(seg[:, 0], seg[:, 1]) if len(seg) else np.zeros((0, 2))
        o = mm.min(axis=0) if len(mm) else np.zeros(2)
        layer._payload = (mm - o).astype(np.float32).tobytes()
        layer._payload_all = layer._payload                        # before any hiding inside nests
        layer._seg_mid = (0.5 * (seg[0::2] + seg[1::2])).astype(np.float32) if len(seg) else np.zeros((0, 2), np.float32)
        layer._mask_sig = None
        info.update(origin=[float(o[0]), float(o[1])], parts=len(layer.parts), vertices=layer.n_vertices,
                    segments=int(len(seg) // 2), bbox=layer.bbox)
        singles = [p[0] for p in layer.parts if len(p) == 1]
        if singles:                                     # points (single-vertex parts) are drawn as dots
            sp = np.asarray(singles, float)[:20000]
            pm = lonlat_to_merc(sp[:, 0], sp[:, 1])
            info["points_merc"] = pm.round(10).tolist()
            info["n_points"] = len(singles)
            mm = np.vstack([mm, pm]) if len(mm) else pm
        if len(mm):
            info["merc_bbox"] = [float(mm[:, 0].min()), float(mm[:, 1].min()), float(mm[:, 0].max()), float(mm[:, 1].max())]

    def _register_layer(self, layer, role=None):
        with self.lock:
            mc = mesh_crs(self.view) if self.mesh is not None else G.CRS.geographic()
            notes = list(layer.notes)
            if self.mesh is None:
                notes.append(f"read as {layer.crs.label}; shown on the map in longitude/latitude")
            elif mc is None:
                notes.append("the mesh has no coordinate system (set its UTM zone) so the layer cannot be placed under it")
            elif layer.crs.same_as(mc):
                notes.append(f"same coordinate system as the mesh ({mc.label}): no reprojection needed")
            else:
                notes.append(f"reprojected from {layer.crs.label} to the mesh's {mc.label}")
            self._layer_seq += 1
            lid = self._layer_seq
            info = {"id": lid, "kind": layer.kind, "name": layer.name, "path": layer.path, "crs": layer.crs.label,
                    "notes": notes}
            if layer.kind == "lines":
                self._pack_lines(layer, info, notes)
            else:
                rgba, mb = layer.render_merc()
                layer._payload = rgba.tobytes()
                info.update(width=int(rgba.shape[1]), height=int(rgba.shape[0]), merc_bbox=mb, cells=[layer.width, layer.height],
                            cell_size=[abs(layer.dx), abs(layer.dy)], vertical=layer.vertical, bbox=layer.lonlat_bbox())
                self._fast_copy_info(layer, info)
            try:
                info["resolution"] = G.layer_resolution(layer)
                info["resolution_text"] = G.resolution_text(info["resolution"])
            except Exception as exc:                     # never let the summary stop a layer from loading
                info["resolution_text"] = f"resolution not measured ({exc})"
            if role:
                info["role"] = role
            layer.info = info
            self.layers[lid] = layer
            self.log.append(f"loaded {layer.kind} layer {layer.name}")
            return {"ok": True, **info}

    def layer_list(self):
        return [l.info for l in self.layers.values()]

    @staticmethod
    def _fast_copy_info(layer, info):
        """Whether the raster reads from a fast copy, and whether one is worth offering (with the space it needs)."""
        info["fast_copy"] = bool(getattr(layer, "_fast", None))
        info["fast_copy_possible"] = getattr(layer, "_tiff", None) is not None and not info["fast_copy"]
        offer = G.fast_copy_offer(layer)
        info["fast_copy_offer"] = offer
        if info["fast_copy_possible"]:
            need, free = G.fast_copy_estimate(layer)
            info["fast_copy_need"] = need
            info["fast_copy_free"] = free

    def fast_copy_layer(self, req):
        with self.lock:
            L = self.layers.get(int(req.get("id", -1)))
            if L is None or L.kind != "raster" or getattr(L, "_tiff", None) is None:
                return {"ok": False, "message": "A fast copy can be made of a GeoTIFF elevation model layer only."}
            if getattr(L, "_fast", None):
                return {"ok": True, "message": f"{L.name} already reads from its fast copy."}
            need, free = G.fast_copy_estimate(L)
            if free is not None and free < need * 1.1:
                return {"ok": False, "message": f"Not enough disk space in the cache folder: the copy needs about "
                                                f"{need / 1e9:.1f} GB and {free / 1e9:.1f} GB is free."}
            t0 = time.time()
            dest = G.fast_copy(L)
            L.info["notes"] = list(L.notes)
            self._fast_copy_info(L, L.info)
            size = os.path.getsize(dest)
            msg = (f"Fast copy of {L.name} made in {PROGRESS.clock(time.time() - t0)} ({size / 1e9:.2f} GB in the "
                   f"cache); it is used from now on, and whenever this file is added again.")
            self.log.append(msg)
            return {"ok": True, "message": msg, "layer": L.info}

    @staticmethod
    def _ids(v):
        return [int(i) for i in (v or []) if str(i).lstrip("-").isdigit()]

    @classmethod
    def clean_nests(cls, nests, lid):
        """Nest specs (as the page sends them) without layer `lid`: a nest whose outline it was is dropped; it is
        taken out of every nest's shorelines, elevation models, constraints, attractors, channels and weirs."""
        out = []
        for n in nests or []:
            if str(n.get("outline")) == str(lid):
                continue
            n = dict(n)
            for k in ("shorelines", "dems", "constraints", "channels"):
                if n.get(k) is not None:
                    n[k] = [i for i in n[k] if str(i) != str(lid)]
            for k in ("features", "weirs"):
                if n.get(k) is not None:
                    n[k] = [f for f in n[k] if str((f or {}).get("id")) != str(lid)]
            if n.get("flood") is not None and str(n["flood"]) == str(lid):
                n["flood"] = None
            out.append(n)
        return out

    def layer_uses(self, lid, nests=None):
        """What depends on layer `lid`, in plain words (the question asked before removing it).  `nests` are the
        page's nests; the server's copy of the last build is used without them."""
        L = self.layers.get(int(lid))
        if L is None:
            return []
        uses = []
        role_of = {"outline": "outline", "shorelines": "shoreline", "dems": "elevation model", "constraints": "constraint",
                   "channels": "channel", "flood": "floodplain"}
        for k, n in enumerate(nests if nests is not None else (self.build.get("nests") or [])):
            if not n.get("enabled", True):
                continue
            what = [w for key, w in role_of.items()
                    if (str(n.get(key)) == str(lid) if key in ("outline", "flood") else str(lid) in map(str, n.get(key) or []))]
            what += [w for key, w in (("features", "attractor"), ("weirs", "weir"))
                     if any(str((f or {}).get("id")) == str(lid) for f in n.get(key) or [])]
            if what:
                uses.append(f"nest {k + 1} ({', '.join(what)})" + (": the nest is removed with it" if "outline" in what else ""))
        if self.dem_order is not None and int(lid) in self.dem_order and len(self.dem_order) > 1:
            uses.append("the elevation model stack")
        D = self.build.get("domain")
        if D is not None:
            sets = [r["nest"] + 1 for r in (self.build.get("csets") or {}).get("sets", [])
                    if r["nest"] < len(D.data) and any(c is L for c in D.data[r["nest"]].nest.constraints)]
            if sets:
                uses.append("the constraint set" + ("s" if len(sets) > 1 else "") + " of nest " + ", ".join(map(str, sets)))
        steps = [sid for sid, st in self.nest_plan.items() if st.get("layer") == int(lid)]
        if steps:
            uses.append("the nest merge plan")
        made = [M.name for M in self.layers.values() if int(lid) in self._ids(M.info.get("made_from"))]
        if made:
            uses.append("made from it: " + ", ".join(made[:4]) + (" ..." if len(made) > 4 else "") + " (kept)")
        if getattr(L, "edited", False) and not getattr(L, "saved_edits", False):
            uses.append("it has edits not saved to a file")
        return uses

    def remove_layer(self, lid, dry_run=False, nests=None):
        """Remove a layer and every reference to it: the nests (the server's copy of the last build), the elevation
        model stack, colourings, the nest merge plan, other layers' and the mesh history's records (which keep only
        its name, marked removed).  Constraint sets made from it and the steps it fed are out of date afterwards.
        dry_run: only list its uses (the question the viewer asks first)."""
        with self.lock:
            lid = int(lid)
            L = self.layers.get(lid)
            if L is None:
                return {"ok": True, "uses": [], "removed": False}
            uses = self.layer_uses(lid, nests)
            if dry_run:
                return {"ok": True, "uses": uses, "name": L.name}
            D = self.build.get("domain")
            used_by_sets = D is not None and any(c is L for d in D.data for c in d.nest.constraints)
            used_by_domain = D is not None and (any(x is L for d in D.data for x in list(d.nest.shorelines) + list(d.nest.dems)
                                                     + list(d.nest.channels)) or
                                                 any(str(n.get("outline")) == str(lid) for n in self.build.get("nests") or []))
            self.layers.pop(lid)
            if L.kind == "raster":
                self.fields.pop("elevation", None)
            if self.dem_order is not None:
                self.dem_order = [i for i in self.dem_order if i != lid] or None
            if self.build.get("nests") is not None:
                self.build["nests"] = self.clean_nests(self.build["nests"], lid)
            if self.build.get("page"):                     # what a page reload brings back
                pg = self.build["page"]
                pg["nests"] = self.clean_nests(pg.get("nests") or [], lid)
                (pg.get("layers") or {}).pop(str(lid), None)
            for sid in [sid for sid, st in self.nest_plan.items() if st.get("layer") == lid]:
                self.nest_plan.pop(sid)
            name = L.name
            for M in self.layers.values():
                for d in (M.info,):
                    if lid in self._ids(d.get("made_from")):
                        d["made_from"] = [i for i in self._ids(d["made_from"]) if i != lid]
                        d["removed_inputs"] = sorted(set(d.get("removed_inputs", [])) | {name})
            for H in [self.mesh_history] + [e.get("history") or [] for e in self.earlier_meshes]:
                for st in H:
                    hit = False
                    for k in ("inputs", "layers"):
                        if lid in self._ids(st.get(k)):
                            st[k] = [i for i in self._ids(st[k]) if i != lid]
                            hit = True
                    if isinstance(st.get("names"), dict) and str(lid) in st["names"]:
                        st["names"].pop(str(lid))
                        hit = True
                    if hit:
                        st["removed"] = sorted(set(st.get("removed", [])) | {name})
            if used_by_sets or used_by_domain:
                for r in (self.build.get("csets") or {}).get("sets", []):
                    r["built"] = None                      # made from inputs that changed: out of date
            msg = f"Removed {name}" + (f" (it was used by {'; '.join(uses)})" if uses else "")
            self.log.append(msg)
            return {"ok": True, "removed": True, "uses": uses, "message": msg}

    def interp_note(self, req):
        """Whether the mesh is much coarser than the elevation model chosen: bilinear then skips what lies between nodes."""
        with self.lock:
            try:
                Ls = self._dem_stack(req.get("layers"), cuts=False) if req.get("layers") is not None or req.get("layer") in ("stack", None, "") \
                    else [self.layers[int(req["layer"])]]
            except (KeyError, ValueError):
                Ls = []
            if self.mesh is None or not Ls or not self.mesh.n_elems:
                return {"ok": True, "coarse": False}
            cell = min(G.cell_size_m(L) for L in Ls)
            if getattr(self, "_median_size", (None,))[0] != self.version:
                t = self.mesh.tri
                e = np.linspace(0, len(t) - 1, min(len(t), 50_000)).astype(np.int64)      # a sample is enough
                a, b, c = (self.edge_lengths_of(t[e, i], t[e, (i + 1) % 3]) for i in range(3))
                s = 0.5 * (a + b + c)
                self._median_size = (self.version, float(np.median(np.sqrt(4 / np.sqrt(3) * np.sqrt(np.maximum(s * (s - a) * (s - b) * (s - c), 0))))))
            size = self._median_size[1]
            return {"ok": True, "coarse": bool(size > 4 * cell), "element_m": size, "cell_m": cell}

    def interp(self, req):
        with self.lock:
            t0 = time.time()
            if req.get("layers") is not None or req.get("layer") in ("stack", None):
                members = self._dem_stack(req.get("layers"))
                if not members:
                    return {"ok": False, "message": "Add an elevation model first (Add data\u2026)."}
                layer = G.RasterStack("the elevation model stack", members) if len(members) > 1 else members[0]
            else:
                layer = self.layers.get(int(req["layer"]))
            if layer is None or layer.kind not in ("raster", "stack"):
                return {"ok": False, "message": "Choose an elevation model layer."}
            mc = mesh_crs(self.view)
            if mc is None:
                return {"ok": False, "message": "Set the mesh's UTM zone first."}
            region = req.get("region")
            nodes = None
            if region and region.get("type", "all") != "all":
                mask = self.region_mask(region, int(req.get("rings", 0)))
                nodes = np.unique(self.mesh.tri[mask].ravel())
            num = lambda k, d: d if req.get(k) in (None, "") else float(req.get(k))
            self.depth_method = (req.get("method") or "linear", num("N", 1.0))       # nodes added by a patch take the same
            new, info = G.interp_depth(self.mesh, layer, mc, nodes, self.depth_method[0], num("N", 1.0),
                                       bool(req.get("elevation", True)), num("offset", 0.0), num("min_depth", -np.inf),
                                       num("max_depth", np.inf), bool(req.get("ignore_overland", False)),
                                       "inside" if req.get("fill") else "ignore")
            if info["set"] == 0:
                return {"ok": True, "changed": 0, "message": "No mesh node lies on the elevation model."}
            new, again = self.heights_again(new, self.view.lonlat(new.xy) if self.view.georef and not new.geographic else None)
            before = self.report.counts()
            self._push_undo()
            self.mesh = new
            for k in ("depth", "courant", "timestep", "fine", "slope", "issues", "elevation"):
                self.fields.pop(k, None)
            th = Thresholds(**{**asdict(self.thresholds), "checks": ("courant", "too_coarse", "steep_slope")})
            self.report.issues.update(find_issues(new, th).issues)
            self.version += 1
            after = self.report.counts()
            src = layer.name if layer.kind != "stack" else "the stack (" + ", then ".join(L.name for L in layer.members if not getattr(L, "correction", False)) + ", later ones taking precedence)" + \
                (f" with {len(self.flow_cuts)} channel correction{'s' if len(self.flow_cuts) != 1 else ''}" if any(getattr(L, "correction", False) for L in layer.members) else "")
            msg = (f"depth from {src} by {info['method']} at {info['set']:,} of {info['nodes']:,} nodes"
                   f" ({info['outside_or_missing']:,} outside the model or without data"
                   + (f", {info['filled']:,} filled from the nearest node" if info["filled"] else "")
                   + f"); depth range {info['min']:.2f} to {info['max']:.2f} m; {time.time() - t0:.1f} s"
                   + "".join(". Then " + t if well else ". But " + t for t, well in again))
            self.log.append(msg)
            return {"ok": True, "changed": info["set"], "message": msg, "values_changed": True,
                    "issue_changes": {k: [before.get(k, 0), after.get(k, 0)] for k in after if before.get(k, 0) != after.get(k, 0)},
                    "changed_categories": ["courant", "too_coarse", "steep_slope"]}

    # -- deletion and renumbering
    DELETE_FIX = ("inverted", "dangling", "bridge", "duplicate_elem", "disconnected", "nonmanifold_edge")

    def delete(self, req):
        with self.lock:
            t0 = time.time()
            if req.get("elements") is not None:
                elems = np.asarray(req["elements"], np.int64)
            else:
                mask = self.region_mask(req.get("region", {}), int(req.get("rings", 0)))
                if req.get("flagged_only"):              # only elements whose deletion is the fix
                    cats = [k for k in (req.get("categories") or self.DELETE_FIX) if k in self.DELETE_FIX]
                    mask &= self.report.element_mask(self.mesh, cats)
                elems = np.flatnonzero(mask)
            if len(elems) == 0:
                return {"ok": False, "message": "Nothing selected to delete."}
            if len(elems) == self.mesh.n_elems:
                return {"ok": False, "message": "That would delete the whole mesh."}
            if self._is_large():
                core = elems
                if len(self._near(np.unique(self.mesh.tri[elems]))) == len(elems):          # a part on its own: a piece needs something to keep
                    core = np.r_[elems, np.flatnonzero(~np.isin(np.arange(len(elems) + 1), elems))[:1]]
                r = self._finish(self._locally(core, lambda c, area: c.delete({"elements": np.searchsorted(area.elems, elems),
                                                                               "remove_dangling": req.get("remove_dangling", True)})), t0)
                if r is not None:
                    return r
            old = self.mesh
            new, nm, em, info = O.delete_elements(old, elems, bool(req.get("remove_dangling", True)))
            facts = self._change_facts(old, new, nm, em) if info.get("deleted_elements") else None
            before = self.report.counts()
            self._push_undo()
            touched = np.unique(old.tri[em < 0].ravel())
            dirty = self._after_patch(new, nm, em, touched_old_nodes=touched, boundary_changed=True)
            after = self.report.counts()
            msg = (f"deleted {info['deleted_elements']:,} element(s)"
                   + (f" and {info['dangling_deleted']:,} dangling element(s)" if info["dangling_deleted"] else "")
                   + f"; {info['nodes_removed']:,} node(s) left without an element removed; {time.time() - t0:.1f} s")
            self.log.append(msg)
            diff = {k: [before.get(k, 0), after.get(k, 0)] for k in set(before) | set(after) if before.get(k, 0) != after.get(k, 0)}
            return {"ok": True, "changed": info["deleted_elements"], "message": msg, "dirty": dirty, "issue_changes": diff,
                    "changed_categories": list(self.report.issues), "review": facts}

    def renumber(self):
        with self.lock:
            t0 = time.time()
            new, nm, em, info = O.renumber(self.mesh)
            self._push_undo()
            self.report = update_report(self.report, new, np.zeros(0, np.int64), nm, em)
            self.mesh = new
            self.version += 1
            self._full_prepare()
            msg = (f"renumbered nodes by reverse Cuthill-McKee: bandwidth {info['bandwidth_before']:,} -> "
                   f"{info['bandwidth_after']:,} ({time.time() - t0:.1f} s)")
            self.log.append(msg)
            return {"ok": True, "changed": 1, "message": msg, "dirty": list(range(self.tree.n_leaves)), **info}


    # -- creating nodes and elements
    def add_node(self, req):
        with self.lock:
            xy = self.view.from_merc(np.array([[req["x"], req["y"]]]))[0]
            new, v = O.add_node(self.mesh, xy)
            self._push_undo()
            self.mesh = new
            self.merc = np.vstack([self.merc, [[req["x"], req["y"]]]])
            iss = self.report.issues.get("unused_node")
            if iss is not None:
                iss.index, iss.value = np.r_[iss.index, v], np.r_[iss.value, 0.0]
            self.version += 1
            msg = f"inserted node {v + 1:,}"
            self.log.append(msg)
            return {"ok": True, "changed": 1, "message": msg, "node": self.node_info(v), "dirty": [],
                    "changed_categories": ["unused_node"]}

    def _plan_node(self, req):
        x, y = float(req["x"]), float(req["y"])
        xy = self.view.from_merc(np.array([[x, y]]))[0]
        snap = None
        if req.get("r"):                                # a distance on the map, in metres here
            snap = float(req["r"]) * 40075016.686 / math.cosh(math.pi * (1 - 2 * y))
        return xy, self.element_at(x, y), snap

    def node_plan(self, req):
        """Preview of the Add node tool: the elements there would be, their quality, or why not."""
        with self.lock:
            xy, e, snap = self._plan_node(req)
            p = O.plan_insert(self.mesh, xy, e, bool(req.get("flip", True)), snap)
            if not p["ok"]:
                return {"ok": False, "reason": p["reason"]}
            at = self.view.to_merc(p["xy"][None])[0]
            P = np.array([[at if v == self.mesh.n_nodes else self.merc[v] for v in r] for r in p["rows"]])
            return {"ok": True, "kind": p["kind"], "at": at.tolist(), "tris": P.reshape(-1, 6).tolist(), "q": p["quality"].tolist(),
                    "flips": p["flips"], "q_before": float(p["quality_before"].min())}

    def node_insert(self, req):
        """Add a node where the map was clicked and join it to the mesh (one undo step)."""
        with self.lock:
            t0 = time.time()
            xy, e, snap = self._plan_node(req)
            if self._is_large():
                r = self._finish(self._locally([e], lambda c, area: c.node_insert(req)), t0, lambda r, of: int(of[r["node"]]))
                if r is not None:
                    return r
            old = self.mesh
            new, p = O.insert_node(old, xy, e, bool(req.get("flip", True)), snap)
            if not p["ok"]:
                return {"ok": True, "changed": 0, "message": f"No node added: {p['reason']}."}
            before = self.report.counts()
            self._push_undo()
            em = np.arange(old.n_elems)
            em[p["index"][p["index"] >= 0]] = -1
            dirty = self._after_patch(new, np.arange(old.n_nodes), em, boundary_changed=p["kind"] == "mesh edge")
            after = self.report.counts()
            where = {"inside": "inside an element", "edge": "on an edge", "mesh edge": "on the mesh's edge"}[p["kind"]]
            msg = (f"added node {self.node_name(new.n_nodes - 1):,} {where}" + (f", {p['flips']} edge{'s' if p['flips'] > 1 else ''} flipped" if p["flips"] else "")
                   + f": worst quality there {p['quality_before'].min():.3f} -> {p['quality'].min():.3f}")
            self.log.append(msg)
            return {"ok": True, "changed": 1, "message": f"{msg} ({1000 * (time.time() - t0):.0f} ms)", "node": new.n_nodes - 1, "dirty": dirty,
                    "issue_changes": {k: [before.get(k, 0), after.get(k, 0)] for k in after if before.get(k, 0) != after.get(k, 0)},
                    "changed_categories": self._touched_categories(before, self._last_E)}

    def add_element(self, req):
        with self.lock:
            t0 = time.time()
            if self._is_large():
                v = np.array([int(k) for k in req["nodes"]], np.int64)
                p = self.merc[v]
                lo, hi = p.min(axis=0), p.max(axis=0)
                over = [e[((self._tri_merc(self.mesh.tri[e]).max(axis=1) >= lo) & (self._tri_merc(self.mesh.tri[e]).min(axis=1) <= hi)).all(axis=1)]
                        for e, b in zip(self.chunk_elems, self.chunk_box) if len(e) and b[0] <= hi[0] and b[2] >= lo[0] and b[1] <= hi[1] and b[3] >= lo[1]]
                r = self._finish(self._locally(np.unique(np.concatenate([self._near(v)] + over)),
                                               lambda c, area: c.add_element({**req, "nodes": self._local_ids(area, v)}),
                                               loose=v[~self.mesh.used_nodes[v]]), t0)
                if r is not None:
                    return r
            old = self.mesh
            new, info = O.add_element(old, [int(v) for v in req["nodes"]], float(req.get("min_quality", 0.0)))
            if not info["ok"]:
                return {"ok": True, "changed": 0, "message": f"Element not created: {info['reason']}."}
            before = self.report.counts()
            self._push_undo()
            self.mesh = new
            e = new.n_elems - 1
            c = int(self.tree.assign(self._tri_merc(new.tri[[e]]).mean(axis=1))[0])
            self.chunk_of = np.r_[self.chunk_of, c]
            self.chunk_elems[c] = np.r_[self.chunk_elems[c], e]
            for k, v in list(self.fields.items()):
                self.fields[k] = np.r_[v, np.float32(np.nan)]
            E = new.ring_elements(info["nodes"], 2)
            self.report = update_report(self.report, new, E, np.arange(old.n_nodes), np.arange(old.n_elems),
                                        recheck_global=True)
            self._update_fields(E)
            dirty = sorted(set(self.chunk_of[E].tolist()))
            self._touch(dirty)
            self.version += 1
            after = self.report.counts()
            msg = (f"created element {self.elem_name(e):,} on nodes {', '.join(str(self.node_name(v)) for v in info['nodes'])} "
                   f"(quality {info['quality']:.3f}) in {1000 * (time.time() - t0):.0f} ms")
            self.log.append(msg)
            return {"ok": True, "changed": 1, "message": msg, "dirty": dirty,
                    "issue_changes": {k: [before.get(k, 0), after.get(k, 0)] for k in after if before.get(k, 0) != after.get(k, 0)},
                    "changed_categories": self._touched_categories(before, E) + ["unused_node"]}


    # -- projects: everything needed to come back to the work later
    PROJECT_FORMAT = "OceanMeshStudio project"

    def _project_layers(self, pdir, ui, keep=None):
        """The data layers for a project file: ([entry, ...], how many hold their own lines).  keep(entry, layer) stores the points of a layer
        that has no file, or whose edits are not in one (in the entry itself, unless given)."""
        if keep is None:
            def keep(e, L):
                e["parts"] = [np.asarray(q, float).tolist() for q in L.parts]     # exactly: the mesh depends on the last digit
        layers, embedded = [], 0
        for lid, L in self.layers.items():
            if getattr(L, "generated", None):
                continue
            info = L.info
            e = {"id": lid, "kind": info["kind"], "name": info["name"], "ui": ui.get(str(lid), {})}
            src = info.get("path") or ""
            if L.kind == "lines" and getattr(L, "edited", False):    # edits not saved to a file: kept in the project
                keep(e, L)
                e["closed"] = [bool(c) for c in L.closed]
                e["notes"] = ["edited, not saved to a file"]
                e["edited_from"] = info.get("edited_from") or src
                if L.records is not None and L.rec_of is not None:
                    e["records"], e["rec_of"], e["fields"] = L.records, list(L.rec_of), L.fields
                try:
                    e["crs_spec"] = L.crs.spec() if L.crs is not None else None
                except ValueError:
                    e["crs_spec"] = None
                embedded += 1
            elif src and Path(src).exists():
                e["path"] = str(Path(src).resolve())
                try:
                    e["path_rel"] = Path(os.path.relpath(Path(src).resolve(), pdir.resolve())).as_posix()   # opens on any system
                except ValueError:                      # another drive on Windows
                    pass
                if getattr(L, "_crs_arg", None):
                    e["crs"] = L._crs_arg
            elif L.kind == "lines":                     # drawn on the map, or its file is gone: keep the lines
                keep(e, L)
                e["closed"] = [bool(c) for c in L.closed]
                e["notes"] = [n for n in info.get("notes", []) if "drawn" in n] or ["kept in the project file"]
                if getattr(L, "contour_labels", None):
                    e["contour_labels"] = L.contour_labels
                if info.get("levels"):
                    e["levels"] = info["levels"]
                embedded += 1
            else:
                continue
            layers.append(e)
        return layers, embedded

    def _project_doc(self, req, layers, mesh):
        """The project file's contents."""
        from .. import __version__, build_info
        C = self.build.get("csets") or {}
        csets = [{"nest": r["nest"], "ll": np.asarray(r["ll"], float).tolist(),
                  "segs": np.asarray(r["segs"], np.int64).tolist(), "h": np.asarray(r["h"], float).tolist(),
                  "edited": int(r.get("edited", 0))} for r in C.get("sets", [])]
        return {"format": self.PROJECT_FORMAT, "version": 1, "software": f"OceanMeshStudio {__version__}",
                "commit": build_info()["commit"],
                "saved": time.strftime("%Y-%m-%d %H:%M:%S"), "utm": self.utm, "layers": layers, "mesh": mesh, "heights": self.heights_doc(), "channels": self.flow_doc(),
                "state": req.get("state") or {}, "constraint_sets": csets,
                "mesh_history": self.mesh_history if self.mesh is not None else [], "earlier_meshes": self.earlier_meshes,
                "constraint_settings": {k: C.get(k) for k in ("collar", "clean", "meeting", "none")}}

    def save_project(self, req):
        """Write a project file (JSON): the data layers (by path, relative to the project as well; drawn and
        derived lines are kept in the file), the page's settings (nests, sizes, generation and boundary options, view), and
        the mesh, written next to the project as <name>_mesh.14 so that it keeps its edits and boundaries."""
        with self.lock:
            p = Path(clean_path(req["path"]))
            if p.suffix.lower() != ".om2c":
                p = p.with_name(p.name + ".om2c")
            if p.exists() and not req.get("overwrite"):
                return {"ok": False, "message": f"{p} exists; tick overwrite to replace it."}
            p.parent.mkdir(parents=True, exist_ok=True)
            layers, embedded = self._project_layers(p.parent, req.get("ui_layers") or {})
            mesh = None
            msg_mesh = ""
            if self.mesh is not None:
                if req.get("include_mesh", True):
                    mp = p.with_name(p.stem + "_mesh.14")
                    write_mesh(mp, self.mesh, overwrite=True, constraints=True)
                    self.done_save(mp)
                    mesh = {"file": mp.name, "nodes": self.mesh.n_nodes, "source": str(self.path) if self.path else ""}
                    mesh.update(self._save_nodal(p.with_name(p.stem + "_mesh.13")))
                    if any(RV.flows_to_json(self.mesh)):
                        mesh["rivers"] = RV.flows_to_json(self.mesh)
                    msg_mesh = f"; mesh written to {mp.name} ({self.mesh.n_nodes:,} nodes)"
                elif req.get("mesh_path"):
                    mp = Path(clean_path(req["mesh_path"]))
                    mesh = {"path": str(mp.resolve())}
                    try:
                        mesh["path_rel"] = Path(os.path.relpath(mp.resolve(), pdir.resolve())).as_posix()
                    except ValueError:
                        pass
                    msg_mesh = f"; mesh referenced from {mp}"
            doc = self._project_doc(req, layers, mesh)
            doc["heights"] = self.heights_doc(p.parent)
            tmp = p.with_name(p.name + ".tmp")
            tmp.write_text(json.dumps(doc, indent=1))
            os.replace(tmp, p)
            self.project_path = p
            FILES.remember(p)
            msg = f"Saved project {p} ({len(layers)} layer{'s' if len(layers) != 1 else ''}" + \
                  (f", {embedded} kept in the file" if embedded else "") + ")" + msg_mesh
            self.log.append(msg)
            return {"ok": True, "message": msg, "path": str(p)}

    def load_project(self, req):
        """Read a project file: reopen its mesh and data layers (each file is looked for where it was, then
        relative to the project) and return the page's settings with the new layer ids."""
        with self.lock:
            kept = RC.find(req["recover"]) if req.get("recover") else None     # unsaved work of a viewer that ended
            p = Path(kept["path"] if kept else clean_path(req["path"]))
            doc = json.loads(p.read_text(encoding="utf-8") if kept else p.read_text())
            if doc.get("format") != self.PROJECT_FORMAT:
                return {"ok": False, "message": f"{p.name} is not an OceanMeshStudio project."}
            pdir = p.parent

            def find(entry):
                rel = entry.get("path_rel") and str(entry["path_rel"]).replace("\\", "/")   # saved on Windows before 1.5
                for c in (entry.get("path"), rel and str(pdir / rel),
                          entry.get("file") and str(pdir / entry["file"])):
                    if c and Path(c).exists():
                        return c
                return None

            missing, notes = [], []
            missing += self.heights_load(doc, find)
            # the mesh first: layers are placed relative to it
            self.utm = doc.get("utm") or self.utm
            m = None if req.get("without_mesh") else doc.get("mesh")
            if m:
                mp = find(m)
                if mp:
                    self.set_mesh(RC.read_mesh_copy(mp) if kept else RV.flows_from_json(read_mesh(mp), m.get("rivers")), None if kept else mp)
                    notes += self._load_nodal(m, pdir)
                    if doc.get("mesh_history"):
                        self.mesh_history = list(doc["mesh_history"])
                    self.earlier_meshes = list(doc.get("earlier_meshes") or [])
                    self.path = Path(m["source"]) if m.get("source") else None if kept else Path(mp)
                    if kept and m.get("source"):
                        self.done_read(m["source"])
                    self.save_target = mp
                else:
                    missing.append(m.get("file") or m.get("path") or "mesh")
            if not m or m and not find(m):
                self.mesh, self.report, self.path, self.done = None, None, None, None
                self.view = ViewTransform(np.zeros((1, 2)), True, None)
                self.merc = np.zeros((0, 2))
                self.chunk_elems, self.chunk_box, self.chunk_version = [], [], []
                self.undo, self.redo = [], []
                self.version += 1
            self.generated_from = None
            self.layers.clear()
            self.build = {"domain": None, "efx": None, "invert": False}
            if (doc.get("constraint_settings") or {}).get("none") and not doc.get("constraint_sets"):
                self._csets()["none"] = True              # every set had been deleted: still no constraints
            if doc.get("constraint_sets"):                 # kept as they were; out of date until rebuilt or used as they are
                cst = doc.get("constraint_settings") or {}
                C = self._csets()
                C.update(collar=float(cst.get("collar") or 0.5), clean=bool(cst.get("clean", True)), meeting=cst.get("meeting") or "apart")          # (sets from before 2.0)
                C["sets"] = [{"nest": int(r["nest"]), "ll": np.asarray(r["ll"], float).reshape(-1, 2),
                              "segs": np.asarray(r["segs"], np.int64).reshape(-1, 2), "h": np.asarray(r["h"], float),
                              "edited": int(r.get("edited", 0)), "undo": [], "redo": [], "built": None}
                             for r in doc["constraint_sets"]]
            out_layers, idmap = [], {}
            for e in doc.get("layers", []):
                try:
                    if e.get("lines"):                     # unsaved work: its points are in a file of their own
                        e["parts"] = RC.read_lines(pdir / e["lines"])
                    src = find(e)
                    if src:
                        L = G.load_layer(src, e.get("crs"))
                        L._crs_arg = e.get("crs")
                        L.name = e.get("name") or L.name
                    elif e.get("parts"):
                        crs = G.CRS.geographic()
                        if e.get("crs_spec"):
                            try:
                                crs = G.CRS.parse(e["crs_spec"]) or crs
                            except Exception:
                                pass
                        L = G.LineLayer(e.get("name") or "lines", "", crs,
                                        [np.asarray(q, float).reshape(-1, 2) for q in e["parts"]], list(e.get("closed") or []), list(e.get("notes") or []))
                        if e.get("records") is not None and e.get("rec_of") is not None:
                            L.records, L.rec_of = e["records"], list(e["rec_of"])
                            L.fields = [tuple(f) for f in e["fields"]] if e.get("fields") else None
                        if e.get("edited_from"):
                            L.edited, L.saved_edits = True, False
                    else:
                        missing.append(e.get("path") or e.get("name"))
                        continue
                    if e.get("contour_labels"):
                        L.contour_labels = e["contour_labels"]
                    info = self._register_layer(L)
                    info = {k: v for k, v in info.items() if k != "ok"}
                    if e.get("contour_labels"):
                        info["contour_labels"] = e["contour_labels"]; info["levels"] = e.get("levels")
                    if e.get("edited_from"):                   # unsaved edits: Save still writes beside or over the original
                        info["edited_from"] = L.info["edited_from"] = e["edited_from"]
                        info["edited"] = L.info["edited"] = True
                    idmap[str(e["id"])] = info["id"]
                    out_layers.append({"info": info, "ui": e.get("ui") or {}, "old_id": e["id"]})
                except Exception as ex:                    # one bad layer should not stop the rest
                    missing.append(f"{e.get('path') or e.get('name')} ({ex})")
            def remap(steps):                              # layer ids are new in this session
                for s in steps or []:
                    names = s.get("names") if isinstance(s.get("names"), dict) else {}
                    newnames = {}
                    for k in ("inputs", "layers"):
                        if s.get(k):
                            out = []
                            for i in s[k]:
                                if str(i) in idmap:
                                    out.append(idmap[str(i)])
                                    if str(i) in names:
                                        newnames[str(idmap[str(i)])] = names[str(i)]
                                elif k == "layers" and str(i) in names:
                                    # a built layer (boundary, size function) is not kept in projects: its record is
                                    out.append(-1 - abs(int(i)))    # kept by name, under an id no layer has
                                    newnames[str(-1 - abs(int(i)))] = names[str(i)]
                            s[k] = out
                    if names:
                        s["names"] = newnames
            self.flow_load(doc, idmap)
            remap(self.mesh_history)
            for e in self.earlier_meshes:
                remap(e.get("history"))
            self.project_path = Path(kept["project"]) if kept and kept["project"] else None if kept else p
            if kept:
                self._base = {"mesh": None, "rest": None}
            elif not req.get("without_mesh"):
                FILES.remember(p)
            msg = (f"Restored the work of {time.strftime('%Y-%m-%d %H:%M', time.localtime(kept['saved']))}: " if kept else f"Opened project {p.name}: ") + f"{len(out_layers)} layer{'s' if len(out_layers) != 1 else ''}" + \
                  (f", mesh of {self.mesh.n_nodes:,} nodes" if self.mesh is not None else "") + \
                  (f"; not found: {', '.join(missing)}" if missing else "")
            self.log.append(msg)
            return {"ok": True, "message": msg, "layers": out_layers, "idmap": idmap, "state": doc.get("state") or {},
                    "constraint_sets": len((self.build.get("csets") or {}).get("sets", [])),
                    "has_mesh": self.mesh is not None, "missing": missing, "saved": doc.get("saved"),
                    "project": str(self.project_path or ""), "mesh_file": str(self.save_target) if self.mesh is not None and m else None}

    def export_domains(self, req):
        """Write the nests' outlines (polygons with name, h0 and order) and, once the domain is built, the
        boundary used for meshing (lines) to a shapefile or GeoJSON file."""
        with self.lock:
            p = Path(clean_path(req["path"]))
            over = bool(req.get("overwrite"))
            specs = req.get("nests") or []
            feats, written = [], []
            D = self.build.get("domain")
            for k, s in enumerate(specs):
                props = {"name": s.get("name") or f"nest {k + 1}", "order": k + 1, "h0": float(s.get("h0") or 0)}
                oid = s.get("outline")
                if oid not in (None, "", "extent") and self.layers.get(int(oid)) is not None:
                    L = self.layers[int(oid)]
                    rings = [q for q, c in zip(L.parts, L.closed) if c and len(q) >= 3] or [q for q in L.parts if len(q) >= 3]
                elif D is not None and k < len(D.data):     # 'extent of the data': the nest's grid box
                    whole = k == 0 and getattr(D, "whole_globe", False)
                    b = (-180.0, D.limit, 180.0, 90.0) if whole else D.data[k].grid.box
                    rings = [np.array([[b[0], b[1]], [b[2], b[1]], [b[2], b[3]], [b[0], b[3]]]) if whole else D.to_lonlat(np.array([[b[0], b[1]], [b[2], b[1]], [b[2], b[3]], [b[0], b[3]]]))]
                    props["outline"] = "the whole globe" if whole else "extent of the data"
                else:
                    continue
                feats.append((rings, props))
            if req.get("outlines", True):
                if not feats:
                    return {"ok": False, "message": "No nest has an outline to save yet (build the domain for nests that use the data's extent)."}
                written.append(G.write_features(p, feats, polygons=True, overwrite=over))
            if req.get("boundary", True) and D is not None:
                ext = p.suffix if p.suffix.lower() in (".shp", ".geojson", ".json") else ".shp"
                bp = p.with_name(p.stem + "_boundary" + ext)
                lines = D.boundary_lines_lonlat()
                written.append(G.write_features(bp, [([q], {"kind": "meshing boundary", "part": i + 1}) for i, q in enumerate(lines)],
                                                polygons=False, overwrite=over))
            if not written:
                return {"ok": False, "message": "Nothing to save: build the domain to save its meshing boundary."}
            msg = "Saved " + " and ".join(written)
            self.log.append(msg)
            return {"ok": True, "message": msg, "files": written}

    # -- mesh generation (build stage): nests, domain, sizes, generation
    def _lines(self, ids):
        out = []
        for i in ids or []:
            L = self.layers.get(int(i))
            if L is None or L.kind != "lines":
                raise ValueError(f"layer {i} is not a line layer")
            out.append(L)
        return out

    def _rasters(self, ids):
        out = []
        for i in ids or []:
            L = self.layers.get(int(i))
            if L is None or L.kind != "raster" or getattr(L, "generated", None):
                raise ValueError(f"layer {i} is not an elevation model")
            out.append(L)
        return out

    def _nests_from(self, specs, extras=None):
        nests = self._nests_from_specs(specs)
        ex = extras or {}
        if ex.get("seeds") and nests:                          # where the flood over low ground also starts, from the map
            q = np.asarray(ex["seeds"], float).reshape(-1, 2)
            nests[0].seeds = merc_to_lonlat(q[:, 0], q[:, 1]).tolist()
        feats = [(self.layers[int(f["id"])], f.get("h"), f.get("rate"), f.get("max")) for f in ex.get("features", [])]
        chans = self._lines(ex.get("channels"))
        for n in nests:
            n.features = list(n.features) + feats
            n.channels = list(n.channels) + chans
        # constraint lines and weirs belong to the finest nest that contains them (each is cut or fixed once)
        def finest(L):
            c = np.vstack(L.parts).mean(axis=0)
            best = 0
            for k, n in enumerate(nests):
                if n.outline is None:
                    continue
                if ED.inpoly(c[None, :], ED.ring_edges([np.asarray(r, float) for r in n.outline]))[0]:
                    best = k
            return best
        if not any(isinstance(s, dict) and "constraints" in s for s in specs or []):
            # older requests and projects: each constraint layer goes to the finest nest containing its centre
            for i in ex.get("constraints", []):
                L = self.layers[int(i)]
                nests[finest(L)].constraints.append(L)
        for w in ex.get("weirs", []):
            L = self.layers[int(w["id"])]
            nests[finest(L)].weirs.append((L, w.get("crest", 1.0), w.get("width"), w.get("spacing")))
        return nests

    def _nests_from_specs(self, specs):
        nests = []
        for k, s in enumerate(specs):
            outline = None
            oid = s.get("outline")
            if oid not in (None, "", "extent"):
                L = self.layers.get(int(oid))
                if L is None or L.kind != "lines":
                    raise ValueError(f"nest {k + 1}: its outline layer is missing")
                outline = [p for p, c in zip(L.parts, L.closed) if c and len(p) >= 3] or [p for p in L.parts if len(p) >= 3]
            num = lambda key, d=None: d if s.get(key) in (None, "") else float(s[key])
            nests.append(ED.Nest(
                name=s.get("name") or f"nest {k + 1}", outline=outline,
                shorelines=self._lines(s.get("shorelines")), dems=self._rasters(s.get("dems")),
                h0=num("h0", 1000.0), min_area=None if s.get("min_area") in (None, "") else float(s["min_area"]) * 1e6,
                window=int(num("window", 0)), narrow=max(0.0, num("narrow", 0.0)), source=s.get("source", "vector"), level=num("level", 0.0),
                floodplain=num("floodplain"), flood_area=self._lines([s["flood"]]) if s.get("flood") not in (None, "") else [], size=size_options(s.get("size") or {}),
                features=[(self.layers[int(f["id"])], f.get("h"), f.get("rate"), f.get("max")) for f in s.get("features", [])],
                channels=self._lines(s.get("channels")), constraints=self._lines(s.get("constraints")),
                weirs=[(self.layers[int(w["id"])], w.get("crest", 1.0), w.get("width"), w.get("spacing")) for w in s.get("weirs", [])],
                enabled=bool(s.get("enabled", True)), transition=s.get("transition") or None,
                globe=k == 0 and bool(s.get("globe")), south=num("south")))
            if nests[-1].globe:
                nests[-1].outline = None
        if not nests:
            raise ValueError("add at least one nest")
        return nests

    def _drop_generated(self, kinds):
        for k in [k for k, L in self.layers.items() if getattr(L, "generated", None) in kinds]:
            self.layers.pop(k)

    @staticmethod
    def _globe_question(nests):
        """What to ask before a very large whole-globe domain is built, or None.  It is a question: the answer may be yes."""
        on = [n for n in nests if n.enabled]
        if not on or not on[0].globe:
            return None
        h0 = float(on[0].h0)
        c, mem = globe.cost(h0), PAR.memory()
        tight = mem is not None and c["bytes"] > 0.6 * mem
        if h0 >= globe.PAUSE_H0 and not tight:
            return None
        gb = lambda v: f"{v / 1e9:.0f} GB" if v >= 1e10 else f"{v / 1e9:.1f} GB"
        text = (f"The whole-globe nest has a smallest size of {h0 / 1000:g} km" + (" (4 km is the usual limit)" if h0 < globe.PAUSE_H0 else "")
                + f". A mesh of about {c['nodes'] / 1e6:.2g} million nodes, needing about {gb(c['bytes'])} of memory" + (f" (this computer has {gb(mem)})" if mem else "")
                + f" and roughly {RV.duration(c['seconds'])}. ")
        if mem is not None and c["bytes"] > mem:
            text += "That is more than there is: the computer may become very slow or the build may fail. "
        return text + "Finer nests on top of a 4 km globe cost much less. Continue anyway?"

    def build_domain(self, req):
        with self.lock:
            t0 = time.time()
            tm = {}
            nests = self._nests_from(req.get("nests") or [], req)
            ask = None if req.get("go_ahead") else self._globe_question(nests)
            if ask:
                return {"ok": False, "confirm": True, "message": ask}
            tm["inputs"] = time.time() - t0
            need_dem = any(n.size.needs_dem() for n in nests if n.size)
            t1 = time.time()
            try:
                D = globe.make_domain(nests, invert=bool(req.get("invert", False)), need_dem=need_dem)
            except globe.TooWide as e:                         # not a mistake to stop at: the page offers the whole globe instead
                return {"ok": False, "too_wide": True, "message": str(e)}
            tm["domain"] = time.time() - t1
            CANCEL.check()
            self.build["weir_edit_mark"] = {i: (L.__dict__.get("_edits") or [None])[-1] for i, L in self.layers.items()
                                            if any(x[0] is L for n in nests for x in n.weirs)}
            self._drop_generated(("region", "prepared", "edgefx"))
            t1 = time.time()
            area = float(D.area() / 1e6)
            tm["area"] = time.time() - t1
            t1 = time.time()
            layers = [self._prepared_layer(D)]
            tm["boundary layer"] = time.time() - t1
            t1 = time.time()
            layers.append(self._mask_layer(D))
            tm["region image"] = time.time() - t1
            self.build.update(domain=D, efx=None, invert=D.invert, nests=req.get("nests"), page=req.get("page"))
            self._made_from(layers, self._req_inputs(req, ("outline", "shorelines", "dems", "weirs")), "domain")
            self.build["weir_issues"] = check_weirs(D)
            notes = [f"nest {k + 1} ({d.nest.name}): " + "; ".join(d.notes) for k, d in enumerate(D.data)] + D.notes
            total = time.time() - t0
            notes.append("build time " + f"{total:.1f} s: " + ", ".join(f"{k} {v:.1f} s" for k, v in tm.items()))
            return {"ok": True, "notes": notes, "area_km2": area, "seconds": total, "timing": tm,
                    "nests": [{"name": d.nest.name, "h0": d.nest.h0, "cell": d.grid.dx, "cells": [d.grid.nx, d.grid.ny]} for d in D.data],
                    "layers": layers, **self.weirs_info()}

    # -- weirs of the domain: what they are, what is wrong with them, and the suggested repair
    def weirs_info(self):
        """{weirs: [...], weir_issues: [...]} for the last domain build (empty when none is built)."""
        D = self.build.get("domain")
        if D is None:
            return {"weirs": [], "weir_issues": []}
        def merc(P):
            ll = D.to_lonlat(np.atleast_2d(np.asarray(P, float)))
            return lonlat_to_merc(ll[:, 0], ll[:, 1]).round(12).tolist()
        ids = {id(L): i for i, L in self.layers.items()}
        stretch = getattr(D, "weir_stretch", None) or [1.0] * len(D.all_weirs())
        ws = [{"name": w.name, "layer": ids.get(id(w.layer)), "part": w.part, "nest": k + 1, "width": w.width / s, "crest": w.height,
               "spacing": w.spacing / s, "pairs": len(w.front), "ring": merc(w.ring) if w.ok else [], "line": merc(w.crest)}
              for w, k, s in zip(D.all_weirs(), D.weir_nest, stretch)]
        iss = [{**{k: p[k] for k in ("severity", "kind", "weir", "other", "message", "repair")}, "merc": merc(p["at"])[0]}
               for p in self.build.get("weir_issues") or []]
        return {"weirs": ws, "weir_issues": iss}

    def weir_fix(self, req):
        """The suggested repair of weir problem `issue`: the weir's line cut back from what it meets.  A preview
        (kept and removed stretches) unless apply=true, which edits the layer (one undo step of Edit points)."""
        with self.lock:
            D, iss = self.build.get("domain"), self.build.get("weir_issues") or []
            i = int(req.get("issue", -1))
            if D is None or not 0 <= i < len(iss) or not iss[i]["repair"]:
                return {"ok": False, "message": "There is no suggested repair for this: edit the weir's line by hand."}
            w = D.all_weirs()[iss[i]["weir"]]
            lid = next((j for j, L in self.layers.items() if L is w.layer), None)
            if lid is None or w.part >= len(w.layer.parts):
                return {"ok": False, "message": "The weir's layer has changed: build the domain again."}
            if (w.layer.__dict__.get("_edits") or [None])[-1] is not self.build.get("weir_edit_mark", {}).get(lid):
                return {"ok": False, "message": "The weir's line was edited since the domain was built: build the domain again."}
            keep, gone = cut_back(D, iss[i])
            if not keep:
                return {"ok": False, "message": f"Cutting {w.name} back would leave nothing long enough (three spacings of {w.spacing:g} m): "
                                                "move it, or give it a smaller spacing."}
            m = lambda P: lonlat_to_merc(P[:, 0], P[:, 1]).round(12).tolist()
            if not req.get("apply"):
                return {"ok": True, "keep": [m(P) for P in keep], "gone": [m(P) for P in gone], "layer": lid,
                        "message": f"{w.name} would be cut back" + (f" into {len(keep)} pieces" if len(keep) > 1 else "")}
            r = self.vector_edit({"id": lid, "op": "replace", "part": w.part, "pieces": [P.tolist() for P in keep]})
            if r["ok"]:
                r.update(layer=lid, message=f"{w.name} cut back" + (f" into {len(keep)} pieces" if len(keep) > 1 else "") + ": build the domain again")
                self.log.append(r["message"])
            return r

    def _req_inputs(self, req, kinds):
        """Layer ids a build request uses, of the given kinds (outline, shorelines, dems, constraints, features, channels)."""
        ids = []
        for s in req.get("nests") or []:
            if "outline" in kinds and s.get("outline") not in (None, ""):
                ids.append(s["outline"])
            if "shorelines" in kinds and s.get("flood") not in (None, ""):
                ids.append(s["flood"])
            for k in ("shorelines", "dems", "constraints"):
                if k in kinds:
                    ids += list(s.get(k) or [])
        if "features" in kinds:
            ids += [f.get("id") for f in req.get("features") or []]
        if "weirs" in kinds:
            ids += [w.get("id") for w in req.get("weirs") or []]
        if "channels" in kinds:
            ids += list(req.get("channels") or [])
        out = []
        for i in ids:
            try:
                i = int(i)
            except (TypeError, ValueError):
                continue
            if i in self.layers and i not in out:
                out.append(i)
        return out

    def _made_from(self, infos, inputs, step):
        """Record which input layers a built layer came from (Layers: each mesh's branch names them)."""
        for info in infos:
            L = self.layers.get(int(info["id"]))
            for d in (info, getattr(L, "info", None) or {}):
                d["made_from"] = list(inputs)
                d["made_by"] = {"step": step, "time": time.strftime("%Y-%m-%d %H:%M")}

    def _prepared_layer(self, D):
        """The domain boundary as it will be meshed, with points coloured by spacing relative to h0/2."""
        lines = D.boundary_lines_lonlat()
        L = G.LineLayer("domain boundary", "", G.CRS.geographic(), lines, [bool(len(l) > 2 and np.allclose(l[0], l[-1])) for l in lines],
                        ["the boundary used for meshing: outlines and shorelines after clipping, filtering, smoothing and resampling"])
        info = self._register_layer(L, role="prepared")
        info["generated"] = L.info["generated"] = True          # kept on the stored info too, for a page reload
        L.generated = "prepared"
        A, B = D.A, D.B
        mid = 0.5 * (A + B)
        seg = np.hypot(*(B - A).T)
        from ..mesh import TransverseMercator
        if not isinstance(D.proj, TransverseMercator):
            seg = seg / D.proj.scale(mid)
        h0_at = np.full(len(A), D.h0)
        k_of = D.nest_of(mid)
        for k, d in enumerate(D.data):
            h0_at[k_of == k] = d.nest.h0
        ll = D.to_lonlat(A)
        mm = lonlat_to_merc(ll[:, 0], ll[:, 1])
        o = mm.min(axis=0)
        L.vertex_payload = np.c_[mm - o, seg / (h0_at / 2)].astype(np.float32).tobytes()
        info["vertex_origin"] = [float(o[0]), float(o[1])]
        lat = float(np.mean(ll[:, 1]))
        info["vertex_step_merc"] = float(D.h0 / 2 / (40075016.686 * math.cos(math.radians(lat))))
        return info

    def _merc_raster(self, D, max_px):
        from ..mesh import TransverseMercator
        if not isinstance(D.proj, TransverseMercator):
            lo, hi = D.lonlat_box()
        else:
            boxes = [d.grid.box for d in D.data]
            x0 = min(b[0] for b in boxes); y0 = min(b[1] for b in boxes); x1 = max(b[2] for b in boxes); y1 = max(b[3] for b in boxes)
            corners = D.to_lonlat(np.array([[x0, y0], [x1, y1], [x0, y1], [x1, y0]]))
            lo, hi = corners.min(axis=0), corners.max(axis=0)
        m0 = lonlat_to_merc(np.array([lo[0]]), np.array([hi[1]]))[0]
        m1 = lonlat_to_merc(np.array([hi[0]]), np.array([lo[1]]))[0]
        span = m1 - m0
        W = int(max(2, round(max_px * span[0] / max(span))))
        H = int(max(2, round(max_px * span[1] / max(span))))
        MX, MY = np.meshgrid(m0[0] + (np.arange(W) + 0.5) / W * span[0], m0[1] + (np.arange(H) + 0.5) / H * span[1])
        from ..crs import merc_to_lonlat
        P = D.from_lonlat(merc_to_lonlat(MX.ravel(), MY.ravel()))
        return P, W, H, m0, m1, lo, hi

    def _image_layer(self, name, role, rgba, W, H, m0, m1, lo, hi, notes, extra=None):
        L = G.LineLayer(name, "", G.CRS.geographic(), [], [], notes)
        L.kind, L.generated = "raster", role
        self._layer_seq += 1
        lid = self._layer_seq
        L._payload = rgba.reshape(H, W, 4).tobytes()
        L.info = {"id": lid, "kind": "raster", "name": name, "path": "", "crs": "", "role": role, "notes": notes,
                  "width": W, "height": H, "merc_bbox": [float(m0[0]), float(m0[1]), float(m1[0]), float(m1[1])],
                  "cells": [W, H], "cell_size": [0, 0], "vertical": "",
                  "bbox": [float(lo[0]), float(lo[1]), float(hi[0]), float(hi[1])], "generated": True, **(extra or {})}
        self.layers[lid] = L
        return L.info

    NEST_TINTS = [(40, 120, 220), (230, 140, 30), (40, 170, 90), (200, 60, 160), (120, 90, 220), (30, 170, 190)]

    def _mask_layer(self, D, max_px=1400):
        P, W, H, m0, m1, lo, hi = self._merc_raster(D, max_px)
        ins = D.sdf(P) < 0
        k_of = D.grid_of(P)
        rgba = np.zeros((len(P), 4), np.uint8)
        for k in range(len(D.data)):
            sel = ins & (k_of == k)
            rgba[sel, :3] = self.NEST_TINTS[k % len(self.NEST_TINTS)]
            rgba[sel, 3] = 110
        note = ("land (inverted)" if D.invert else "water") + " inside the outlines; each nest has its own tint"
        tints = ["#%02x%02x%02x" % self.NEST_TINTS[k % len(self.NEST_TINTS)] for k in range(len(D.data))]
        return self._image_layer("meshing region", "region", rgba, W, H, m0, m1, lo, hi, [note], {"tints": tints})

    def layer_from_points(self, req):
        """Points (each its own part) or an open line drawn on the map, as a line layer; used for attractors."""
        from ..crs import merc_to_lonlat
        c = np.asarray(req["coords"], float)
        ll = merc_to_lonlat(c[:, 0], c[:, 1])
        if req.get("kind") == "points":
            parts, closed = [ll[i:i + 1] for i in range(len(ll))], [False] * len(ll)
        else:
            parts, closed = [ll], [False]
        L = G.LineLayer(req.get("name") or "drawn", "", G.CRS.geographic(), parts, closed, ["drawn on the map"])
        return self._register_layer(L, role=req.get("role", "feature"))

    def layer_from_polygon(self, req):
        """A closed line layer from a polygon drawn on the map (Web Mercator unit-square coordinates)."""
        from ..crs import merc_to_lonlat
        c = np.asarray(req["coords"], float)
        ll = merc_to_lonlat(c[:, 0], c[:, 1])
        ll = np.vstack([ll, ll[:1]])
        name = req.get("name") or "drawn outline"
        L = G.LineLayer(name, "", G.CRS.geographic(), [ll], [True], ["drawn on the map"])
        return self._register_layer(L, role=req.get("role", "domain"))

    def smooth_layer(self, req):
        """Smooth and resample the lines of a layer (in a local projection, spacing in metres).  preview: the
        result in map coordinates only; otherwise a new layer with the same role (the original is kept)."""
        from ..crs import lonlat_to_merc
        with self.lock:
            L = self.layers.get(int(req["id"]))
            if L is None or L.kind != "lines":
                return {"ok": False, "message": "Choose a line layer."}
            method = req.get("method", "spline")
            it = int(req.get("iterations") or 3)
            sp = req.get("spacing")
            sp = float(sp) if sp not in (None, "", 0) else None
            parts, closed = [], []
            allp = np.vstack([q for q in L.parts if len(q)]) if L.parts else np.zeros((0, 2))
            if not len(allp):
                return {"ok": False, "message": "The layer is empty."}
            try:                                          # a plane that suits it: outlines may be large, cross 180 degrees or go round a pole
                tm = globe.plane_of([globe.as_drawn(q) if c and len(q) > 2 else q for q, c in zip(L.parts, L.closed) if len(q)])
            except globe.TooWide as e:
                return {"ok": False, "message": str(e)}
            to_xy = lambda q: np.asarray(tm.forward(q[:, 0], q[:, 1])).reshape(-1, 2)
            from_xy = lambda xy: np.asarray(tm.inverse(xy[:, 0], xy[:, 1])).reshape(-1, 2)
            n0 = n1 = 0
            for q, c in zip(L.parts, L.closed):
                if len(q) < 2:
                    continue
                n0 += len(q)
                if c and len(q) > 2 and method == "none":      # new points along the sides as they are drawn
                    q = globe.as_drawn(q)
                r = ED.smooth_outline(q, bool(c), method, it, sp, to_xy, from_xy)
                n1 += len(r)
                parts.append(r); closed.append(bool(c))
            if req.get("preview"):
                lim = 200_000
                step = max(1, n1 // lim)
                return {"ok": True, "n_before": n0, "n_after": n1,
                        "parts": [lonlat_to_merc(r[::step, 0], r[::step, 1]).round(10).tolist() for r in parts]}
            name = L.info["name"] + " (smoothed)"
            note = f"smoothed ({ {'spline': 'cubic spline through the corners', 'chaikin': f'{it} passes of corner cutting', 'none': 'not smoothed'}[method] })" + (f", resampled every {sp:g} m" if sp else "") + f" from {L.info['name']}"
            NL = G.LineLayer(name, "", G.CRS.geographic(), parts, closed, [note])
            info = self._register_layer(NL, role=req.get("role") or L.info.get("role"))
            self._made_from([info], [int(L.info["id"])], "derived")
            return {**info, "message": f"{name}: {n0:,} points became {n1:,}"}

    # -- nodal attributes (fort.13)
    def _f13_fields(self, m):
        from .. import nodal as N
        out = {}
        for nm in N.present(m):
            a = N.attribute_info(nm, self.f13_meta)
            if a.n == 1:
                out["f13:" + nm] = f"fort.13: {a.label} ({a.units})"
            else:
                out[f"f13:{nm}:mean"] = f"fort.13: {a.label}, mean of {a.n} ({a.units})"
                out[f"f13:{nm}:max"] = f"fort.13: {a.label}, largest of {a.n} ({a.units})"
        return out

    def f13_info(self):
        from .. import nodal as N
        with self.lock:
            m = self.mesh
            names = list(N.ATTRIBUTES) + [k for k in self.f13_meta if k not in N.ATTRIBUTES]
            have = N.present(m) if m is not None else []
            out = []
            for nm in names:
                a = N.attribute_info(nm, self.f13_meta)
                row = {"name": nm, "label": a.label, "units": a.units, "n": a.n, "default": list(a.default),
                       "note": a.note, "present": nm in have, "default_set": nm in self.f13_default_set,
                       "builtin_default": list(N.ATTRIBUTES[nm].default) if nm in N.ATTRIBUTES else None}
                if m is not None and nm in have:
                    v = N.get(m, nm, self.f13_meta)
                    row.update(min=float(np.nanmin(v)), max=float(np.nanmax(v)), mean=float(np.nanmean(v)))
                out.append(row)
            return {"ok": True, "attributes": out, "tables": list(N.BUILTIN_TABLES), "has_mesh": m is not None}

    def _mesh_rings(self, req):
        """Polygons for an attribute: the closed parts of a layer, or a ring drawn on the map, in mesh coordinates."""
        rings = []
        if req.get("layer") not in (None, ""):
            L = self._line_layer(req["layer"])
            mc = mesh_crs(self.view)
            if mc is None:
                raise ValueError("The mesh has no coordinate system, so a layer cannot be laid over it.")
            for q, c in zip(L.parts, L.closed):
                if c and len(q) >= 3:                       # polygons only: an open line encloses nothing
                    rings.append(mc.from_lonlat(q[:, 0], q[:, 1]) if not self.mesh.geographic else np.asarray(q, float))
        if req.get("ring"):
            rings.append(self.view.from_merc(np.asarray(req["ring"], float)))
        if not rings:
            raise ValueError("Choose a polygon layer (one with closed rings) or draw a polygon.")
        return rings

    def f13_set(self, req):
        """Set a nodal attribute: mode 'default' (every node), 'polygon' (inside or outside polygons), 'raster'
        (values sampled from a raster layer), 'tau0' (OceanMesh2D Calc_tau0), 'landcover' (Manning's n, canopy
        or directional wind roughness from a land-cover raster and table) or 'remove'.  Undoable."""
        from .. import nodal as N
        with self.lock:
            if self.mesh is None:
                return {"ok": False, "message": "Open or make a mesh first."}
            nm = req.get("name")
            mode = req.get("mode", "default")
            t0 = time.time()
            new = self.mesh.copy()
            try:
                a = N.attribute_info(nm, self.f13_meta)
                if mode == "remove":
                    N.remove(new, nm, self.f13_meta)
                    msg = f"removed {a.label}"
                elif mode == "default":
                    val = req.get("value")
                    val = a.default if val in (None, "") else [float(x) for x in str(val).replace(",", " ").split()]
                    N.set_values(new, nm, np.tile(np.resize(np.asarray(val, float), a.n), (new.n_nodes, 1)), self.f13_meta)
                    msg = f"{a.label}: every node set to {' '.join(f'{x:g}' for x in np.resize(val, a.n))}"
                elif mode == "polygon":
                    rings = self._mesh_rings(req)
                    mask = N.nodes_in_polygons(new.xy, rings, inside=req.get("inside", True) not in (False, "false", "outside"))
                    val = [float(x) for x in str(req.get("value", "")).replace(",", " ").split()]
                    if not val:
                        return {"ok": False, "message": "Give the value to set."}
                    k = N.set_where(new, nm, mask, val, self.f13_meta)
                    msg = f"{a.label}: {k:,} nodes {'inside' if req.get('inside', True) not in (False, 'false', 'outside') else 'outside'} the polygons set to {' '.join(f'{x:g}' for x in val)}"
                elif mode == "raster":
                    mc = mesh_crs(self.view)
                    if mc is None:
                        return {"ok": False, "message": "Set the mesh's coordinate system first (Mesh is in, under the mesh layer): "
                                                        "a raster cannot be laid over the mesh without it."}
                    if req.get("layer") == "stack":
                        members = self._dem_stack(req.get("layers"))
                        if not members:
                            return {"ok": False, "message": "There are no elevation models in the stack."}
                        R = G.RasterStack("the elevation model stack", members)
                        K, v = G._stack_values(new, R, mc, None, lambda L, nd: G.grid_data(new, L, mc, nd, method="linear"))
                    else:
                        R = self.layers.get(int(req["layer"]))
                        if R is None or R.kind != "raster":
                            return {"ok": False, "message": "Choose a raster layer."}
                        K, v = G.grid_data(new, R, mc, method="linear")
                    cur = N.ensure(new, nm, meta=self.f13_meta).copy()
                    v = np.asarray(v, float)
                    finite = np.isfinite(v)
                    cur[K[finite]] = v[finite, None]
                    N.set_values(new, nm, cur, self.f13_meta)
                    msg = f"{a.label}: {int(finite.sum()):,} nodes from {R.name}"
                elif mode == "tau0":
                    ll = self.view.lonlat(new.xy) if new.geographic else None
                    v = N.calc_tau0(new, ll, float(req.get("depth") or 10.0), float(req.get("distance") or 2.0))
                    N.set_values(new, "primitive_weighting_in_continuity_equation", v, self.f13_meta)
                    nm = "primitive_weighting_in_continuity_equation"
                    u, c = np.unique(v, return_counts=True)
                    msg = "tau0 (OceanMesh2D Calc_tau0): " + ", ".join(f"{n:,} nodes {x:g}" for x, n in zip(u, c))
                elif mode == "landcover":
                    R = self.layers.get(int(req["layer"]))
                    if R is None or R.kind != "raster":
                        return {"ok": False, "message": "Choose the land-cover raster."}
                    ll = self.view.lonlat(new.xy)
                    if ll is None:
                        return {"ok": False, "message": "The mesh has no coordinate system: say which it is in first."}
                    if req.get("table_rows"):            # the table as edited in the viewer
                        T = N.table_from_rows(req["table_rows"], req.get("table_default"),
                                              name=f"{Path(str(req.get('table') or 'nlcd')).stem} (edited)")
                    else:
                        T = N.read_table(req.get("table") or "nlcd")
                    what = req.get("what") or {"mannings_n_at_sea_floor": "mannings", "surface_canopy_coefficient": "canopy",
                                               "surface_directional_effective_roughness_length": "wind"}.get(nm)
                    if what == "wind":
                        v, k = N.directional_roughness(new, ll, R, T, float(req.get("work_res") or 90.0))
                        nm = "surface_directional_effective_roughness_length"
                    elif what in ("mannings", "canopy"):
                        v, k = N.landcover_values(new, ll, R, T, what)
                        nm = "mannings_n_at_sea_floor" if what == "mannings" else "surface_canopy_coefficient"
                    else:
                        return {"ok": False, "message": "Land cover gives Manning's n, the canopy coefficient or directional wind roughness."}
                    N.set_values(new, nm, v, self.f13_meta)
                    a = N.attribute_info(nm, self.f13_meta)
                    msg = f"{a.label} from {R.name} with the {T.name} table: {k:,} of {new.n_nodes:,} nodes on the land cover"
                else:
                    return {"ok": False, "message": f"unknown mode {mode!r}"}
            except (ValueError, KeyError, OSError) as e:
                return {"ok": False, "message": str(e).strip("'\"")}
            self._push_undo()
            self.mesh = new
            for k in list(self.fields):
                if k.startswith("f13:"):
                    self.fields.pop(k)
            self.version += 1
            msg += f" ({time.time() - t0:.1f} s)"
            self.log.append(msg)
            return {"ok": True, "message": msg, "name": nm}

    def landcover_table(self, req):
        """A land-cover lookup table's rows (built-in name or a file), to show and edit in the viewer."""
        from .. import nodal as N
        which = req.get("table") or "nlcd"
        try:
            T = N.read_table(which if which in N.BUILTIN_TABLES else clean_path(which))
        except (OSError, ValueError) as e:
            return {"ok": False, "message": str(e)}
        rows, default = N.table_rows(T)
        return {"ok": True, "name": T.name, "rows": rows, "default": default, "builtin": which in N.BUILTIN_TABLES}

    def landcover_save_table(self, req):
        """Save an edited land-cover table as a text file (the form read_table reads)."""
        from .. import nodal as N
        try:
            T = N.table_from_rows(req.get("rows") or [], req.get("default"), name=Path(str(req["path"])).stem)
            p = N.write_table(clean_path(req["path"]), T, source=req.get("source"), overwrite=bool(req.get("overwrite")))
        except (OSError, ValueError, KeyError) as e:
            return {"ok": False, "message": str(e).strip("'\"")}
        msg = f"saved the land-cover table ({len(T.classes)} classes) to {p}"
        self.log.append(msg)
        return {"ok": True, "message": msg, "path": str(p)}

    def _save_nodal(self, path):
        """The mesh's nodal attributes for a project: a fort.13 beside its mesh, and their metadata (units, values per
        node, labels, defaults the user set).  {} when the mesh has none (an old file of that name is removed)."""
        from .. import nodal as N
        names = N.present(self.mesh)
        if not names:
            if path.exists():
                path.unlink()
            return {}
        defaults = {nm: self.f13_meta[nm].default for nm in names if nm in self.f13_default_set and nm in self.f13_meta}
        N.write_fort13(path, self.mesh, names, defaults=defaults, meta=self.f13_meta, overwrite=True, fmt="%.10g")
        return {"nodal": {"file": path.name, "names": names, **self._nodal_meta()}}

    def _nodal_meta(self):
        return {"meta": {nm: [a.units, a.n, list(a.default), a.label, a.note] for nm, a in self.f13_meta.items()}, "default_set": sorted(self.f13_default_set)}

    def _load_nodal(self, m, pdir):
        """Put a project's nodal attributes back on its mesh (see _save_nodal)."""
        from .. import nodal as N
        nd = m.get("nodal") if isinstance(m, dict) else None
        self.f13_meta, self.f13_default_set = {}, set()
        if not nd:
            return []
        if not nd.get("within"):                       # beside the mesh; in the copy of unsaved work they are with it
            f = pdir / nd.get("file", "")
            if not f.exists():
                return [f"nodal attributes not found: {f.name}"]
            try:
                N.read_fort13(f, self.mesh)
            except (ValueError, OSError, IndexError) as e:
                return [f"nodal attributes not read ({e})"]
        self.f13_meta = {nm: N.Attribute(u, int(n), tuple(d), lab, note) for nm, (u, n, d, lab, note) in (nd.get("meta") or {}).items()}
        self.f13_default_set = set(nd.get("default_set") or [])
        return []

    def f13_default(self, req):
        """Change an attribute's default value: used for nodes nothing else sets, for 'one value everywhere'
        and as the default written in fort.13."""
        import dataclasses
        from .. import nodal as N
        nm = req.get("name")
        try:
            a = N.attribute_info(nm, self.f13_meta)
            vals = [float(x) for x in str(req.get("value", "")).replace(",", " ").split()]
        except (KeyError, ValueError) as e:
            return {"ok": False, "message": str(e).strip("'\"")}
        if req.get("reset"):
            if nm in N.ATTRIBUTES:
                self.f13_meta.pop(nm, None)
                self.f13_default_set.discard(nm)
            a = N.attribute_info(nm, self.f13_meta)
            return {"ok": True, "default": list(a.default), "message": f"{a.label}: default back to {' '.join(f'{x:g}' for x in a.default)}"}
        if not vals or not all(np.isfinite(vals)):
            return {"ok": False, "message": "Give the default as a number (or one per value)."}
        d = tuple(float(x) for x in np.resize(np.asarray(vals, float), a.n))
        self.f13_meta[nm] = dataclasses.replace(a, default=d)
        self.f13_default_set.add(nm)
        msg = f"{a.label}: default {' '.join(f'{x:g}' for x in d)} (written to fort.13 as the default)"
        self.log.append(msg)
        return {"ok": True, "default": list(d), "message": msg}

    def f13_io(self, req):
        """Read a fort.13 onto the mesh, or write the chosen attributes to one."""
        from .. import nodal as N
        with self.lock:
            if self.mesh is None:
                return {"ok": False, "message": "Open or make a mesh first."}
            p = Path(clean_path(req["path"]))
            try:
                if req.get("op") == "read":
                    new = self.mesh.copy()
                    meta = N.read_fort13(p, new)
                    self._push_undo()
                    self.f13_meta.update({k: v for k, v in meta.items()})
                    self.mesh = new; self.version += 1
                    for k in [k for k in self.fields if k.startswith("f13")]:
                        self.fields.pop(k)             # the values shown before the read
                    msg = f"read {len(meta)} nodal attributes from {p.name}: " + ", ".join(meta)
                else:
                    names = req.get("names") or N.present(self.mesh)
                    if not names:
                        return {"ok": False, "message": "The mesh has no nodal attributes yet."}
                    defaults = {nm: self.f13_meta[nm].default for nm in names if nm in self.f13_default_set}
                    N.write_fort13(p, self.mesh, names, defaults=defaults, meta=self.f13_meta, title=req.get("title"),
                                   overwrite=bool(req.get("overwrite")))
                    msg = f"wrote {len(names)} nodal attributes to {p}"
            except (ValueError, OSError, IndexError) as e:
                return {"ok": False, "message": str(e)}
            self.log.append(msg)
            return {"ok": True, "message": msg}

    def f15_write(self, req):
        """Write a fort.15 for the mesh (OceanMesh2D Make_f15): run times, time step, tides, and the nodal
        attributes the mesh holds as the fort.13 names."""
        from .. import nodal as N
        from ..fort15 import make_f15, write_fort15
        with self.lock:
            if self.mesh is None:
                return {"ok": False, "message": "Open or make a mesh first."}
            t0 = time.time()
            try:
                ll = self.view.lonlat(self.mesh.xy) if not self.mesh.geographic else None
                if ll is None and not self.mesh.geographic:
                    return {"ok": False, "message": "Say which coordinate system the mesh is in first (tides need longitude/latitude)."}
                cons = [c for c in str(req.get("constituents") or "").replace(",", " ").split() if c]
                db = (req.get("database") or "").strip() or None
                wind = req.get("wind") or {}
                nws = int(wind.get("nws") or 0)
                wopts, extra = {}, []
                if nws in (8, 20):
                    wopts = {"storm": int(wind.get("storm") or 1), "bladj": float(wind.get("bladj") or 0.9),
                             "geofactor": int(wind.get("geofactor") if wind.get("geofactor") not in (None, "") else 1)}
                elif nws == 12:
                    iv = wind.get("interval")
                    if iv in (None, "") and wind.get("owi"):
                        iv = W.read_owi_header(clean_path(wind["owi"]))["interval"]
                    wopts = {"interval": float(iv or 0)}
                P = make_f15(self.mesh, req["start"], req["end"], float(req.get("dt") or 1.0), cons,
                             clean_path(db) if db else None,
                             attr_names=req.get("attributes", N.present(self.mesh)), lonlat=ll, title=req.get("title"),
                             nws=nws, wind=wopts, ramp_days=float(req.get("ramp_days") or 0))
                if req.get("runid"):
                    P.runid = str(req["runid"])
                f20 = None
                if RV.river_boundaries(self.mesh):                  # checked before anything is written
                    f20 = RV.flux_table(self.mesh, req["start"], req["end"], req.get("river_step"))
                    p20 = Path(clean_path(req["path"])).expanduser().with_name("fort.20")
                    if p20.exists() and not req.get("overwrite"):
                        raise ValueError(f"{p20} exists; tick overwrite to replace it")
                out = write_fort15(Path(clean_path(req["path"])), P, overwrite=bool(req.get("overwrite")))
                if f20 is not None:
                    RV.write_fort20(p20, f20, overwrite=True)
                    extra.append(f"fort.20 beside it: {len(f20['times']):,} times every {RV.duration(f20['step'])} ("
                                 + "; ".join(f20["notes"]) + "); write both again if the river boundaries or their depths change")
                if nws in (8, 20) and wind.get("track"):
                    tr = W.read_best_track(clean_path(wind["track"]))
                    s, e = self._run_times(req)
                    f22, n = W.write_fort22_track(out.with_name("fort.22"), tr, s, e, overwrite=bool(req.get("overwrite")))
                    extra.append(f"fort.22: {n} best-track times of {tr.name or 'the storm'}"
                                 + ("; prepare it with ADCIRC's aswip before running (NWS 20)" if nws == 20 else ""))
                    extra += [f"warning: {x}" for x in W.track_cover(tr, s, e)]
                elif nws == 12:
                    W.write_fort22_owi(out.with_name("fort.22"), multiplier=float(wind.get("multiplier") or 1.0),
                                       overwrite=bool(req.get("overwrite")))
                    extra.append("fort.22 for OWI winds: put the pressure and wind files next to it as fort.221 and fort.222")
            except (ValueError, KeyError, OSError) as e:
                return {"ok": False, "message": str(e).strip("'\"")}
            msg = f"wrote {out} ({time.time() - t0:.1f} s): " + "; ".join((P.notes or ["no tides"]) + extra)
            self.log.append(msg)
            return {"ok": True, "message": msg}

    @staticmethod
    def _run_times(req):
        import datetime as dt
        f = lambda v: v if isinstance(v, dt.datetime) else dt.datetime.fromisoformat(str(v))
        return f(req["start"]), f(req["end"])

    def wind_info(self, req):
        """A best track (drawn on the map, with times) or OWI file header, and whether it covers the run."""
        try:
            s, e = self._run_times(req)
            if req.get("kind") == "owi":
                h = W.read_owi_header(clean_path(req["path"]))
                probs = []
                if h["start"] > s:
                    probs.append(f"the winds start {(h['start'] - s).total_seconds() / 3600:g} hours after the run start")
                if h["end"] < e:
                    probs.append(f"the winds end {(e - h['end']).total_seconds() / 3600:g} hours before the run end")
                return {"ok": True, "kind": "owi", "start": f"{h['start']:%Y-%m-%d %H:%M}", "end": f"{h['end']:%Y-%m-%d %H:%M}",
                        "interval": h["interval"], "problems": probs,
                        "summary": f"OWI winds from {h['start']:%Y-%m-%d %H:%M} to {h['end']:%Y-%m-%d %H:%M}"
                                   + (f", every {h['interval'] / 60:g} minutes" if h["interval"] else "")}
            tr = W.read_best_track(clean_path(req["path"]))
        except (ValueError, KeyError, OSError) as exc:
            return {"ok": False, "message": str(exc).strip("'\"")}
        idx = W.clip_track(tr, s, e)
        pts = [{"lon": float(tr.lon[i]), "lat": float(tr.lat[i]), "time": f"{tr.times[i]:%Y-%m-%d %H:%M}",
                "label": f"{tr.times[i]:%d %Hh}", "vmax": None if not np.isfinite(tr.vmax_kt[i]) else float(tr.vmax_kt[i]),
                "pc": None if not np.isfinite(tr.pc_mb[i]) else float(tr.pc_mb[i]), "in_run": i in idx}
               for i in range(len(tr.times))]
        merc = lonlat_to_merc(tr.lon, tr.lat)
        for p, m in zip(pts, merc):
            p["merc"] = [float(m[0]), float(m[1])]
        probs = W.track_cover(tr, s, e)
        if self.mesh is not None and not self.mesh.geographic:
            probs.append("the mesh is not in longitude/latitude: project it before writing wind forcing")
        return {"ok": True, "kind": "track", "name": tr.name, "number": tr.number, "summary": tr.summary(),
                "points": pts, "problems": probs, "used": len(idx)}

    # -- vector data: check, fix, edit, save
    def _line_layer(self, lid):
        L = self.layers.get(int(lid))
        if L is None or L.kind != "lines" or getattr(L, "generated", None):
            raise ValueError("Choose a line layer (shoreline, outline, lines or points).")
        return L

    @staticmethod
    def _parts_in(L, bbox):
        """Indices of the parts whose extent meets a longitude/latitude box (all parts without one)."""
        if not bbox:
            return np.arange(len(L.parts))
        x0, y0, x1, y1 = map(float, bbox)
        from ..domain import part_boxes
        B = part_boxes(L)                                  # kept with the layer until its points change
        return np.flatnonzero((B[:, 2] >= x0) & (B[:, 0] <= x1) & (B[:, 3] >= y0) & (B[:, 1] <= y1))

    def _req_bbox(self, req):
        b = req.get("bbox_merc")
        if not b:
            return None
        ll = merc_to_lonlat(np.array([b[0], b[2]]), np.array([b[3], b[1]]))
        return [float(ll[0, 0]), float(ll[0, 1]), float(ll[1, 0]), float(ll[1, 1])]

    def vector_check(self, req):
        """Check a line layer for meshing at size h0 (metres): crossings, gaps, spikes, specks..."""
        from ..vectors import CHECKS, check_lines
        from ..crs import lonlat_to_merc
        with self.lock:
            try:
                L = self._line_layer(req["id"])
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            h0 = float(req.get("h0") or 1000.0)
            gap = req.get("gap")
            sel = self._parts_in(L, self._req_bbox(req))
            rep = check_lines([L.parts[k] for k in sel], [L.closed[k] for k in sel], h0=h0,
                              gap=None if gap in (None, "") else float(gap))
            iss = sorted(rep.issues, key=lambda i: (["error", "warning", "info"].index(CHECKS[i.kind][0]), i.kind))
            limit = int(req.get("limit", 20000))
            out = []
            for i in iss[:limit]:
                d = i.as_dict()
                d["part"] = int(sel[i.part])
                if d["other"] >= 0 and i.kind in ("crossing_other", "gap", "duplicate"):
                    d["other"] = int(sel[i.other])
                m = lonlat_to_merc(np.array([i.lon]), np.array([i.lat]))[0]
                d["merc"] = [float(m[0]), float(m[1])]
                out.append(d)
            counts = {k: {"n": n, "severity": CHECKS[k][0], "label": CHECKS[k][1], "fix": CHECKS[k][2]}
                      for k, n in rep.counts().items()}
            where = "the view" if req.get("bbox_merc") else "the whole layer"
            msg = f"{L.info['name']} ({where}, h0 {h0:g} m): " + rep.summary() + f" ({rep.seconds:.1f} s)"
            self.log.append(msg)
            return {"ok": True, "message": msg, "counts": counts, "issues": out, "n_issues": len(rep.issues),
                    "seconds": rep.seconds, "h0": h0}

    def vector_fix(self, req):
        """A fixed copy of a line layer (the original stays): the chosen kinds of problem repaired, optionally
        thinned to a tolerance; only the parts within the box are touched when one is given."""
        from ..vectors import fix_lines
        with self.lock:
            try:
                L = self._line_layer(req["id"])
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            h0 = float(req.get("h0") or 1000.0)
            gap = req.get("gap")
            simp = req.get("simplify")
            sel = self._parts_in(L, self._req_bbox(req))
            fp, fc, done = fix_lines([L.parts[k] for k in sel], [L.closed[k] for k in sel], h0=h0, kinds=req.get("kinds"),
                                     gap=None if gap in (None, "") else float(gap),
                                     simplify=None if simp in (None, "", 0) else float(simp))
            rest = np.setdiff1d(np.arange(len(L.parts)), sel)
            parts = [L.parts[k] for k in rest] + fp
            closed = [L.closed[k] for k in rest] + fc
            what = ", ".join(f"{n:,} {k.replace('_', ' ')}" for k, n in done.items()) or "nothing needed fixing"
            name = L.info["name"] + " (fixed)"
            NL = G.LineLayer(name, "", L.crs, parts, closed, [f"fixed copy of {L.info['name']} at h0 {h0:g} m: {what}"])
            info = self._register_layer(NL, role=req.get("role") or L.info.get("role"))
            self._made_from([info], [int(L.info["id"])], "derived")
            msg = f"{name}: {what}"
            self.log.append(msg)
            return {**info, "message": msg, "done": done}

    def vector_parts(self, req):
        """The points of a line layer within a map box (in map coordinates), for editing: each part is cut to
        the runs of points inside the box (plus one point either side), with the index of each run's start."""
        from ..crs import lonlat_to_merc
        with self.lock:
            try:
                L = self._line_layer(req["id"])
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            box = self._req_bbox(req)
            limit = int(req.get("limit", 30000))
            sel = self._parts_in(L, box)
            out, n = [], 0
            if box:
                x0, y0, x1, y1 = box
                dx, dy = (x1 - x0) * 0.1, (y1 - y0) * 0.1
                x0, x1, y0, y1 = x0 - dx, x1 + dx, y0 - dy, y1 + dy
            chosen = L.__dict__.get("_selection") or {}
            for k in sel:
                q = np.asarray(L.parts[k], float)
                if box:
                    inside = (q[:, 0] >= x0) & (q[:, 0] <= x1) & (q[:, 1] >= y0) & (q[:, 1] <= y1)
                    if not inside.any():
                        continue
                    grow = inside.copy(); grow[1:] |= inside[:-1]; grow[:-1] |= inside[1:]
                    edges = np.flatnonzero(np.diff(np.r_[0, grow.astype(np.int8), 0]))
                    runs = list(zip(edges[::2], edges[1::2]))
                else:
                    runs = [(0, len(q))]
                for a, b in runs:
                    n += b - a
                    if n > limit:
                        return {"ok": True, "too_many": int(n), "parts": []}
                    m = lonlat_to_merc(q[a:b, 0], q[a:b, 1])
                    out.append({"part": int(k), "start": int(a), "closed": bool(L.closed[k]) and a == 0 and b == len(q),
                                "ring": bool(L.closed[k]), "n": int(len(q)),
                                "sel": [int(i - a) for i in chosen.get(int(k), ()) if a <= i < b],
                                "xy": m.round(12).ravel().tolist()})
            return {"ok": True, "parts": out, "n": int(n), "selected": self._n_selected(L)}

    # -- editing a line layer's points: every edit replaces some parts by pieces; undo restores those parts only
    @staticmethod
    def _replace_parts(L, repl):
        """repl: {part index: [(points, closed), ...]} (an empty list deletes the part).  Returns the undo record."""
        K = sorted(repl)
        rec_of = L.rec_of
        old = [(L.parts[k], L.closed[k], rec_of[k] if rec_of is not None else None) for k in K]
        parts, closed, recs, npieces = [], [], [] if rec_of is not None else None, []
        last = 0
        for k in K:
            parts += L.parts[last:k]; closed += L.closed[last:k]
            if recs is not None:
                recs += rec_of[last:k]
            pieces = repl[k]
            npieces.append(len(pieces))
            for q, c in pieces:
                parts.append(q); closed.append(bool(c))
                if recs is not None:
                    recs.append(rec_of[k])
            last = k + 1
        parts += L.parts[last:]; closed += L.closed[last:]
        if recs is not None:
            recs += rec_of[last:]
        L.parts, L.closed, L.rec_of = parts, closed, recs
        return (K, old, npieces)

    @staticmethod
    def _undo_parts(L, rec):
        K, old, npieces = rec
        parts, closed, recs = [], [], [] if L.rec_of is not None else None
        pos, shift = 0, 0
        for k, (q, c, r), n in zip(K, old, npieces):
            new_k = k + shift                       # where the pieces of part k start now
            parts += L.parts[pos:new_k]; closed += L.closed[pos:new_k]
            if recs is not None:
                recs += L.rec_of[pos:new_k]
            parts.append(q); closed.append(c)
            if recs is not None:
                recs.append(r)
            pos = new_k + n
            shift += n - 1
        parts += L.parts[pos:]; closed += L.closed[pos:]
        if recs is not None:
            recs += L.rec_of[pos:]
        L.parts, L.closed, L.rec_of = parts, closed, recs

    @staticmethod
    def _open_runs(q, keep, ring):
        """The runs of kept points of a part (at least two points each); a ring with points removed is opened,
        starting after a removed run."""
        n = len(q)
        if keep.all():
            return None
        if ring:
            first_gone = int(np.flatnonzero(~keep)[0])
            order = np.roll(np.arange(n), -(first_gone + 1))
            q, keep = q[order], keep[order]
        runs = []
        edges = np.flatnonzero(np.diff(np.r_[0, keep.astype(np.int8), 0]))
        for a, b in zip(edges[::2], edges[1::2]):
            if b - a >= 2:
                runs.append((q[a:b].copy(), False))
        return runs

    @staticmethod
    def _repeats(L, k):
        """Whether part k is a ring stored with its first point repeated at the end."""
        q = L.parts[k]
        return bool(L.closed[k]) and len(q) > 1 and np.array_equal(q[0], q[-1])

    def _n_selected(self, L):
        """Selected points (the two copies of a ring's repeated point count once)."""
        return int(sum(len(v) - (1 if self._repeats(L, k) and v[0] == 0 and v[-1] == len(L.parts[k]) - 1 else 0)
                       for k, v in (L.__dict__.get("_selection") or {}).items()))

    def vector_select(self, req):
        """Select points of a line layer to move together: every point in a polygon (map coordinates), over the whole
        layer, or one point (part, index); mode 'new', 'add' or 'remove'; clear=true empties the selection."""
        with self.lock:
            try:
                L = self._line_layer(req["id"])
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            cur = {} if req.get("clear") or req.get("mode", "new") == "new" else dict(L.__dict__.get("_selection") or {})
            found = {}
            if not req.get("clear"):
                if "part" in req:
                    k, i = int(req["part"]), int(req["index"])
                    if not 0 <= k < len(L.parts) or not 0 <= i < len(L.parts[k]):
                        return {"ok": False, "message": "No such point."}
                    found[k] = np.array([i])
                else:
                    poly = np.asarray(req.get("polygon") or [], float)
                    if len(poly) < 3:
                        return {"ok": False, "message": "Drag a box round the points first."}
                    pl = merc_to_lonlat(poly[:, 0], poly[:, 1])
                    for k in self._parts_in(L, [*pl.min(0).tolist(), *pl.max(0).tolist()]):
                        i = np.flatnonzero(points_in_polygon(np.asarray(L.parts[k], float), pl))
                        if len(i):
                            found[int(k)] = i
            for k, i in found.items():
                n = len(L.parts[k])
                if self._repeats(L, k) and (i[0] == 0 or i[-1] == n - 1):       # both copies of a ring's first point
                    i = np.union1d(i, [0, n - 1])
                old = cur.get(k, np.zeros(0, np.int64))
                new = np.setdiff1d(old, i) if req.get("mode") == "remove" else np.union1d(old, i).astype(np.int64)
                if len(new):
                    cur[k] = new
                else:
                    cur.pop(k, None)
            L._selection = cur
            return {"ok": True, "selected": self._n_selected(L), "lines": len(cur)}

    def vector_edit(self, req):
        """Edit the points of a line layer, or undo the last edit (up to 100):
        move / insert / delete one point; delete_part; delete_range (the points between two points of a part:
        an open line is split in two, a ring is opened, by default the shorter way round, way='long' the other);
        delete_area (every point inside a polygon given in map coordinates, over the whole layer: lines split and
        rings opened where points go); move_selection (the selected points by dx, dy in map coordinates) and
        delete_selection (their neighbours are joined); extend (a point beyond an open line's 'first' or 'last' end).
        Pieces of fewer than two points are dropped; each piece keeps its part's
        attributes.  For a closed ring stored with its first point repeated at the end, both copies move together."""
        with self.lock:
            try:
                L = self._line_layer(req["id"])
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            op = req.get("op")
            hist = L.__dict__.setdefault("_edits", [])
            note, crosses, chosen = "", None, L.__dict__.get("_selection") or {}
            if op in ("move_selection", "delete_selection") and not chosen:
                return {"ok": False, "message": "No points are selected: drag a box round them first."}
            if op == "move_selection":
                d = np.array([float(req.get("dx") or 0), float(req.get("dy") or 0)])
                repl = {}
                for k, i in chosen.items():
                    q = np.asarray(L.parts[k], float).copy()
                    m = lonlat_to_merc(q[i, 0], q[i, 1]) + d
                    if not np.isfinite(m).all() or (m[:, 1] < 0).any() or (m[:, 1] > 1).any():
                        return {"ok": False, "message": "That would move points off the map."}
                    q[i] = merc_to_lonlat(m[:, 0], m[:, 1])
                    repl[k] = [(q, bool(L.closed[k]))]
                hist.append(self._replace_parts(L, repl))
                n = self._n_selected(L)
                note = f"moved {n:,} point{'s' if n != 1 else ''} on {len(chosen):,} line{'s' if len(chosen) != 1 else ''}"
                L.__dict__.pop("_part_boxes", None)
                touched = np.vstack([q for p in repl.values() for q, _ in p])
                box = [*touched.min(0)[:2].tolist(), *touched.max(0)[:2].tolist()]
                from ..vectors import crossings_of_moved
                X = crossings_of_moved(L.parts, L.closed, chosen, self._parts_in(L, box))
                crosses = lonlat_to_merc(X[:, 0], X[:, 1]).round(12).tolist() if len(X) else []
                if crosses:
                    note += f"; lines now cross at {len(crosses):,} place{'s' if len(crosses) != 1 else ''}, marked in red"
            elif op == "delete_selection":
                repl, n = {}, self._n_selected(L)
                for k, i in chosen.items():
                    ring, rep = bool(L.closed[k]), self._repeats(L, k)
                    keep = np.ones(len(L.parts[k]), bool)
                    keep[i] = False
                    q = np.asarray(L.parts[k], float)[keep]
                    if rep and not keep[0] and len(q):
                        q = np.vstack([q, q[:1]])
                    repl[k] = [(q, ring)] if len(q) >= (4 if rep else 3 if ring else 2) else []
                hist.append(self._replace_parts(L, repl))
                gone = sum(not p for p in repl.values())
                note = f"deleted {n:,} point{'s' if n != 1 else ''}" + (f"; {gone:,} line{'s' if gone != 1 else ''} left with too few points went too" if gone else "")
            elif op == "undo":
                if not hist:
                    return {"ok": False, "message": "No point edit to undo on this layer."}
                self._undo_parts(L, hist.pop())
            elif op == "delete_area":
                poly = np.asarray(req.get("polygon") or [], float)
                if len(poly) < 3:
                    return {"ok": False, "message": "Draw an area first."}
                pl = merc_to_lonlat(poly[:, 0], poly[:, 1])
                box = [float(pl[:, 0].min()), float(pl[:, 1].min()), float(pl[:, 0].max()), float(pl[:, 1].max())]
                repl, n_gone = {}, 0
                for k in self._parts_in(L, box):
                    q = np.asarray(L.parts[k], float)
                    ins = points_in_polygon(q, pl)
                    if not ins.any():
                        continue
                    ring = bool(L.closed[k])
                    if ring and len(q) > 1 and np.array_equal(q[0], q[-1]):
                        q, ins = q[:-1], ins[:-1]
                    n_gone += int(ins.sum())
                    repl[int(k)] = self._open_runs(q, ~ins, ring) or []
                if not repl:
                    return {"ok": False, "message": "No point of this layer lies in the drawn area."}
                hist.append(self._replace_parts(L, repl))
                note = f"deleted {n_gone:,} points in the area ({len(repl):,} parts changed)"
            else:
                k, i = int(req["part"]), int(req.get("index", 0))
                if not 0 <= k < len(L.parts):
                    return {"ok": False, "message": "No such part."}
                q = np.asarray(L.parts[k], float).copy()
                ring = bool(L.closed[k])
                rep = len(q) > 1 and ring and np.array_equal(q[0], q[-1])
                if op in ("move", "insert", "extend"):
                    ll = merc_to_lonlat(np.array([req["x"]]), np.array([req["y"]]))[0]
                if op == "move":
                    q[i] = ll
                    if rep and i in (0, len(q) - 1):
                        q[0] = q[-1] = ll
                    pieces = [(q, ring)]
                elif op == "insert":                 # after point i
                    pieces = [(np.insert(q, i + 1, ll, axis=0), ring)]
                elif op == "extend":                 # a new end point
                    if ring:
                        return {"ok": False, "message": "A ring has no end to extend; click on its line to add a point."}
                    pieces = [(np.vstack([ll, q]) if req.get("end") == "first" else np.vstack([q, ll]), False)]
                elif op == "delete":
                    if len(q) <= (4 if rep else 3 if ring else 2):      # a ring keeps three points, a line two
                        return {"ok": False, "message": "That would leave too few points; delete the part instead."}
                    q = np.delete(q, i, axis=0)
                    if rep and i in (0, len(q)):
                        q[-1] = q[0]
                    pieces = [(q, ring)]
                elif op == "delete_part":
                    pieces = []
                elif op == "replace":                # the part by these open lines (longitude/latitude)
                    pieces = [(np.asarray(p, float)[:, :2], False) for p in req.get("pieces") or [] if len(p) > 1]
                elif op == "outline":                # a drawn outline given a new shape (a ring in map coordinates)
                    c = np.asarray(req.get("coords") or [], float).reshape(-1, 2)
                    if len(c) < 3 or not np.isfinite(c).all():
                        return {"ok": False, "message": "An outline needs at least three corners."}
                    ll = merc_to_lonlat(c[:, 0], c[:, 1])
                    pieces = [(np.vstack([ll, ll[:1]]), True)]
                elif op == "delete_range":
                    j = int(req["index2"])
                    if rep:
                        q = q[:-1]
                    n = len(q)
                    i, j = i % n, j % n
                    if i == j:
                        return {"ok": False, "message": "Click two different points of the same line."}
                    keep = np.ones(n, bool)
                    if ring:
                        fwd = (j - i) % n - 1                 # points strictly between i and j going forward
                        back = (i - j) % n - 1
                        go_fwd = (fwd <= back) != (req.get("way") == "long")
                        a, b = (i, j) if go_fwd else (j, i)
                        idx = (a + 1 + np.arange((b - a) % n - 1)) % n
                    else:
                        a, b = min(i, j), max(i, j)
                        idx = np.arange(a + 1, b)
                    if not len(idx):
                        return {"ok": False, "message": "There are no points between those two."}
                    keep[idx] = False
                    if ring:                              # the ring becomes one line from b round to a
                        order = (b + np.arange(n - len(idx))) % n
                        pieces = [(q[order], False)] if len(order) >= 2 else []
                    else:
                        pieces = self._open_runs(q, keep, False)
                        # the two clicked points stay as the ends of the two pieces (a run of one point is dropped)
                    note = f"deleted {len(idx):,} points"
                else:
                    return {"ok": False, "message": f"unknown edit {op!r}"}
                hist.append(self._replace_parts(L, {k: pieces}))
            ids = L.__dict__.setdefault("_edit_ids", [])
            if op == "undo":
                if ids:
                    ids.pop()
            else:
                L._edit_seq = L.__dict__.get("_edit_seq", 0) + 1
                ids.append(L._edit_seq)
            if len(ids) > 100:
                L._edit_base = ids[-101]                   # the state the oldest undo still leads back to
            del hist[:-100], ids[:-100]
            L.info["geom"] = ids[-1] if ids else L.__dict__.get("_edit_base", 0)
            if op != "move_selection":
                L._selection = {}                          # indexes change with every other edit
            feeds = self._layer_feeds(L)
            self._pack_lines(L, L.info)
            if (op == "outline" or req.get("outline")) and not L.info.get("path") and not getattr(L, "edited", False):
                for key in ("_vcheck", "_part_boxes"):     # drawn here and shaped again: still just a drawn outline
                    L.__dict__.pop(key, None)
                return {"ok": True, "info": L.info, "undo": len(hist), "message": note, "stale": sorted(feeds), "selected": 0, "crossings": None}
            L.edited = True
            L.saved_edits = False
            if "(edited)" not in L.info["name"]:
                L.info["name"] += " (edited)"
            L.info["edited"] = True
            for key in ("_vcheck", "_part_boxes"):         # part extents change with the points
                L.__dict__.pop(key, None)
            return {"ok": True, "info": L.info, "undo": len(hist), "message": note, "stale": sorted(feeds),
                    "selected": self._n_selected(L), "crossings": crosses}

    def _layer_feeds(self, L):
        """Which built steps used a layer: 'domain' (an outline, shoreline, channel or elevation model of a nest in
        the last domain build) and/or 'constraints' (a constraint line of a nest)."""
        out = set()
        D = self.build.get("domain")
        if D is not None:
            for d in D.data:
                if any(x is L for x in list(d.nest.shorelines) + list(d.nest.dems) + list(d.nest.channels) + [w[0] for w in d.nest.weirs]):
                    out.add("domain")
                if any(x is L for x in d.nest.constraints):
                    out.add("constraints")
        lid = next((i for i, M in self.layers.items() if M is L), None)
        if any(str(n.get("outline")) == str(lid) for n in self.build.get("nests") or []):
            out.add("domain")
        return out

    SIDE_FILES = (".shp", ".shx", ".dbf", ".prj", ".cpg", ".sbn", ".sbx", ".qix", ".shp.xml")

    @staticmethod
    def _prj_text(L, source):
        """The coordinate system definition to write a layer back in its own coordinates: the original .prj, else
        one from pyproj (optional); None when neither exists (the file is then written in longitude/latitude)."""
        crs = L.crs
        if crs is None or crs.kind == "geographic":
            return None
        if source is not None:
            prj = Path(source).with_suffix(".prj")
            if prj.exists():
                return prj.read_text(errors="replace")
        try:
            import pyproj
            c = getattr(crs, "_proj", None) or (pyproj.CRS.from_epsg(crs.epsg) if crs.epsg else None)
            return pyproj.CRS(c).to_wkt("WKT1_ESRI") if c is not None else None
        except Exception:
            return None

    def vector_save(self, req):
        """Write a line layer to a shapefile or GeoJSON file, rings as polygons and open lines as lines (in a second
        file named ..._lines when the layer has both), each feature with its attributes.
        mode 'beside' (Save): next to the original as <name>_edited (then the layer reads from that file, and later
        Saves write there); 'over': over the original after copying it once to <name>.original.*; 'as' (default):
        to req['path'].  The file is in the layer's own coordinate system (the original .prj, or pyproj's
        definition), else in longitude/latitude, which the message says."""
        with self.lock:
            try:
                L = self._line_layer(req["id"])
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            mode = req.get("mode") or "as"
            src = L.info.get("edited_from") or L.info.get("path") or L.path or ""
            src = Path(src) if src else None
            over = bool(req.get("overwrite"))
            note = ""
            if mode in ("beside", "over"):
                if src is None:
                    return {"ok": False, "message": "This layer has no file of its own: use Save as."}
                ext = src.suffix.lower() if src.suffix.lower() in (".shp", ".geojson", ".json") else ".shp"
                if mode == "beside":
                    target = getattr(L, "save_target", None)
                    if target is None and re.search(r"_edited\d*$", src.stem):
                        target = src.with_suffix(ext)       # already an edited copy (a reopened project): save there
                    if target is None:
                        stem = src.stem
                        k = 1
                        while True:
                            cand = src.with_name(f"{stem}_edited{'' if k == 1 else k}{ext}")
                            if not cand.exists() and not cand.with_name(cand.stem + "_lines" + ext).exists():
                                break
                            k += 1
                        target = cand
                    p, over = Path(target), True
                else:
                    p, over = src.with_suffix(ext), True
                    backup = [f for f in (src.with_suffix(x) for x in self.SIDE_FILES if not x.startswith(".shp.")) if f.exists()]
                    if not any(f.with_name(src.stem + ".original" + f.suffix).exists() for f in backup):
                        for f in backup:
                            shutil.copy2(f, f.with_name(src.stem + ".original" + f.suffix))
                        note = f"; the original was copied once to {src.stem}.original{src.suffix}"
            else:
                if not req.get("path"):
                    return {"ok": False, "message": "Choose a file to save to."}
                p = Path(clean_path(req["path"]))
            prj = self._prj_text(L, src)
            crs = L.crs if prj else None
            recs, rec_of = L.records, L.rec_of
            def feats(want_ring):
                out, by_rec = [], {}
                for k, (q, c) in enumerate(zip(L.parts, L.closed)):
                    ring = bool(c) and len(q) >= 3
                    if ring != want_ring or len(q) < (3 if ring else 2):
                        continue
                    q = np.asarray(q, float)
                    if ring and len(q) > 1 and np.array_equal(q[0], q[-1]):
                        q = q[:-1]
                    if recs is not None and rec_of is not None:
                        r = rec_of[k]
                        if r in by_rec:                  # parts of one feature stay one feature (rings and holes)
                            out[by_rec[r]][0].append(q)
                        else:
                            by_rec[r] = len(out)
                            out.append(([q], dict(recs[r])))
                    else:
                        out.append(([q], {"part": k + 1}))
                return out
            rings, lines = feats(True), feats(False)
            written = []
            try:
                if rings:
                    written.append(G.write_features(p, rings, polygons=True, overwrite=over, crs=crs, prj=prj, fields=L.fields))
                if lines:
                    lp = p if not rings else p.with_name(p.stem + "_lines" + (p.suffix or ".shp"))
                    written.append(G.write_features(lp, lines, polygons=False, overwrite=over, crs=crs, prj=prj, fields=L.fields))
            except FileExistsError as e:
                return {"ok": False, "message": str(e)}
            if not written:
                return {"ok": False, "message": "The layer has nothing to save."}
            where = "in " + L.crs.label if prj else "in longitude/latitude (WGS84)" + (
                " because its coordinate system could not be written (install pyproj to keep it)" if L.crs is not None and L.crs.kind != "geographic" else "")
            if mode in ("beside", "over"):
                L.save_target = Path(written[0])
                if src is not None:
                    L.info["edited_from"] = str(src)
                L.path = L.info["path"] = str(written[0])
                L.edited, L.saved_edits = False, True
                L.info["name"] = L.name = L.info["name"].replace(" (edited)", "")
                L.info["edited"] = False
            msg = f"Saved {L.info['name']} to " + " and ".join(map(str, written)) + f", {where}" + note
            self.log.append(msg)
            return {"ok": True, "message": msg, "files": [str(w) for w in written], "info": L.info}

    @staticmethod
    def parse_levels(text):
        """'0, -50, -200' or 'from:to:step' (e.g. '-1000:0:100'), elevations in metres (positive up)."""
        out = []
        for tok in str(text).replace(";", ",").split(","):
            tok = tok.strip()
            if not tok:
                continue
            if ":" in tok:
                a, b, *c = [float(v) for v in tok.split(":")]
                st = abs(c[0]) if c and c[0] else max(abs(b - a) / 10, 1e-9)
                lo, hi = min(a, b), max(a, b)
                out += list(np.arange(lo, hi + st * 0.5, st))
            else:
                out.append(float(tok))
        return sorted(set(round(v, 6) for v in out))

    def contour_layer(self, req):
        """Isocontours of an elevation model at the given levels, as a line layer (longitude/latitude), with
        points along them for level labels.  The model is read at up to `max_px` cells across."""
        from ..contour import contour_segments, link_segments
        from ..crs import lonlat_to_merc
        with self.lock:
            R = self.layers.get(int(req["id"]))
            if R is None or R.kind != "raster" or getattr(R, "generated", None):
                return {"ok": False, "message": "Choose an elevation model."}
            try:
                levels = self.parse_levels(req.get("levels", "0"))
            except ValueError:
                return {"ok": False, "message": "Levels: numbers separated by commas, or from:to:step (e.g. -1000:0:100)."}
            if not levels:
                return {"ok": False, "message": "Give at least one level."}
            if len(levels) > 200:
                return {"ok": False, "message": f"{len(levels)} levels is too many (200 at most)."}
            t0 = time.time()
            mp = int(req.get("max_px") or 3000)
            r0, r1, c0, c1 = 0, R.height, 0, R.width
            bb = req.get("bbox")                       # lon/lat of the area in view: used for large grids
            where = ""
            if bb and R.width * R.height > CONTOUR_WINDOW_CELLS:
                lo = np.linspace(bb[0], bb[2], 9); la = np.linspace(bb[1], bb[3], 9)
                LO, LA = np.meshgrid(lo, la)
                xy = R.crs.from_lonlat(LO.ravel(), LA.ravel())
                cc, rr = R.colrow(xy[:, 0], xy[:, 1])
                c0, c1 = max(0, int(np.floor(cc.min())) - 1), min(R.width, int(np.ceil(cc.max())) + 2)
                r0, r1 = max(0, int(np.floor(rr.min())) - 1), min(R.height, int(np.ceil(rr.max())) + 2)
                if c1 - c0 < 2 or r1 - r0 < 2:
                    return {"ok": False, "message": f"{R.name} does not cover the area in view."}
                where = " in the area in view"
            step = max(1, int(math.ceil(max(r1 - r0, c1 - c0) / mp)))
            Z = R.read(r0, r1, c0, c1, step).astype(float)
            parts, closed, labels, lv_of = [], [], [], []
            for lv in levels:
                CANCEL.check()
                segs = contour_segments(Z, lv)
                for line in link_segments(segs):
                    if len(line) < 3:
                        continue
                    col = c0 + line[:, 0] * step
                    row = r0 + line[:, 1] * step
                    ll = R.crs.to_lonlat(R.x0 + col * R.dx, R.y0 + row * R.dy)
                    parts.append(ll); lv_of.append(lv)
                    closed.append(bool(np.allclose(ll[0], ll[-1])))
            if not parts:
                return {"ok": False, "message": f"No contour at {', '.join(f'{v:g}' for v in levels)} m in {R.name} (elevations {np.nanmin(Z):,.1f} to {np.nanmax(Z):,.1f} m)."}
            # label points: about one every 60 vertices along each line, at most 4000
            every = max(60, int(sum(len(q) for q in parts) / 4000))
            for q, lv in zip(parts, lv_of):
                for k in range(len(q) // 2 if len(q) < every else every // 2, len(q) - 1, every):
                    m = lonlat_to_merc(q[k:k + 2, 0], q[k:k + 2, 1])
                    labels.append([float(m[0, 0]), float(m[0, 1]), float(m[1, 0] - m[0, 0]), float(m[1, 1] - m[0, 1]), lv])
            txt = ", ".join(f"{v:g}" for v in levels[:12]) + ("..." if len(levels) > 12 else "")
            name = req.get("name") or f"contours {txt} m"
            L = G.LineLayer(name, "", G.CRS.geographic(), parts, closed,
                            [f"isocontours of {R.name} at {txt} m (elevation, positive up){where}, read every {step} cell{'s' if step > 1 else ''}"])
            L.contour_labels = labels
            info = self._register_layer(L, role="contour")
            self._made_from([info], [int(R.info["id"])], "contours")
            info["contour_labels"] = labels
            info["levels"] = levels
            L.info["levels"] = levels
            info["message"] = f"{name}: {len(parts):,} lines, {sum(len(q) for q in parts):,} points ({time.time() - t0:.1f} s)"
            return info

    def build_invert(self):
        with self.lock:
            D = self.build.get("domain")
            if D is None:
                return {"ok": False, "message": "Build the domain first."}
            nests = [d.nest for d in D.data]
            D2 = globe.make_domain(nests, invert=not D.invert, need_dem=any(n.size and n.size.needs_dem() for n in nests))
            self.build.update(domain=D2, efx=None, invert=D2.invert)
            self._drop_generated(("region", "edgefx", "prepared"))
            return {"ok": True, "invert": D2.invert, "area_km2": float(D2.area() / 1e6),
                    "layers": [self._prepared_layer(D2), self._mask_layer(D2)]}

    def build_estimate(self, req):
        """How many nodes the current design will have, without building it at full resolution."""
        with self.lock:
            try:
                nests = self._nests_from(req.get("nests") or [], req)
                r = EF.quick_estimate(nests, invert=bool(req.get("invert", False)))
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            names = [n.name for n in nests if n.enabled]
            how = "on its own grid" if r["exact"] else f"on a grid {r['factors'][0]:.1f} times as coarse"
            msg = (f"about {r['nodes']:,} nodes, give or take {100 * r['off']:.0f}% ({how}, {r['seconds']:.1f} s); every h0 halved: about "
                   f"{r['half']:,}; doubled: about {r['double']:,}")
            self.log.append("estimate: " + msg)
            return {"ok": True, **r, "names": names, "message": msg}

    def transition(self, req):
        """A preview of how sizes pass from nest k (0: the outer one; only nests in use count) to the nests around it: the
        blending region, contours of size, and size against distance along a line across its edge (through `at`, a place
        on the map, or where they change most).  Needs no build; the first call for some settings takes the longest."""
        from ..transitions import TransitionPreview
        with self.lock:
            if self.job and self.job.get("running"):
                return {"ok": False, "message": "Wait until the mesh is generated."}
            t0 = time.time()
            specs = [s for s in req.get("nests") or [] if s.get("enabled", True)]
            chk = self.size_check(req)
            errs = [f"nest {k + 1}: {i['message']}" for k, n in enumerate(chk["nests"]) for i in n["issues"] if i["level"] == "error"]
            if errs:
                return {"ok": False, "message": "Size settings to fix first: " + "; ".join(errs)}
            what = {k: req.get(k) for k in ("features", "channels", "weirs", "invert")}
            what["nests"] = [{k: v for k, v in s.items() if k not in ("name", "transition", "constraints")} for s in specs]
            stamp = sorted((i, id(L), L.info.get("geom") or 0) for i, L in self.layers.items() if not getattr(L, "generated", None))
            sig = json.dumps([what, stamp], sort_keys=True, default=str)
            trs = [s.get("transition") or None for s in specs]
            try:
                c = getattr(self, "_transition", None)
                if c is None or c[0] != sig:
                    self._transition = None
                    c = self._transition = (sig, TransitionPreview(self._nests_from(specs, req), invert=bool(req.get("invert"))))
                k = int(req.get("k", 1))
                V = c[1].pair(k, trs)
                D = V.domain
                at = req.get("at")
                ln = V.line(None if not at else D.from_lonlat(merc_to_lonlat(np.array([at[0]]), np.array([at[1]])))[0])
                levels, edge, zone = V.map_lines()
            except ValueError as e:
                return {"ok": False, "message": str(e)}

            def merc(P, most=600):
                P = np.asarray(P, float)
                if len(P) > most:
                    P = P[np.unique(np.linspace(0, len(P) - 1, most).astype(int))]
                ll = D.to_lonlat(P)
                if isinstance(D.proj, globe.Stereographic):       # together, also across 180 degrees
                    ll[:, 0] = D.proj.lon0 + (ll[:, 0] - D.proj.lon0 + 180) % 360 - 180
                return lonlat_to_merc(ll[:, 0], ll[:, 1]).round(12).tolist()
            G = V.G
            shade = None
            if zone.any():
                i, j = np.nonzero(zone)
                c0 = np.array([[G.x0 + (j.min() - 1) * G.dx, G.y0 + (i.min() - 1) * G.dx], [G.x0 + (j.max() + 1) * G.dx, G.y0 + (i.max() + 1) * G.dx]])
                m = np.array(merc([[x, y] for x in c0[:, 0] for y in c0[:, 1]]))
                a, b = m.min(axis=0), m.max(axis=0)
                W, H = (max(2, int(round(320 * v / max(b - a)))) for v in b - a)
                MX, MY = np.meshgrid(a[0] + (np.arange(W) + 0.5) / W * (b[0] - a[0]), a[1] + (np.arange(H) + 0.5) / H * (b[1] - a[1]))
                P = D.from_lonlat(merc_to_lonlat(MX.ravel(), MY.ravel()))
                fx, fy = (np.rint(v).astype(int) for v in G.fractional(P))
                ok = (fx >= 0) & (fy >= 0) & (fx < G.nx) & (fy < G.ny)
                z = np.zeros(len(P), bool)
                z[ok] = zone[fy[ok], fx[ok]] & (D.sdf(P[ok]) < 0)
                shade = {"w": W, "h": H, "box": [*a.tolist(), *b.tolist()], "bits": base64.b64encode(np.packbits(z).tobytes()).decode()}
            msg = None
            if V.flagged:
                need = ln["reach"] * V.rate / V.allowed
                msg = (f"Sizes grow faster here ({V.rate:.2g}) than nest {V.parent + 1}'s gradation ({V.allowed:g}). At that gradation "
                       f"the sizes need about {EF._m(float('%.2g' % need))} to grow.")
            return {"ok": True, "k": k, "parent": V.parent, "allowed": V.allowed, "rate": V.rate, "flag": msg, "shade": shade,
                    "levels": [{"h": lv, "lines": [merc(q) for q in sorted(qs, key=len)[-40:]]} for lv, qs in levels],
                    "edge": [merc(q) for q in sorted(edge, key=len)[-40:]], "outline": [merc(q, 2000) for q in V.nest.outline],
                    "line": {"s": ln["s"].round(2).tolist(), "h": ln["h"].round(3).tolist(), "before": ln["before"].round(3).tolist(),
                             "reach": ln["reach"], "steepest": ln["steepest"], "at": ln["steepest_at"], "at_h": ln["steepest_h"],
                             "ends": merc(ln["points"][[0, -1]]), "edge": merc(ln["edge"][None])[0], "mark": merc(ln["points"][[int(np.argmin(np.abs(ln["s"] - ln["steepest_at"])))]])[0]},
                    "seconds": time.time() - t0}

    def size_check(self, req):
        """The size settings of every nest checked against each other, as they are typed (no state lock: it reads
        only the layers' geometry).  Returns per nest: h0, the range of sizes allowed and the issues."""
        specs = [s for s in (req.get("nests") or []) if s.get("enabled", True)]
        feats = req.get("features") or []
        out = []
        rings = []
        for s in specs:
            L = self.layers.get(int(s["outline"])) if str(s.get("outline")).lstrip("-").isdigit() else None   # "extent": no outline layer
            rings.append([np.asarray(p, float) for p, c in zip(L.parts, L.closed) if c and len(p) >= 3] if L is not None and L.kind == "lines" else [])
        homes = []                      # the nests each attractor lies in (the outer nest when none holds it)
        for f in feats:
            L = self.layers.get(int(f.get("id", -1)))
            if L is None or L.kind != "lines" or not L.parts:
                homes.append([0]); continue
            pt = np.asarray(L.parts[0], float)[:1, :2]
            inside = [k for k, r in enumerate(rings) if r and ED.inpoly(pt, ED.ring_edges(r))[0]]
            homes.append(inside or [0])
        for k, s in enumerate(specs):
            try:
                o = size_options(s.get("size") or {})
            except (ValueError, TypeError) as exc:
                out.append({"h0": s.get("h0"), "range": None, "issues": [{"level": "error", "field": "form", "message": f"cannot read a value: {exc}"}]})
                continue
            h0 = float(o.h0 or s.get("h0") or 0) or 1.0
            o.lines = [(None, f.get("h"), f.get("rate"), f.get("max")) for f, hm in zip(feats, homes) if k in hm]
            issues = EF.check_options(h0, o, getattr(o, "both_shore", False))
            lo, hi = EF.size_range(h0, o)
            if k == 0 and s.get("globe") and not math.isfinite(hi):
                hi = 5 * h0                          # what globe.largest_size uses
            out.append({"h0": h0, "range": [lo, None if not math.isfinite(hi) else hi], "issues": issues})
        return {"ok": True, "nests": out}

    def build_edgefx(self, req):
        with self.lock:
            D = self.build.get("domain")
            if D is None:
                return {"ok": False, "message": "Build the domain first."}
            chk = self.size_check(req)
            errs = [f"nest {k + 1}: {i['message']}" for k, n in enumerate(chk["nests"]) for i in n["issues"] if i["level"] == "error"]
            if errs:
                return {"ok": False, "message": "Size settings to fix first: " + "; ".join(errs), "checks": chk}
            t0 = time.time()
            specs = [s for s in req.get("nests") or [] if s.get("enabled", True)]       # a domain holds the nests in use only
            feats = [(self.layers[int(f["id"])], f.get("h"), f.get("rate"), f.get("max")) for f in req.get("features", [])]
            chans = self._lines(req.get("channels"))
            for d, s in zip(D.data, specs):            # sizing options may have changed since the domain was built
                d.nest.size = size_options(s.get("size") or {})
                d.nest.transition = s.get("transition") or None
                d.nest.features = feats
                d.nest.channels = chans
                if s.get("dems") is not None:
                    new_dems = self._rasters(s.get("dems"))
                    if [id(x) for x in new_dems] != [id(x) for x in d.nest.dems]:
                        d.nest.dems = new_dems
                        d.z = None
            S = EF.build_size(D)
            self.build["efx"] = S
            self.build["made"] = self.made_with(req)         # what the mesh will have been made with (its report)
            self.build["page"] = req.get("page") or self.build.get("page")
            self.build.pop("constraints", None)           # constraint sets stay, marked out of date
            self.fields.pop("size_ratio", None)
            self._drop_generated(("edgefx",))
            est = S.estimate_nodes()
            info = self._efx_layer(D, S)
            self._made_from([info], self._req_inputs(req, ("dems", "features", "channels")), "size function")
            hmin = float(min(np.nanmin(n.H) for n in S.nests))
            hmax = float(max(np.nanmax(n.H) for n in S.nests))
            notes = [f"nest {k + 1}: functions used: {', '.join(n.parts) or 'none'}" + (f"; {'; '.join(n.notes)}" if n.notes else "")
                     for k, n in enumerate(S.nests)] + S.notes
            warn = [f"nest {k + 1}: {i['message']}" for k, n in enumerate(chk["nests"]) for i in n["issues"] if i["level"] == "warning"]
            cross = EF.check_nests(D, S)
            notes += [f"check: {m}" for m in warn + cross]
            return {"ok": True, "notes": notes, "estimate_nodes": est, "h_min": hmin, "h_max": hmax,
                    "dt": [n.dt for n in S.nests], "seconds": time.time() - t0, "layers": [info]}

    VIRIDIS = np.array([[0.267, 0.005, 0.329], [0.283, 0.141, 0.458], [0.254, 0.265, 0.530], [0.207, 0.372, 0.553],
                        [0.164, 0.471, 0.558], [0.128, 0.567, 0.551], [0.135, 0.659, 0.518], [0.267, 0.749, 0.441],
                        [0.478, 0.821, 0.318], [0.741, 0.873, 0.150], [0.993, 0.906, 0.144]])

    @classmethod
    def _viridis(cls, t):
        t = np.clip(np.asarray(t, float), 0, 1) * (len(cls.VIRIDIS) - 1)
        i = np.minimum(t.astype(int), len(cls.VIRIDIS) - 2)
        f = (t - i)[..., None]
        return cls.VIRIDIS[i] * (1 - f) + cls.VIRIDIS[i + 1] * f

    def _efx_layer(self, D, S, max_px=1200):
        P, W, H, m0, m1, lo, hi = self._merc_raster(D, max_px)
        ins = D.sdf(P) < 0
        h = np.full(len(P), np.nan)
        if ins.any():
            h[ins] = S(P[ins]) / D.data[0].grid.scale_factor(P[ins])
        self._efx_img = {"h": h, "W": W, "H": H, "m0": m0, "m1": m1, "lo": lo, "hi": hi}
        return self._efx_render()

    def _efx_render(self):
        """The size function image in the chosen style: whole-metre bands (default) or smooth logarithmic."""
        g = self._efx_img
        h = g["h"]
        fin = np.isfinite(h)
        hmin = float(np.nanmin(h)) if fin.any() else 1.0
        hmax = float(np.nanmax(h)) if fin.any() else 2.0
        st = getattr(self, "efx_style", None) or {"mode": "bands", "step": None}
        rgba = np.zeros((len(h), 4), np.uint8)
        if st.get("mode", "bands") == "bands":
            edges, step = EF.size_bands(hmin, hmax, st.get("step"))
            nb = len(edges) - 1
            band = np.clip(np.searchsorted(np.asarray(edges, float), np.nan_to_num(h), side="right") - 1, 0, nb - 1)
            cols = self._viridis((np.arange(nb) + 0.5) / nb)
            rgba[:, :3] = (cols[band] * 255).astype(np.uint8)
            legend = {"mode": "bands", "edges": edges, "step": step, "min": hmin, "max": hmax,
                      "colors": ["#%02x%02x%02x" % tuple(int(255 * v) for v in c) for c in cols]}
            notes = [f"element size from {hmin:,.1f} m to {hmax:,.1f} m, in {nb} bands of {step:,} m ({edges[0]:,} to {edges[-1]:,} m)"]
        else:
            t = np.clip(np.log(np.nan_to_num(h, nan=hmin) / hmin) / max(np.log(hmax / hmin), 1e-9), 0, 1)
            rgba[:, :3] = (self._viridis(t) * 255).astype(np.uint8)
            legend = {"mode": "smooth", "min": hmin, "max": hmax, "log": True,
                      "colors": ["#%02x%02x%02x" % tuple(int(255 * v) for v in c) for c in self._viridis(np.linspace(0, 1, 11))]}
            notes = [f"element size from {hmin:,.1f} m (purple) to {hmax:,.1f} m (yellow), logarithmic colours"]
        rgba[:, 3] = np.where(fin, 205, 0)
        self._drop_generated(("edgefx",))
        return self._image_layer("mesh size", "edgefx", rgba, g["W"], g["H"], g["m0"], g["m1"], g["lo"], g["hi"],
                                 notes, {"legend": legend})

    # -- walking through the problems, worst first
    CLUSTER_WEIGHT = {"courant": 40, "too_coarse": 40, "disconnected": 30, "bridge": 15, "tiny_island": 15, "low_quality": 20,
                      "small_angle": 8, "large_angle": 8, "high_valence": 8, "low_valence": 5, "area_change": 3,
                      "steep_slope": 2, "unused_node": 1, "size_mismatch": 2}

    def issue_clusters(self, req):
        """Groups of nearby problems (issues touching the same or adjacent elements), worst first: any with an
        error before any with only warnings, then by a weighted count.  `required`: the categories that must be
        clear before the mesh is used (default all); `size_tol`: also flag elements off the size function."""
        from scipy import sparse as sp
        from scipy.sparse import csgraph
        with self.lock:
            m, rep = self.mesh, self.report
            if m is None or rep is None:
                return {"ok": False, "message": "There is no mesh."}
            req_cats = req.get("required")
            cats = [k for k, v in rep.issues.items() if v.count and (req_cats is None or k in req_cats)]
            masks = {k: rep.element_mask(m, [k]) for k in cats}
            sev = {k: rep.issues[k].severity for k in cats}
            if req.get("size_tol") and self.build.get("efx") is not None:
                tol = float(req["size_tol"])
                r = self.field("size_ratio").astype(float)
                mk = np.isfinite(r) & ((r > 1 + tol) | (r < 1 / (1 + tol)))
                if mk.any():
                    masks["size_mismatch"] = mk; sev["size_mismatch"] = "warning"; cats.append("size_mismatch")
            # missing checks that the mesh needs before a run
            pending = []
            if m.depth is not None and float(np.nanmax(np.abs(m.depth))) > 0 and not self.thresholds.dt:
                pending.append("The mesh has depths: set a time step (Time step and Courant number) to check the Courant number.")
            if not masks:
                return {"ok": True, "clusters": [], "ready": not pending, "pending": pending, "total": 0}
            flag = np.zeros(m.n_elems, bool)
            for v in masks.values():
                flag |= v
            # join problems one node ring apart: grow the flagged set by the elements around their nodes
            nm = np.zeros(m.n_nodes, bool); nm[m.tri[flag].ravel()] = True
            grown = m.elems_of_nodes(nm)
            idx = np.flatnonzero(grown)
            pairs = shared_edges(m.tri[idx], m.n_nodes)              # among these elements only
            g = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(idx), len(idx)))
            nc, lab = csgraph.connected_components(g, directed=False)
            fl = flag[idx]
            C = self._tri_merc(m.tri[idx])
            lo, hi = C.min(axis=1), C.max(axis=1)
            q = self.field("quality").astype(float)[idx]
            # per-cluster numbers (only the flagged elements count; the grown ring is for joining)
            per = {k: np.bincount(lab, weights=masks[k][idx].astype(float), minlength=nc) for k in cats}
            nerr = sum(per[k] for k in cats if sev[k] == "error")
            score = nerr * 1e6 + sum(per[k] * self.CLUSTER_WEIGHT.get(k, 5) for k in cats if sev[k] != "error")
            nflag = np.bincount(lab, weights=fl.astype(float), minlength=nc)
            keep = np.flatnonzero(nflag > 0)
            order = keep[np.argsort(-score[keep], kind="stable")]
            bx0 = np.full(nc, np.inf); by0 = np.full(nc, np.inf); bx1 = np.full(nc, -np.inf); by1 = np.full(nc, -np.inf)
            np.minimum.at(bx0, lab, lo[:, 0]); np.minimum.at(by0, lab, lo[:, 1]); np.maximum.at(bx1, lab, hi[:, 0]); np.maximum.at(by1, lab, hi[:, 1])
            qmin = np.full(nc, np.inf); np.minimum.at(qmin, lab, np.where(fl, q, np.inf))
            out = []
            limit = int(req.get("limit", 20000))
            for c in order[:limit]:
                counts = {k: int(per[k][c]) for k in cats if per[k][c] > 0}
                out.append({"box": [float(bx0[c]), float(by0[c]), float(bx1[c]), float(by1[c])],
                            "counts": counts, "errors": int(nerr[c]) if np.ndim(nerr) else 0, "elements": int(nflag[c]),
                            "worst_quality": float(qmin[c]) if np.isfinite(qmin[c]) else None, "score": float(score[c])})
            self._clusters = {"version": self.version, "lab": lab, "idx": idx, "order": order, "flag": fl}
            return {"ok": True, "clusters": out, "total": int(len(order)), "ready": len(order) == 0 and not pending,
                    "pending": pending, "labels": {k: CATEGORY_INFO.get(k, ("warning", "Size differs from the size function"))[1] for k in cats}}

    def cluster_triangles(self, req):
        """Triangles (map coordinates) of one cluster from the last issue_clusters call, flagged ones marked."""
        with self.lock:
            c = getattr(self, "_clusters", None)
            if c is None or c["version"] != self.version:
                return {"ok": False}
            k = int(req["k"])
            if k >= len(c["order"]):
                return {"ok": False}
            sel = np.flatnonzero(c["lab"] == c["order"][k])[:6000]
            T = self._tri_merc(self.mesh.tri[c["idx"][sel]])
            return {"ok": True, "tris": T.round(10).tolist(), "flag": c["flag"][sel].astype(int).tolist()}

    def sample(self, req):
        """Write the sample harbor's files (sample.py) and say where they are and which nests go with them.  The page adds them as any data."""
        from .. import sample as SM
        try:
            files = SM.write(req.get("folder"))
        except OSError as e:                               # the home folder cannot be written: the cache folder
            self.log.append(f"sample: {e}")
            files = SM.write(DEBUG.cache_dir() / "sample harbor")
        return {"ok": True, **files, "crest": SM.CREST, "nests": SM.plan()}

    def find_example_data(self, req):
        """Look for an example's data files (by name pattern) near where the viewer was started: the current
        folder, its parent and grandparent, down to a few levels."""
        import fnmatch
        pats = req.get("patterns") or {}
        roots, seen = [], set()
        here = Path.cwd().resolve()
        for r in [here, here.parent, here.parent.parent] + [Path(p).expanduser() for p in req.get("roots", [])]:
            try:
                r = r.resolve()
            except OSError:
                continue
            if r not in seen and r.exists() and r != Path(r.anchor) and r != Path.home():
                seen.add(r); roots.append(r)
        found = {k: None for k in pats}
        skip = {".git", "node_modules", "__pycache__", "Library", ".Trash", "miniconda3", "anaconda3", ".cache", "site-packages"}
        t0 = time.time()
        for root in roots:
            base = len(root.parts)
            for d, dirs, files in os.walk(root):
                if len(Path(d).parts) - base >= 5 or time.time() - t0 > 4:
                    dirs[:] = []
                dirs[:] = [x for x in dirs if x not in skip and not x.startswith(".")]
                for k, plist in pats.items():
                    if found[k]:
                        continue
                    for pat in plist:
                        hit = sorted(f for f in files if fnmatch.fnmatch(f.lower(), pat.lower()))
                        if hit:
                            found[k] = str(Path(d) / hit[-1])       # the last by name: the newest version
                            break
                if all(found.values()):
                    break
            if all(found.values()):
                break
        return {"ok": True, "found": found, "searched": [str(r) for r in roots]}

    def patch(self, req):
        """The elements in a box (map coordinates) and the node rings around it: their triangles, quality and
        whether a required check flags them. The walkthrough reads this before and after a change, to show it."""
        with self.lock:
            m = self.mesh
            if m is None or m.n_elems == 0:
                return {"ok": False, "message": "There is no mesh."}
            mask = self.region_mask({"type": "bbox", "coords": req["box"]}, int(req.get("rings", 3)))
            idx = np.flatnonzero(mask)[:int(req.get("limit", 8000))]
            if not len(idx):
                return {"ok": True, "tris": [], "q": [], "flag": [], "version": self.version}
            q, ang = self._local_quality(idx)
            cats = req.get("categories")
            flag = self.report.element_mask(m, cats)[idx] if self.report is not None else np.zeros(len(idx), bool)
            ring, fix, bedges = self._patch_context(m, idx)
            return {"ok": True, "tris": self._tri_merc(m.tri[idx]).round(10).tolist(), "q": np.round(q, 4).tolist(),
                    "min_angle": np.round(ang.min(axis=1), 2).tolist(), "flag": flag.astype(int).tolist(),
                    "ring": ring.tolist(), "fix": fix.astype(int).tolist(), "bedges": bedges,
                    "version": self.version}

    def _change_facts(self, old, new, nm, em):
        """What a change did, for judging whether a person needs to look at it: the elements it replaced and
        added, the change in the area they cover, whether the mesh boundary along them moved, how far the new
        elements are from the boundary (node rings) and whether fixed or boundary-string nodes are involved."""
        gone = np.flatnonzero(em < 0)
        added = np.setdiff1d(np.arange(new.n_elems), em[em >= 0])
        def areas(m, E):
            if not len(E):
                return 0.0
            P = m.xy[m.tri[E]]
            a = 0.5 * np.abs((P[:, 1, 0] - P[:, 0, 0]) * (P[:, 2, 1] - P[:, 0, 1]) - (P[:, 2, 0] - P[:, 0, 0]) * (P[:, 1, 1] - P[:, 0, 1]))
            if m.geographic:
                a = a * np.cos(np.radians(P[:, :, 1].mean(axis=1)))
            return float(a.sum())
        aG, aA = areas(old, gone), areas(new, added)
        def bedges(m, E):                      # boundary edges of these elements, by position
            if not len(E):
                return set()
            ee = m.elem_edge[E].ravel()
            ee = np.unique(ee[m.edge_count[ee] == 1])
            xy = np.round(m.xy[m.edges[ee]], 9)
            return {tuple(sorted((tuple(p[0]), tuple(p[1])))) for p in xy}
        bnd_changed = bedges(old, gone) != bedges(new, added)
        on_bnd = bool(len(added) and new.boundary_nodes[np.unique(new.tri[added])].any())
        min_ring = 9
        if len(added):
            nodes = np.unique(new.tri[added])
            near = np.union1d(new.ring_elements(nodes, 3), added)
            ring, _, _ = self._patch_context(new, near)
            pos = np.searchsorted(near, added)
            min_ring = int(ring[pos].min())
        def special(m, E):
            # fixed and constraint nodes, and weir nodes, always count; the nodes of open, mainland and island strings
            # only when the boundary itself changed (otherwise every change along a coast would count, since a mesh
            # with boundaries has strings all along it, and keeping its boundary edges keeps the strings as they were)
            if not len(E):
                return False
            sp = np.zeros(m.n_nodes, bool)
            if m.fixed is not None:
                sp |= np.asarray(m.fixed, bool)
            for b in m.boundaries or []:
                if b.back is not None:
                    sp[np.asarray(b.nodes, np.int64)] = True
                    sp[np.asarray(b.back, np.int64)] = True
                elif bnd_changed:
                    sp[np.asarray(b.nodes, np.int64)] = True
            return bool(sp[m.tri[E]].any())
        return {"gone": int(len(gone)), "added": int(len(added)),
                "area_change": (abs(aA - aG) / aG) if aG > 0 else (1.0 if aA > 0 else 0.0),
                "bnd_changed": bool(bnd_changed), "on_boundary": on_bnd, "min_ring": min_ring,
                "fix_touched": special(old, gone) or special(new, added)}

    def _patch_context(self, m, idx, cap=9):
        """For the review of a change: each element's distance from the mesh boundary in node rings (0 = it has
        a boundary node; counted within the patch, capped), whether it has fixed or boundary-string nodes,
        and the mesh-boundary edges in the patch (map coordinates)."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import dijkstra
        T = m.tri[idx]
        nodes, loc = np.unique(T, return_inverse=True)
        loc = loc.reshape(T.shape)
        bn = m.boundary_nodes[nodes]
        if bn.any():
            e = np.vstack([loc[:, [0, 1]], loc[:, [1, 2]], loc[:, [2, 0]]])
            G = coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(len(nodes), len(nodes))).tocsr()
            d = dijkstra(G, directed=False, indices=np.flatnonzero(bn), unweighted=True, min_only=True)
            d = np.where(np.isfinite(d), d, cap)
        else:
            d = np.full(len(nodes), cap, float)
        ring = np.minimum(d[loc].min(axis=1), cap).astype(int)
        special = np.zeros(m.n_nodes, bool)
        if m.fixed is not None:
            special |= np.asarray(m.fixed, bool)
        for b in m.boundaries or []:
            special[np.asarray(b.nodes, np.int64)] = True
        fix = special[T].any(axis=1)
        t = m.tri[m.ring_elements(nodes[bn], 1)] if bn.any() else np.zeros((0, 3), np.int64)       # edges with one element, here
        e = np.sort(np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
        be, k = np.unique(e, axis=0, return_counts=True) if len(e) else (e, np.zeros(0, int))
        be = be[(k == 1) & np.isin(be, nodes[bn]).all(axis=1)][:20000]
        bedges = self.merc[be].round(10).tolist()
        return ring, fix, bedges

    # -- constraint sets (Build step 4): built per nest, edited by hand, chosen in Generate mesh
    # A set is kept in longitude/latitude ({nest, ll, segs, h, edited, undo, redo, built}), so it survives a
    # rebuilt domain and a project round trip; 'built' records the domain and size function it came from.
    def _csets(self):
        c = self.build.get("csets")
        if c is None:
            c = self.build["csets"] = {"sets": [], "collar": 0.5, "clean": True, "full": None, "pieces": [], "conflicts": [],
                                       "per_layer": [], "stats": {}}
        return c

    def _cs_of(self, rec, D):
        from ..constraints import make_set
        P = D.from_lonlat(np.asarray(rec["ll"], float)) if len(rec["ll"]) else np.zeros((0, 2))
        return make_set(P, np.asarray(rec["segs"], np.int64).reshape(-1, 2), np.asarray(rec["h"], float), self._csets()["collar"])

    def _rec_from(self, cs, D, nest, base=None):
        rec = dict(base or {})
        rec.update(nest=int(nest), ll=D.to_lonlat(cs.points) if len(cs.points) else np.zeros((0, 2)),
                   segs=np.asarray(cs.segs, np.int64), h=np.asarray(cs.h, float))
        rec.setdefault("edited", 0)
        rec.setdefault("undo", [])
        rec.setdefault("redo", [])
        return rec

    def _cset_stale(self, rec):
        D, S = self.build.get("domain"), self.build.get("efx")
        return rec.get("built") is None or D is None or S is None or rec["built"] != (id(D), id(S)) or \
            rec.get("geom", self._constraint_geoms(D)) != self._constraint_geoms(D)

    def _constraint_geoms(self, D):
        """Which constraint lines the nests of a domain hold, and the edit each of them is at: a constraint set made
        from others is out of date (and up to date again once the edit is undone or the tick put back)."""
        ids = {id(L): i for i, L in self.layers.items()}
        return tuple(tuple(sorted((ids.get(id(L), -1), int(L.info.get("geom") or 0)) for L in d.nest.constraints)) for d in D.data)

    def _use_constraints(self, D, req):
        """The constraint layers ticked per nest now (they may have changed since the domain was built, which does not
        depend on them)."""
        if req.get("page"):
            self.build["page"] = req["page"]
        specs = [s for s in req.get("nests") or [] if s.get("enabled", True)]
        if len(specs) == len(D.data):
            for d, s in zip(D.data, specs):
                if s.get("constraints") is not None:
                    d.nest.constraints = self._lines(s["constraints"])

    def _cset_payload(self, message=""):
        """Everything the page draws and lists: each set's nodes, segments and flags, and (from the last build)
        the dropped pieces and the per-layer table."""
        from ..constraints import check_set, chains_as_lines
        C = self._csets()
        D, S = self.build.get("domain"), self.build.get("efx")
        sets, chains, closed, points, hh, chain_nest = [], [], [], [], [], []
        for rec in C["sets"]:
            ll = np.asarray(rec["ll"], float)
            mm = lonlat_to_merc(ll[:, 0], ll[:, 1]) if len(ll) else np.zeros((0, 2))
            flags = {"dense": [], "sparse": [], "cross": [], "near": []}
            stale = self._cset_stale(rec)
            if D is not None and len(ll):
                cs = self._cs_of(rec, D)
                f = check_set(cs, D, S if not stale else None)
                flags = {k: np.flatnonzero(v).tolist() for k, v in f.items()}
                for ln in chains_as_lines(cs):
                    chains.append(mm[ln].round(10).tolist())
                    closed.append(False)
                    chain_nest.append(int(rec["nest"]))
                k = D.data[0].grid.scale_factor(cs.points)
                hh.extend((np.asarray(rec["h"], float) / np.maximum(k, 1e-12)).round(2).tolist())
            else:
                hh.extend(np.asarray(rec["h"], float).round(2).tolist())
            points.extend(mm.round(10).tolist())
            nest_name = D.data[rec["nest"]].nest.name if D is not None and rec["nest"] < len(D.data) else f"nest {rec['nest'] + 1}"
            sets.append({"nest": rec["nest"], "name": f"constraints, nest {rec['nest'] + 1} ({nest_name})", "xy": mm.round(10).tolist(),
                         "segs": np.asarray(rec["segs"], np.int64).tolist(), "flags": flags, "edited": int(rec.get("edited", 0)),
                         "stale": bool(stale), "points": int(len(ll)), "segments": int(len(rec["segs"])),
                         "can_undo": bool(rec.get("undo")), "can_redo": bool(rec.get("redo"))})
        st = dict(C.get("stats") or {})
        st.update(points=int(sum(s["points"] for s in sets)), segments=int(sum(s["segments"] for s in sets)), chains=len(chains))
        return {"ok": True, "message": message, "sets": sets, "stats": st, "chains": chains, "closed": closed, "chain_nest": chain_nest,
                "points": points, "h": hh, "conflicts": C.get("conflicts", []), "collar": C["collar"],
                "dropped": C.get("pieces", []), "per_layer": C.get("per_layer", []),
                "can_restore": bool(C.get("deleted")), "none": bool(C.get("none"))}

    def constraints_build(self, req):
        """Resample and clean the constraint layers with the size function (high-fidelity meshing) and keep the
        result as one constraint set per nest.  A set with hand edits is replaced only with discard=true."""
        from ..constraints import FATES, build_constraints, fate_pieces, split_by_nest
        with self.lock:
            D, S = self.build.get("domain"), self.build.get("efx")
            if D is None or S is None:
                return {"ok": False, "message": "Build the domain and the size function first: constraints are resampled with it."}
            C = self._csets()
            edited = sum(int(r.get("edited", 0)) for r in C["sets"])
            if edited and not req.get("discard"):
                return {"ok": False, "confirm": True, "edits": edited,
                        "message": f"Discard {edited:,} hand edit{'s' if edited != 1 else ''}? Rebuilding replaces the edited constraint sets."}
            t0 = time.time()
            self._use_constraints(D, req)
            collar = float(req.get("collar") or 0.5)
            clean = bool(req.get("clean", True))
            meeting = "apart" if req.get("meeting") == "apart" else "share"
            cs = build_constraints(D, S, collar=collar, clean=clean, meeting=meeting)
            st = cs.stats
            C.update(collar=collar, clean=clean, meeting=meeting, stats=dict(st), per_layer=cs.per_layer, none=False)
            cl = D.to_lonlat(cs.conflicts) if len(cs.conflicts) else np.zeros((0, 2))
            C["conflicts"] = lonlat_to_merc(cl[:, 0], cl[:, 1]).round(10).tolist() if len(cl) else []
            pieces = []
            for f, name, Q in fate_pieces(cs) if st["chains_in"] else []:
                if f in (0, 4):
                    continue
                qll = D.to_lonlat(Q)
                pieces.append({"reason": FATES[f], "layer": name, "pts": lonlat_to_merc(qll[:, 0], qll[:, 1]).round(10).tolist()})
            C["pieces"] = pieces
            C["sets"] = [dict(self._rec_from(sub, D, k), built=(id(D), id(S)), geom=self._constraint_geoms(D)) for k, sub in split_by_nest(cs, D)]
            self.build["constraints"] = (D, S, (collar, clean, meeting), cs)
            if not st["chains_in"]:
                n = sum(w.ok for w in D.all_weirs())
                return {**self._cset_payload(f"No constraint lines; the {n} weir{'s are' if n != 1 else ' is'} kept as edges of the mesh in any case." if n else
                                             "No constraints: give line layers the role constraint (Inputs)."), "stats": st}
            msg = (f"{st['chains_in']:,} constraint lines and polygons resampled to {st['points_in']:,} points by the size function; "
                   f"kept {st['points']:,} points and {st['segments']:,} segments in {st['chains']:,} chains"
                   + (f"; {st['shared']:,} points on nodes shared with other lines" if st["shared"] else "")
                   + (f"; dropped {st['near_boundary']:,} points within {0.5:g} h of the boundary, {st['conflicts']:,} in conflicts "
                      f"(within {collar:g} h of another constraint or crossing it), {st['short']:,} in pieces too short" if clean else "; not cleaned")
                   + (f"; {100 * st['length_kept'] / st['length']:.0f}% of their length in the water is kept" if st["length"] else "")
                   + f"; {len(C['sets'])} constraint set{'s' if len(C['sets']) != 1 else ''} (one per nest) ({time.time() - t0:.1f} s)")
            self.log.append(msg)
            return self._cset_payload(msg)

    constraints_preview = constraints_build          # the earlier name of this action

    def _cset_rec(self, req):
        C = self._csets()
        for rec in C["sets"]:
            if rec["nest"] == int(req.get("nest", -1)):
                return rec
        return None

    def constraints_edit(self, req):
        """One hand edit of a constraint set: move, insert, delete_node, add_edge, delete_edge, add_line (positions
        in map coordinates).  Each edit can be undone."""
        from .. import constraints as CN
        with self.lock:
            D, S = self.build.get("domain"), self.build.get("efx")
            rec = self._cset_rec(req)
            if rec is None or D is None:
                return {"ok": False, "message": "Build the constraint sets first (Build step 4)."}
            cs = self._cs_of(rec, D)
            to_p = lambda x, y: D.from_lonlat(np.array([merc_to_lonlat(np.array([x]), np.array([y]))[0]]))[0]
            op = req.get("op")
            try:
                if op == "move":
                    new = CN.move_node(cs, int(req["i"]), to_p(req["x"], req["y"]))
                elif op == "insert":
                    new = CN.insert_node(cs, int(req["k"]), to_p(req["x"], req["y"]))
                elif op == "delete_node":
                    new = CN.delete_node(cs, int(req["i"]))
                elif op == "add_edge":
                    if int(req["i"]) == int(req["j"]):
                        return {"ok": False, "message": "Pick two different nodes."}
                    new = CN.add_edge(cs, int(req["i"]), int(req["j"]))
                elif op == "delete_edge":
                    new = CN.delete_edge(cs, int(req["k"]))
                elif op == "add_line":
                    pts = np.array([to_p(x, y) for x, y in req["pts"]])
                    if S is None:
                        return {"ok": False, "message": "Build the size function first: a drawn line is resampled with it."}
                    new = CN.add_line(cs, pts, S, D.data[rec["nest"]].nest.h0, snap=0.5)
                else:
                    return {"ok": False, "message": f"unknown edit {op!r}"}
            except (IndexError, KeyError, ValueError) as exc:
                return {"ok": False, "message": f"Could not {str(op).replace('_', ' ')}: {exc}"}
            if S is not None and op in ("move", "insert"):          # sizes at new positions
                h = np.maximum(S(new.points), S.h0) if len(new.points) else new.h
                new = CN.make_set(new.points, new.segs, h, new.collar)
            rec["undo"].append((rec["ll"], rec["segs"], rec["h"], rec["edited"]))
            del rec["undo"][:-50]
            rec["redo"] = []
            rec.update(self._rec_from(new, D, rec["nest"], rec))
            rec["edited"] = int(rec.get("edited", 0)) + 1
            return self._cset_payload(f"constraint set, nest {rec['nest'] + 1}: {op.replace('_', ' ')} "
                                      f"({len(rec['ll']):,} nodes, {len(rec['segs']):,} edges)")

    def constraints_undo(self, req, redo=False):
        with self.lock:
            rec = self._cset_rec(req)
            if rec is None:
                return {"ok": False, "message": "No constraint set for that nest."}
            src, dst = (rec["redo"], rec["undo"]) if redo else (rec["undo"], rec["redo"])
            if not src:
                return {"ok": False, "message": "Nothing to " + ("redo." if redo else "undo.")}
            dst.append((rec["ll"], rec["segs"], rec["h"], rec["edited"]))
            rec["ll"], rec["segs"], rec["h"], rec["edited"] = src.pop()
            return self._cset_payload(("Redone" if redo else "Undone") + f": constraint set, nest {rec['nest'] + 1}")

    def constraints_delete(self, req):
        """Delete one nest's constraint set (nest=k) or all of them (all=true).  A set with hand edits needs
        confirm=true (the answer says how many edits).  Undoable with constraints_restore; generation then
        enforces no constraints for those nests until a set is built again.  A mesh already generated keeps its
        constraint edges."""
        with self.lock:
            C = self._csets()
            gone = list(C["sets"]) if req.get("all") else [r for r in C["sets"] if r["nest"] == int(req.get("nest", -1))]
            if not gone:
                return {"ok": False, "message": "No such constraint set."}
            edits = sum(int(r.get("edited", 0)) for r in gone)
            what = "every constraint set" if req.get("all") and len(gone) > 1 else f"the set for nest {gone[0]['nest'] + 1}" \
                if len(gone) == 1 else f"{len(gone)} constraint sets"
            if edits and not req.get("confirm"):
                return {"ok": False, "confirm": True, "edits": edits,
                        "message": f"Delete {what} and its {edits:,} hand edit{'s' if edits != 1 else ''}?"}
            C.setdefault("deleted", []).append({"sets": gone, "none": bool(C.get("none")),
                                                "drawn": {k: C.get(k) for k in ("pieces", "conflicts", "per_layer", "stats")}})
            del C["deleted"][:-20]
            C["sets"] = [r for r in C["sets"] if not any(r is g for g in gone)]
            if not C["sets"]:
                C["none"] = True                     # generation enforces nothing (rather than building sets itself)
                C.update(pieces=[], conflicts=[], per_layer=[], stats={})   # nothing left to draw from the last build
            msg = f"Deleted {what}" + (f" ({edits:,} hand edits)" if edits else "") + (
                "; generation now enforces no constraints until sets are built again" if not C["sets"] else "")
            self.log.append(msg)
            return self._cset_payload(msg)

    def constraints_restore(self, req):
        """Undo the last constraint set deletion."""
        with self.lock:
            C = self._csets()
            if not C.get("deleted"):
                return {"ok": False, "message": "No deleted constraint set to bring back."}
            d = C["deleted"].pop()
            have = {r["nest"] for r in C["sets"]}
            C["sets"] = sorted(C["sets"] + [r for r in d["sets"] if r["nest"] not in have], key=lambda r: r["nest"])
            C["none"] = d["none"] if not C["sets"] else False
            if d.get("drawn") and not C.get("pieces") and not C.get("per_layer"):
                C.update({k: v for k, v in d["drawn"].items() if v is not None})
            msg = "Brought back the constraint set" + ("s" if len(d["sets"]) > 1 else "") + " of nest " + \
                  ", ".join(str(r["nest"] + 1) for r in d["sets"])
            self.log.append(msg)
            return self._cset_payload(msg)

    def constraints_export(self, req):
        from ..constraints import write_set
        with self.lock:
            D = self.build.get("domain")
            rec = self._cset_rec(req)
            if rec is None or D is None:
                return {"ok": False, "message": "Build the constraint sets first."}
            p = Path(clean_path(req["path"]))
            out = write_set(p, self._cs_of(rec, D), D, nest=rec["nest"] + 1, overwrite=bool(req.get("overwrite")))
            msg = f"Saved the constraint set of nest {rec['nest'] + 1} ({len(rec['ll']):,} nodes, {len(rec['segs']):,} edges) to {out}"
            self.log.append(msg)
            return {"ok": True, "message": msg}

    def constraints_import(self, req):
        """A constraint set from a line file (vertices become nodes, without resampling) for a nest (by default the
        nest that decides the domain at its first node).  It replaces that nest's set (undoable)."""
        from ..constraints import read_set
        with self.lock:
            D, S = self.build.get("domain"), self.build.get("efx")
            if D is None:
                return {"ok": False, "message": "Build the domain first: the set is placed in its nests."}
            cs = read_set(clean_path(req["path"]), D, S, self._csets()["collar"])
            if not len(cs.points):
                return {"ok": False, "message": "No lines in that file."}
            k = int(req["nest"]) if req.get("nest") not in (None, "") else int(np.asarray(D.nest_of(cs.points[:1]))[0])
            C = self._csets()
            rec = self._cset_rec({"nest": k})
            if rec is None:
                rec = {"nest": k, "edited": 0, "undo": [], "redo": [], "built": (id(D), id(S)) if S is not None else None, "geom": self._constraint_geoms(D),
                       "ll": np.zeros((0, 2)), "segs": np.zeros((0, 2), np.int64), "h": np.zeros(0)}
                C["sets"].append(rec)
                C["sets"].sort(key=lambda r: r["nest"])
            rec["undo"].append((rec["ll"], rec["segs"], rec["h"], rec["edited"]))
            rec.update(self._rec_from(cs, D, k, rec))
            rec["edited"] = int(rec.get("edited", 0)) + 1
            msg = f"Read a constraint set for nest {k + 1} from {Path(req['path']).name}: {len(cs.points):,} nodes, {len(cs.segs):,} edges"
            self.log.append(msg)
            return self._cset_payload(msg)

    def chosen_constraints(self, D, S, chosen=None, collar=0.5, clean=True, log=None, meeting="share"):
        """The ConstraintSet generation enforces: the chosen sets (nest indices; None: every up-to-date set),
        merged; with no sets built, they are built now (as before this step existed)."""
        from ..constraints import build_constraints, merge_sets
        C = self.build.get("csets")
        if C and not C["sets"] and C.get("none"):           # every set was deleted: no constraints
            if log is not None:
                log.append("constraints: none (the constraint sets were deleted)")
            return merge_sets([], collar)
        if chosen is not None and len(chosen) == 0:         # nothing ticked: generate without constraints
            if log is not None:
                log.append("constraints: none chosen")
            return merge_sets([], collar)
        if not C or not C["sets"]:
            return build_constraints(D, S, collar=collar, clean=clean, meeting=meeting)
        recs = [r for r in C["sets"] if (chosen is None and not self._cset_stale(r)) or (chosen is not None and r["nest"] in chosen)]
        for r in recs:
            if self._cset_stale(r) and log is not None:
                log.append(f"constraint set of nest {r['nest'] + 1} is out of date (built from an earlier domain or size "
                           "function): used as it is")
        cs = merge_sets([self._cs_of(r, D) for r in recs], collar)
        st = {"chains_in": cs.stats["chains"], "points_in": cs.stats["points"], "near_boundary": 0, "conflicts": 0, "short": 0,
              "outside_nest": 0}
        cs.stats.update(st)
        return cs

    def edgefx_style(self, req):
        with self.lock:
            if getattr(self, "_efx_img", None) is None or self.build.get("efx") is None:
                return {"ok": False, "message": "Build the size function first."}
            step = req.get("step")
            self.efx_style = {"mode": req.get("mode", "bands"), "step": int(step) if step not in (None, "", 0, "0") else None}
            return {"ok": True, "layers": [self._efx_render()]}

    # -- the size function against the mesh
    def intended_size_lonlat(self, ll, inside_only=True):
        """The size function (metres) at longitude/latitude points; NaN outside the meshing region."""
        D, S = self.build.get("domain"), self.build.get("efx")
        ll = np.atleast_2d(np.asarray(ll, float))
        out = np.full(len(ll), np.nan)
        if D is None or S is None or not len(ll):
            return out
        P = D.from_lonlat(ll)
        ok = np.ones(len(P), bool)
        if inside_only:
            ok = D.sdf(P) < 0.5 * float(min(d.nest.h0 for d in D.data))     # a little slack along the coast
        if ok.any():
            out[ok] = S(P[ok]) / D.data[0].grid.scale_factor(P[ok])
        return out

    def _mesh_lonlat(self, mesh, pts):
        if mesh.geographic:
            return pts
        ll = self.view.lonlat(pts)
        return ll if ll is not None else None

    def _size_ratio(self, mesh):
        """Element size divided by the size function at the element's centre."""
        c = mesh.centroids()
        ll = self._mesh_lonlat(mesh, c)
        if ll is None:
            return np.full(mesh.n_elems, np.nan, np.float32)
        tgt = self.intended_size_lonlat(ll)
        return (Q.element_size(mesh) / tgt).astype(np.float32)

    def size_compare(self, req):
        """Elements whose size differs from the size function by more than `tol` (0.5: 50 % coarser, or finer
        than 1/1.5), grouped into connected patches, largest first."""
        with self.lock:
            if self.mesh is None:
                return {"ok": False, "message": "There is no mesh."}
            if self.build.get("efx") is None:
                return {"ok": False, "message": "Build the size function first (stage 1)."}
            tol = float(req.get("tol", 0.5))
            self.fields.pop("size_ratio", None)
            r = self.field("size_ratio").astype(float)
            fin = np.isfinite(r)
            bad = fin & ((r > 1 + tol) | (r < 1 / (1 + tol)))
            m = self.mesh
            idx = np.flatnonzero(bad)
            clusters = []
            if len(idx):
                nb = m.neighbors[idx]
                pos = np.full(m.n_elems, -1, np.int64)
                pos[idx] = np.arange(len(idx))
                rows = np.repeat(np.arange(len(idx)), 3)
                cols = pos[np.where(nb >= 0, nb, 0).ravel()]
                ok = (nb.ravel() >= 0) & (cols >= 0)
                from scipy import sparse as sp
                from scipy.sparse import csgraph
                g = sp.coo_matrix((np.ones(ok.sum()), (rows[ok], cols[ok])), shape=(len(idx), len(idx)))
                nc, lab = csgraph.connected_components(g, directed=False)
                cnt = np.bincount(lab, minlength=nc)
                c = self._tri_merc(m.tri[idx]).mean(axis=1)
                cx = np.bincount(lab, c[:, 0], nc) / cnt
                cy = np.bincount(lab, c[:, 1], nc) / cnt
                lr = np.log(r[idx])
                mlr = np.bincount(lab, lr, nc) / cnt
                order = np.argsort(-(cnt * np.abs(mlr)))
                for k in order[:5000]:
                    clusters.append({"merc": [float(cx[k]), float(cy[k])], "n": int(cnt[k]), "ratio": float(np.exp(mlr[k]))})
            self.size_flags = {"tol": tol, "elements": idx, "clusters": clusters}
            share = 100.0 * len(idx) / max(1, int(fin.sum()))
            coarse = int((r[idx] > 1).sum())
            msg = (f"{len(idx):,} elements ({share:.2f} %) differ from the size function by more than {100 * tol:.0f} %: "
                   f"{coarse:,} coarser, {len(idx) - coarse:,} finer, in {len(clusters):,} patches"
                   + (f"; median ratio {np.nanmedian(r[fin]):.2f}" if fin.any() else ""))
            self.log.append(msg)
            return {"ok": True, "message": msg, "count": int(len(idx)), "clusters": clusters,
                    "median_ratio": float(np.nanmedian(r[fin])) if fin.any() else None}

    def export_size_tiff(self, req):
        """Write the size function (metres) to a GeoTIFF: longitude/latitude (EPSG:4326) or the UTM zone of the
        domain's centre, at a cell size in metres; cells outside the meshing region are nodata unless asked."""
        from ..crs import utm_inverse, utm_forward
        from ..tiff import write_tiff
        with self.lock:
            D, S = self.build.get("domain"), self.build.get("efx")
            if D is None or S is None:
                return {"ok": False, "message": "Build the size function first."}
            p = Path(clean_path(req["path"]))
            if p.suffix.lower() not in (".tif", ".tiff"):
                p = p.with_suffix(".tif")
            if p.exists() and not req.get("overwrite"):
                return {"ok": False, "message": f"{p} exists; tick overwrite to replace it."}
            inside_only = bool(req.get("inside_only", True))
            g = self._efx_img
            hmin = float(np.nanmin(g["h"]))
            res = float(req.get("res") or max(1.0, round(hmin / 2)))
            lo, hi = np.asarray(g["lo"], float), np.asarray(g["hi"], float)
            crs = req.get("crs", "4326")
            max_cells = int(req.get("max_cells", 64_000_000))
            note = ""
            if crs == "utm":
                lonc, latc = (lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2
                zone = f"{int((lonc + 180) // 6) + 1}{'N' if latc >= 0 else 'S'}"
                cl = np.array([[lo[0], lo[1]], [hi[0], lo[1]], [hi[0], hi[1]], [lo[0], hi[1]],
                               [lonc, lo[1]], [lonc, hi[1]]])
                xy = utm_forward(cl[:, 0], cl[:, 1], zone)
                x0, x1, y0, y1 = xy[:, 0].min(), xy[:, 0].max(), xy[:, 1].min(), xy[:, 1].max()
                dx = dy = res
                nx, ny = int(np.ceil((x1 - x0) / dx)), int(np.ceil((y1 - y0) / dy))
                if nx * ny > max_cells:
                    f = np.sqrt(nx * ny / max_cells); dx = dy = res * f
                    nx, ny = int(np.ceil((x1 - x0) / dx)), int(np.ceil((y1 - y0) / dy))
                    note = f"; cell size raised to {dx:,.1f} m to stay within {max_cells:,} cells"
                epsg = (32600 if zone.endswith("N") else 32700) + int(zone[:-1])
                to_ll = lambda X, Y: utm_inverse(X, Y, zone)
                ulx, uly = x0, y0 + ny * dy
                crs_label = f"UTM zone {zone} (EPSG:{epsg})"
            else:
                latc = (lo[1] + hi[1]) / 2
                dy = res / 111320.0
                dx = res / (111320.0 * max(np.cos(np.radians(latc)), 0.05))
                nx, ny = int(np.ceil((hi[0] - lo[0]) / dx)), int(np.ceil((hi[1] - lo[1]) / dy))
                if nx * ny > max_cells:
                    f = np.sqrt(nx * ny / max_cells); dx *= f; dy *= f; res *= f
                    nx, ny = int(np.ceil((hi[0] - lo[0]) / dx)), int(np.ceil((hi[1] - lo[1]) / dy))
                    note = f"; cell size raised to about {res:,.1f} m to stay within {max_cells:,} cells"
                epsg = 4326
                to_ll = lambda X, Y: np.column_stack([X, Y])
                ulx, uly = lo[0], lo[1] + ny * dy
                crs_label = "longitude/latitude WGS84 (EPSG:4326)"
            out = np.empty((ny, nx), np.float32)
            xs = ulx + (np.arange(nx) + 0.5) * dx
            rows = max(1, 2_000_000 // max(nx, 1))
            for r0 in range(0, ny, rows):
                r1 = min(ny, r0 + rows)
                ys = uly - (np.arange(r0, r1) + 0.5) * dy
                X, Y = np.meshgrid(xs, ys)
                ll = to_ll(X.ravel(), Y.ravel())
                out[r0:r1] = self.intended_size_lonlat(ll, inside_only=inside_only).reshape(r1 - r0, nx)
            nod = -9999.0
            out = np.where(np.isfinite(out), out, nod).astype(np.float32)
            write_tiff(p, out, ulx, uly, dx, dy, epsg=epsg, geographic=(epsg == 4326), nodata=nod,
                       bigtiff=out.nbytes > 3_500_000_000)
            ok = out[out != nod]
            msg = (f"Saved the size function to {p}: {nx:,} x {ny:,} cells, {crs_label}, metres"
                   + (f", {ok.min():,.1f} to {ok.max():,.1f} m" if ok.size else "") + ("; outside the region: nodata -9999" if inside_only else "") + note)
            self.log.append(msg)
            return {"ok": True, "message": msg, "path": str(p)}

    def transect(self, req):
        """The elevation model stack, the mesh and the sizes along a line drawn on the map (transect.py).  req: line (map coordinates), level (metres), and
        path (with overwrite) to write the table instead."""
        from .. import transect as TR
        from ..mesh import haversine
        with self.lock:
            m, V = self.mesh, self.view
            line = np.asarray(req.get("line") or [], float).reshape(-1, 2)
            if len(line) < 2:
                return {"ok": False, "message": "Click two or more points for the transect."}
            dems = self._dem_stack() if (m is None or V.georef) else []
            if m is None and not dems:
                return {"ok": False, "message": "Add an elevation model or open a mesh first: a transect shows what lies along the line."}
            geo = m is None or V.georef
            place = (lambda p: merc_to_lonlat(np.asarray(p)[:, 0], np.asarray(p)[:, 1])) if geo else (lambda p: V.from_merc(p))
            dist = (lambda p: haversine(p[:-1, 0], p[:-1, 1], p[1:, 0], p[1:, 1])) if geo else (lambda p: np.hypot(*np.diff(p, axis=0).T))
            D, F = self.build.get("domain"), self.build.get("efx")

            def size(p):
                P = D.from_lonlat(place(p))
                h = np.asarray(F(P), float) / np.asarray(D.data[0].grid.scale_factor(P), float)
                return np.where(D.sdf(P) < 0, h, np.nan)
            none = np.zeros(0, np.int64)
            depth = self._real_depth(m) if m is not None else None

            def near(lo, hi):
                if m is None:
                    return none
                out = [none]
                for e, b in zip(self.chunk_elems, self.chunk_box):
                    if len(e) and b[0] <= hi[0] and b[2] >= lo[0] and b[1] <= hi[1] and b[3] >= lo[1]:
                        T = self._tri_merc(m.tri[e])
                        out.append(e[(T.min(axis=1) <= hi).all(axis=1) & (T.max(axis=1) >= lo).all(axis=1)])
                return np.concatenate(out)
            node_z = (lambda v: -np.asarray(depth, float)[v]) if depth is not None else (lambda v: TR.elevations(dems, V.lonlat(m.xy[v]))) if dems else (lambda v: np.full(len(v), np.nan))
            try:
                T = TR.section(line, self._tri_merc, lambda e: m.tri[e], near, lambda e: self.field("size")[e], node_z, place, dist,
                               (lambda p: TR.elevations(dems, p)) if dems else None, size if D is not None and F is not None and geo else None,
                               min(G.cell_size_m(L) for L in dems) if dems else None, float(req.get("level") or 0.0),
                               "" if m is None else "the mesh's depths" if depth is not None else "the elevation models at its nodes" if dems else "",
                               [] if m is None else TR.weir_faces(m, lambda v: self.merc[v]))
            except ValueError as e:
                return {"ok": False, "message": str(e)[:1].upper() + str(e)[1:] + "."}
        if req.get("path"):
            try:
                p = T.write(clean_path(req["path"]), overwrite=bool(req.get("overwrite")))
            except FileExistsError:
                return {"ok": False, "message": f"{clean_path(req['path'])} exists; tick overwrite to replace it."}
            return {"ok": True, "path": str(p), "message": f"Transect written to {p}"}
        num = lambda a, k: [None if not np.isfinite(v) else round(float(v), k) for v in a]
        return {"ok": True, "length": float(T.corners[-1]), "corners": T.corners.tolist(), "s": num(T.s, 3), "model": num(T.model, 3),
                "size": num(T.size, 2) if T.size is not None else None, "element": (T.element + 1).tolist(), "s0": num(T.s0, 3), "s1": num(T.s1, 3),
                "z0": num(T.z0, 3), "z1": num(T.z1, 3), "h": num(T.h, 2), "level": T.level, "area_model": T.area_model, "area_mesh": T.area_mesh,
                "area_outside": T.area_outside, "weirs": [[round(a, 3), round(b, 3), c if np.isfinite(c) else None] for a, b, c in T.weirs], "change": T.change, "source": T.source, "models": [L.name for L in dems], "version": self.version}

    def size_at(self, req):
        """Size function value under the cursor, and the mesh's element size there (for the read-out)."""
        D, S = self.build.get("domain"), self.build.get("efx")
        if D is None or S is None:
            return {"ok": False}
        from ..crs import merc_to_lonlat
        ll = merc_to_lonlat(np.array([req["x"]]), np.array([req["y"]]))
        P = D.from_lonlat(ll)
        inside = bool(D.sdf(P)[0] < 0)
        h = float(S(P)[0] / D.data[0].grid.scale_factor(P)[0])
        k = int(D.grid_of(P)[0])
        out = {"ok": True, "h": h, "inside": inside, "nest": k + 1}
        if self.mesh is not None and len(self.merc):
            with self.lock:
                e = self.element_at(float(req["x"]), float(req["y"]))
                if e is not None:
                    ms = float(self.field("size")[e])
                    out.update(mesh_size=ms, ratio=ms / h if h > 0 else None, element=e + 1)
        return out

    def build_generate(self, req):
        with self.lock:
            D, S = self.build.get("domain"), self.build.get("efx")
            if D is None or S is None:
                return {"ok": False, "message": "Build the domain and the size function first."}
            bad = [p["message"] for p in self.build.get("weir_issues") or [] if p["severity"] == "error"]
            if bad:
                return {"ok": False, "message": "Fix the weirs first (Nests and domain): " + "; ".join(bad[:3])
                                                + (f"; and {len(bad) - 3} more" if len(bad) > 3 else "")}
            if self.job and self.job.get("running"):
                return {"ok": False, "message": "Mesh generation is already running."}
            start = str(req.get("start") or "front")
            if start not in ("front", "random"):
                return {"ok": False, "message": f"First points: 'front' or 'random', not {start!r}."}
            lost = 0.5 if req.get("lost") in (None, "") else min(1.0, max(0.0, float(req["lost"])))
            gone = self._too_much_lost(req.get("sets"), lost)
            if gone:
                return {"ok": False, "message": gone}
            name = None
            if req.get("name") is not None:                    # the viewer always gives one; without it nothing is saved
                try:
                    name = mesh_name(req["name"])
                except ValueError as e:
                    return {"ok": False, "message": str(e)}
            folder = self.mesh_folder(req.get("folder"))
            self._use_constraints(D, req)
            CANCEL.clear()
            job = {"running": True, "log": [], "progress": 0.0, "error": None, "done": False, "messages": [], "live": None,
                   "eta": None, "stage": "front" if start == "front" else "iterations", "t0": time.time(), "plan": None, "curve": []}
            self.job = job
        itmax = int(req.get("itmax", 100))
        collar = float(req.get("collar") or 0.5)
        cclean = bool(req.get("clean_constraints", True))

        clean, even = bool(req.get("clean", True)), bool(req.get("even"))
        qual = float(req.get("qual_tol") or 0.85)
        bc = req.get("bc", "none")

        def work():
            token = PROGRESS.start("/api/build/generate")
            expect = self._n_est[1] if getattr(self, "_n_est", None) and self._n_est[0] is S else S.estimate_nodes()
            if start == "front":
                PROGRESS.stage("Generating the mesh: points in rows from the shoreline and the constraints", expect)
            else:
                PROGRESS.stage("Generating the mesh: iterations", itmax)
            try:
                clock = {"iter": [], "used": 0, "nodes": 0, "start": time.time(), "front": None}

                def note(msg, kind="progress", at=None):
                    if msg.startswith("warning: "):
                        msg, kind = msg[9:], "warning"
                    job["log"].append(msg if kind == "progress" else f"{kind}: {msg}")
                    job["messages"].append({"kind": kind, "text": msg, **({"at": at} if at else {})})

                def rows(n):                                       # the front advances
                    job["live"] = {"laid": int(n), "expected": int(expect)}
                    plan.part(n / max(expect, 1))
                    job["eta"] = max(0, expect - n) * tail["front"] + expect * (itmax * tail["iteration"] + tail["final"] + (tail["clean"] if clean else 0.0) + (tail["even"] if even else 0.0))
                    PROGRESS.set_done(min(int(n), expect))

                def prog(it, n, msg):
                    if " points laid in rows from " in msg:
                        clock["laid"] = time.time()
                        plan.begin("forces")
                    elif msg.startswith("stopped a"):
                        plan.begin("triangles")
                    if not msg.startswith("iteration ") or "/" not in msg.split(":")[0]:      # the counts have their own line
                        note(msg)
                    else:
                        job["log"].append(msg)

                def step(it, n, elems, mean, lcl):
                    now = time.time()
                    if job["stage"] == "front":                   # the first iteration after it
                        clock["front"], clock["start"], job["stage"] = clock["laid"] - clock["start"], clock["laid"], "iterations"
                        PROGRESS.stage("Generating the mesh: iterations", itmax)
                    clock["iter"] = (clock["iter"] + [now])[-12:]
                    clock["used"], clock["nodes"], clock["last"] = it, n, now
                    plan.part(it / min(itmax, few) if it < few else it / itmax)
                    if it == few < itmax:                         # it may go on to the last one
                        plan.longer((now - clock["start"]) * itmax / it)
                    job["curve"].append([int(it), round(float(lcl), 4)])
                    T = clock["iter"]
                    per = (T[-1] - T[0]) / (len(T) - 1) if len(T) > 1 else now - clock["start"]
                    after = n * (tail["final"] + (tail["clean"] if clean else 0.0) + (tail["even"] if even else 0.0))
                    job["eta"] = (itmax - it) * per + after
                    job["live"] = {"iteration": it, "of": itmax, "nodes": int(n), "elements": int(elems), "quality": mean,
                                   "reached": lcl, "target": qual}
                    job["progress"] = min(1.0, it / max(itmax, 1))
                    PROGRESS.set_done(min(it, itmax))
                chosen = req.get("sets")
                said = []
                cset = self.chosen_constraints(D, S, None if chosen is None else [int(k) for k in chosen], collar, cclean, said, "apart" if req.get("meeting") == "apart" else "share")
                for s in said:
                    note(s, "warning" if "out of date" in s else "progress")
                tail = SPEED.rates(expect)[0]
                from .steps import FEW, Plan
                few = min(FEW[start], itmax)
                plan = job["plan"] = Plan([s for s, on in [(("rows", "Rows of points", expect * tail.get("front", 0.0)), start == "front"), (("forces", "Iterations", expect * tail["iteration"] * few), True),
                                                           (("triangles", "Triangles", expect * tail["final"]), True), (("even", "Evening out the connections", expect * tail["even"]), even),
                                                           (("worst", "Worst elements", expect * 1e-5), start == "front"), (("clean", "Cleaning", expect * tail["clean"]), clean),
                                                           (("save", "Checking and saving", expect * 2e-5), True)] if on])
                plan.begin("rows" if start == "front" else "forces")
                clock["start"] = time.time()
                from .forming import Forming
                forming = self.forming = Forming(D, S)
                mesh = MG.generate(D, S, max_nodes=10 ** 9 if getattr(D, "whole_globe", False) else 8_000_000, itmax=itmax, qual_tol=qual, progress=prog, collar=collar, constraints=cset, on_iteration=step,
                                   init=start, on_front=rows, lost=lost, on_points=forming.take)
                t_gen = time.time()
                halted = "iteration" if CANCEL.finish_requested() else None
                job["eta"], job["stage"] = (mesh.n_nodes * tail["clean"] if clean and not halted else None), "cleaning" if clean else "finishing"
                even_s = None
                if even and not halted:
                    from .. import regular as RG
                    plan.begin("even")
                    job["eta"], job["stage"] = mesh.n_nodes * (tail["even"] + (tail["clean"] if clean else 0.0)), "evening out the connections"
                    PROGRESS.stage("Evening out the connections: interior nodes with six neighbours", 60)
                    note("evening out the connections: small trials all over the mesh, each kept only where it is better")
                    mesh, f = RG.finish(mesh, D, S, 60, say=lambda rd, six, q, n: (PROGRESS.set_done(rd), plan.part(rd / 60)), short=RG.SHORT if start == "front" else 0.0)
                    even_s = time.time() - t_gen
                    if f:
                        note(f"interior nodes with six neighbours: {100 * f['six_before']:.0f}% before, {100 * f['six_after']:.0f}% now; mean quality "
                             f"{f['quality_before']:.3f} before, {f['quality_after']:.3f} now; {f['edge_moved']:,} boundary nodes spaced evenly along the shoreline and outline")
                    if CANCEL.finish_requested():
                        halted, even_s = "cleaning", None
                        note("stopped while evening out, as asked: what it had improved is kept")
                if start == "front" and not halted:
                    from ..pipeline import mend_worst
                    PROGRESS.stage("Improving the worst elements")
                    plan.begin("worst")
                    job["stage"] = "improving the worst elements"
                    mesh = mend_worst(mesh)
                    if CANCEL.finish_requested():
                        halted = "cleaning"
                n_seg = int(len(cset.segs)) + sum(len(w.segments()) for w in D.all_weirs() if w.ok)     # weir faces too
                n_gen = int(mesh.constraint_edges_present().sum()) if n_seg else 0
                cleaned = clean and not halted
                if cleaned:
                    from ..pipeline import improve
                    PROGRESS.stage("Cleaning the mesh: fixing invalid and poor elements, smoothing")
                    plan.begin("clean")
                    job["stage"] = "cleaning"
                    note("cleaning: fixing invalid and poor elements, smoothing")
                    mesh = improve(mesh, thresholds=self.thresholds).mesh
                    if CANCEL.finish_requested():
                        halted = "cleaning"
                        note("cleaning stopped as asked: what it had improved is kept")
                    note(f"cleaned: {mesh.n_nodes:,} nodes, {mesh.n_elems:,} elements")
                plan.begin("save")
                job["stage"] = "checking and saving"
                if start == "front" and not halted:
                    self._say_what_is_left(mesh, note)
                elif clean:
                    note("not cleaned, because generation was stopped early: Automatic improvement in stage 2 does the same")
                if clock["used"]:
                    SPEED.record(clock["nodes"], clock["used"], clock["last"] - clock["start"], t_gen - clock["last"],
                                 time.time() - t_gen - (even_s or 0.0) if cleaned and not halted else None, even_s, clock["front"])
                if n_seg:
                    n_end = int(mesh.constraint_edges_present().sum())
                    msg = f"constraint edges: {n_gen:,} of {n_seg:,} after generation"
                    if n_gen < n_seg:
                        msg += " (the rest could not be recovered by edge flips, or lay where elements were removed)"
                    if cleaned:
                        msg += f", {n_end:,} of {n_seg:,} after cleaning"
                        if n_end < n_gen:
                            msg += f" ({n_gen - n_end:,} removed by cleaning)"
                    note(msg)
                if len(cset.segs):                       # more than was allowed lost on the way: the earlier mesh stays
                    from ..constraints import check_kept, make_asked
                    e = mesh.constraints[mesh.constraint_edges_present()] if mesh.constraints is not None and len(mesh.constraints) else np.zeros((0, 2), np.int64)
                    P = D.from_lonlat(mesh.xy)
                    check_kept(make_asked(cset), P[e[:, 0]], P[e[:, 1]], lost, when="in the mesh")
                if len(cset.segs):                       # every kept constraint segment should be an element edge
                    from scipy.spatial import cKDTree
                    d, idx = cKDTree(mesh.xy).query(D.to_lonlat(cset.points))
                    ok = d < 1e-7
                    E = set(map(tuple, np.sort(mesh.edges, axis=1).tolist()))
                    sg = cset.segs[ok[cset.segs[:, 0]] & ok[cset.segs[:, 1]]]
                    present = np.array([tuple(sorted((int(idx[a]), int(idx[b])))) in E for a, b in cset.segs.tolist()], bool)
                    present &= ok[cset.segs[:, 0]] & ok[cset.segs[:, 1]]
                    have = int(present.sum())
                    if have < len(cset.segs):
                        note(f"{len(cset.segs) - have:,} constraint segments are not mesh edges: marked on the map", "warning")
                    miss = cset.segs[~present]
                    mll = D.to_lonlat(cset.points)
                    mm = lonlat_to_merc(mll[:, 0], mll[:, 1])
                    job["constraints"] = {"segments": int(len(cset.segs)), "edges": have,
                                          "missing": mm[miss].round(10).tolist() if len(miss) else []}
                if bc and bc != "none":
                    mesh, cnt = BC.make_bc(mesh, method="domain", domain=D)
                    note("boundaries: " + ", ".join(f"{v} {k}" for k, v in cnt.items() if v))
                mesh, again = self.heights_again(mesh, kinds=("weirs",))         # crests from surveyed points; the nodes' heights wait for the depths
                for t, well in again:
                    note(t, "info" if well else "warning")
                hist = [{"step": "generated", "time": time.strftime("%Y-%m-%d %H:%M"), "nodes": int(mesh.n_nodes),
                         "label": f"generated: {mesh.n_nodes:,} nodes (stop at {qual:g}, up to {itmax} iterations"
                                  + (f", stopped after iteration {clock['used']}" if halted == "iteration" else "") + (", cleaning stopped early" if halted == "cleaning" else ", cleaned" if cleaned else "") + (", boundaries made" if bc and bc != "none" else "") + ")",
                         "layers": [i for i, L in self.layers.items() if L.info.get("generated") and L.info.get("role") in ("prepared", "region", "edgefx")],
                         "inputs": sorted({j for i, L in self.layers.items() if L.info.get("generated") and L.info.get("role") in ("prepared", "region", "edgefx")
                                           for j in L.info.get("made_from", [])} | {i for d in D.data for L2 in d.nest.constraints
                                                                                    for i, L in self.layers.items() if L is L2}),
                         "names": {str(i): L.name for i, L in self.layers.items()}, "settings": self.build.get("made"),
                         "sets": [int(k) for k in (req.get("sets") if req.get("sets") is not None else
                                                   [r["nest"] for r in (self.build.get("csets") or {}).get("sets", []) if not self._cset_stale(r)])]}]
                path, saved = (self.path.parent if self.path else Path.home()) / "generated.14", False
                if name:
                    path = free_path(folder, name)
                    mesh.title = path.stem
                    try:
                        write_mesh(path, mesh, constraints=True)
                        saved = True
                        FILES.remember(path)
                        note(f"saved as {path}" + (f" ({name}.14 was there already)" if path.stem != name else ""))
                    except OSError as e:
                        note(f"the mesh is NOT saved: {path} could not be written ({e.strerror or e}). It is open here: use Save as", "warning")
                self.set_mesh(mesh, path, history=hist)
                self.generated_from = D
                n_warn = sum(m["kind"] == "warning" for m in job["messages"])
                end = (f"{'stopped while cleaning' if halted == 'cleaning' else 'stopped after iteration ' + str(clock['used']) if halted else 'done'}: {mesh.n_nodes:,} nodes, "
                       f"{mesh.n_elems:,} elements in {RV.duration(time.time() - job['t0'])}"
                       + (f", {n_warn} warning{'s' if n_warn != 1 else ''}" if n_warn else ""))
                note(end, "done")
                job["result"] = {"path": str(path), "saved": saved, "name": path.stem, "stopped": halted, "iterations": clock["used"],
                                 "warnings": n_warn, "message": end, "nodes": int(mesh.n_nodes), "elements": int(mesh.n_elems), "quality": float(np.mean(self.field("quality"))), "seconds": time.time() - job["t0"]}
                self.log.append(end)
                job["done"] = True
            except CANCEL.Cancelled:
                job["error"] = "stopped by the user; the mesh was not changed"
                job["cancelled"] = True
                job["messages"].append({"kind": "done", "text": "stopped: nothing was changed, the earlier mesh stays"})
            except Exception as exc:
                traceback.print_exc()
                DEBUG.error("mesh generation", exc, params=req)
                job["error"] = f"{type(exc).__name__}: {exc}"
                job["messages"].append({"kind": "error", "text": job["error"]})
            finally:
                CANCEL.clear()                       # a stop asked for as it ended must not reach the next action
                if job["plan"] is not None:
                    job["plan"].end()
                job["running"], job["eta"], self.forming = False, None, None
                PROGRESS.finish(token)
        threading.Thread(target=work, daemon=True).start()
        return {"ok": True, "message": "Mesh generation started."}

    def _too_much_lost(self, chosen, lost):
        """Why not to generate with these constraint sets: more of what they were made from is lost than allowed (None: go on)."""
        C = self.build.get("csets") or {}
        st, sets = C.get("stats") or {}, C.get("sets") or []
        if not sets or any(r.get("edited") for r in sets) or chosen is not None and not len(chosen) or not st.get("length") or st["length_kept"] >= (1 - lost) * st["length"]:
            return None
        rows = [f"{r['layer']} {100 * r['length_kept'] / r['length']:.0f}%" for r in C.get("per_layer") or [] if r.get("length")]
        return (f"Only {100 * st['length_kept'] / st['length']:.0f}% of the length of the constraint lines is kept in the constraint sets"
                + (f" ({', '.join(rows)})" if len(rows) > 1 else "") + f", and generation stops when more than {100 * lost:.0f}% is lost. Use smaller sizes where the lines are dense, "
                "or fewer lines, or change that limit in Generate mesh.")

    def _say_what_is_left(self, mesh, note, least=30.0):
        """How many elements still have a small angle, with where they are."""
        a = Q.element_angles(mesh).min(axis=1)
        k = np.flatnonzero(a < least)
        if not len(k):
            note(f"every angle of the mesh is at least {np.floor(a.min()):.0f} degrees" if len(a) else "no elements")
            return
        k = k[np.argsort(a[k])]
        X = mesh.corners(k[:2000])
        c = X.mean(axis=1)
        m = np.c_[lonlat_to_merc(c[:, 0], c[:, 1]), 4 * np.ptp(X[:, :, 0], axis=1) / 360]           # and how far around it to look
        note(f"{len(k):,} element{'s' if len(k) != 1 else ''} left with an angle under {least:.0f} degrees (the smallest {a.min():.0f})", at=m.round(10).tolist())

    def mesh_folder(self, folder=None):
        """Where a generated mesh is saved: the folder asked for, else the project's, else that of the open mesh or the
        folder last used, else the home folder."""
        for f in (clean_path(folder) if folder else None, self.project_path.parent if getattr(self, "project_path", None) else None,
                  self.path.parent if self.path else None):
            if f and Path(f).is_dir():
                return Path(f)
        return Path.home()

    def cores(self, req):
        """How many cores the work uses.  {cores: n} (0: all) sets it, for later sessions too; {compare: true} times a small job
        with 1, 2, 4, ... of them, and {compare: true, larger: true} one as large as suits this computer (`larger` in the answer, if there is one)."""
        out = {"ok": True}
        if req.get("compare"):
            if self.job and self.job["running"]:
                return {"ok": False, "message": "A mesh is being generated: compare when it has finished."}
            with self.lock:
                big = SPEED.larger() if req.get("larger") else None
                if req.get("larger") and big is None:
                    return {"ok": False, "message": "The larger test needs 4 cores and 4 GB of memory, or more."}
                out["runs"] = SPEED.compare(progress=lambda t: PROGRESS.stage("Trying " + t), **({"nodes": big["nodes"]} if big else {}))
        elif "cores" in req:
            try:
                PAR.set_cores(req["cores"], keep=True)
            except ValueError as e:
                return {"ok": False, "message": str(e)[0].upper() + str(e)[1:] + "."}
        return {**out, "cores": PAR.cores(), "available": PAR.available(), "all": PAR.kept() is None, "larger": SPEED.larger(None if req.get("larger") else out.get("runs"))}

    def build_time(self, req):
        """Before generating: the expected nodes and time for the current size function, and the file the mesh will be
        saved to (or why its name cannot be used)."""
        with self.lock:
            S = self.build.get("efx")
            out = {"ok": True, "nodes": None, "cores": PAR.cores()}
            try:
                p = free_path(self.mesh_folder(req.get("folder")), mesh_name(req.get("name")))
                out.update(path=str(p), folder=str(p.parent), file=p.name)
            except ValueError as e:
                out["name_error"] = str(e)
            if S is None:
                return out
            c = getattr(self, "_n_est", None)
            if c is None or c[0] is not S:
                c = self._n_est = (S, S.estimate_nodes())
        itmax = max(1, int(req.get("itmax") or 100))
        out.update(nodes=c[1], iterations=itmax, **SPEED.estimate(c[1], itmax, bool(req.get("clean", True)), bool(req.get("even")), req.get("start") != "random"))
        return out

    # -- whole-mesh operations (boundaries, remesh, extract, merge, Courant limit)
    def _replace_mesh(self, new, msg):
        self._push_undo()
        self.redo = []
        self.mesh = new.oriented()
        self.report = find_issues(self.mesh, self.thresholds)
        self.fields = {}
        self.version += 1
        self._full_prepare()
        self.log.append(msg)
        return {"ok": True, "changed": 1, "message": msg, "dirty": list(range(self.tree.n_leaves)), "reload": True}

    def _region_nodes(self, region):
        mask = self.region_mask(region, 0)
        nodes = np.zeros(self.mesh.n_nodes, bool)
        nodes[self.mesh.tri[mask].ravel()] = True
        return nodes

    def boundaries(self, req):
        with self.lock:
            m = self.mesh
            n = m.n_nodes
            if getattr(self, "_bc_force", None) is None or len(self._bc_force[0]) != n:
                self._bc_force = (np.zeros(n, bool), np.zeros(n, bool))
            fo, fl = self._bc_force
            if req.get("mark") in ("ocean", "land") and req.get("region"):
                sel = self._region_nodes(req["region"])
                if req["mark"] == "ocean":
                    fo |= sel
                    fl &= ~sel
                else:
                    fl |= sel
                    fo &= ~sel
            if req.get("clear_marks"):
                fo[:] = False
                fl[:] = False
            method = req.get("method", "depth")
            dom = getattr(self, "generated_from", None) if method == "domain" else None
            if method == "domain" and dom is None:
                return {"ok": False, "message": "This mesh was not generated here: use the depth method."}
            if method == "depth" and m.depth is None:
                return {"ok": False, "message": "The mesh has no depths: interpolate bathymetry first, or use the outline method."}
            lost = len(RV.river_boundaries(m))
            new, cnt = BC.make_bc(m, method=method, depth=float(req.get("depth") or 10.0), domain=dom,
                                  force_ocean=fo, force_land=fl)
            msg = "boundaries: " + ", ".join(f"{v} {k}" for k, v in cnt.items() if v) if any(cnt.values()) else "no boundaries found"
            if lost:
                msg += f"; {lost} river{'s and their' if lost != 1 else ' and its'} discharge replaced: Undo brings them back"
            res = self._replace_mesh(new, msg)
            res["layers"] = self._bc_layers()
            res["counts"] = cnt
            return res

    # -- boundaries set by clicking a start and an end node
    def _bc_cache(self):
        """Boundary loops (kept while the elements are the same), and the snapping tree and edge types (per
        version)."""
        tri = self.mesh.tri
        tkey = (id(tri), tri.shape, self.mesh.n_nodes)
        c = getattr(self, "_bcc", None)
        if c is None or c["tkey"] != tkey:
            loops = BC.ordered_loops(self.mesh)
            c = {"tkey": tkey, "version": None, "loops": loops,
                 "bn": np.concatenate([l[0] for l in loops]) if loops else np.zeros(0, np.int64)}
            self._bcc = c
        if c["version"] != self.version:
            from scipy.spatial import cKDTree
            c["tree"] = cKDTree(self.merc[c["bn"]]) if len(c["bn"]) else None
            c["codes"] = BC.loop_codes(self.mesh, c["loops"])
            c["version"] = self.version
        return c

    def bc_snap(self, x, y, r):
        with self.lock:
            c = self._bc_cache()
            if c["tree"] is None:
                return {"ok": False, "message": "The mesh has no boundary."}
            d, j = c["tree"].query([x, y])
            if d > r:
                return {"ok": False, "message": "Click on the boundary (zoom in if it is hard to hit)."}
            v = int(c["bn"][j])
            # the type of the boundary edges at this node
            names = []
            for (nodes, _), code in zip(c["loops"], c["codes"]):
                k = np.flatnonzero(nodes == v)
                if len(k):
                    names = sorted({BC._code_name(int(code[k[0]])), BC._code_name(int(code[k[0] - 1]))})
                    break
            return {"ok": True, "node": v, "id": v + 1, "merc": [float(t) for t in self.merc[v]], "types": names}

    def bc_path(self, req):
        with self.lock:
            c = self._bc_cache()
            p = BC.boundary_path(self.mesh, int(req["start"]), int(req["end"]), bool(req.get("other_way")), c["loops"])
            if not p["ok"]:
                return p
            seq = p["nodes"]
            step = max(1, len(seq) // 20000)                 # enough points to draw
            pts = self.merc[np.r_[seq[::step], seq[-1]]]
            return {"ok": True, "merc": pts.round(9).tolist(), "edges": int(len(p["edges"])), "length": p["length"],
                    "other_length": p["other_length"], "whole": p["whole"], "outer": p["outer"]}

    def bc_assign(self, req):
        with self.lock:
            t0 = time.time()
            loops = self._bc_cache()["loops"]
            if req.get("fill"):
                new, info = BC.fill_unlabelled(self.mesh, loops)
                what = f"{info['edges']:,} boundary edges without a type made land (mainland outside, island inside)"
            else:
                kind = req.get("type", "ocean")
                new, info = BC.assign_boundary(self.mesh, int(req["start"]), int(req["end"]), kind, bool(req.get("other_way")), loops)
                if not info.get("ok"):
                    return info
                label = {"ocean": "ocean (open, type 0)", "mainland": "mainland (type 20)", "island": "island (type 21)",
                         "river": "river (normal flux, type 22)", "none": "no type"}[kind]
                what = f"{info['edges']:,} boundary edges ({info['length'] / 1000:.2f} km) set to {label}"
            cnt = info["counts"]
            msg = what + "; now " + ", ".join(f"{v:,} {k}" for k, v in cnt.items() if v) + f" ({time.time() - t0:.1f} s)"
            # topology is unchanged: swap the mesh without preparing the drawing again
            self._push_undo()
            self.mesh = new
            self._bcc["tkey"] = (id(new.tri), new.tri.shape, new.n_nodes)      # same loops
            self.version += 1
            self.log.append(msg)
            return {"ok": True, "changed": 1, "message": msg, "counts": cnt, "layers": self._bc_layers(), "light": True}

    # -- rivers: discharge per river boundary, for fort.20
    def rivers_info(self, req=None):
        """Every river boundary (fort.14's order) with its discharge, thinned for plotting, and what stops it from
        being written for the run start to end (when given)."""
        req = req or {}
        with self.lock:
            m = self.mesh
            try:
                run = (RV.seconds(req["start"]), RV.seconds(req["end"])) if req.get("start") and req.get("end") else None
            except ValueError:
                run = None
            out = []
            for i in RV.river_boundaries(m):
                b, f = m.boundaries[i], m.boundaries[i].flow
                dry = RV.dry_nodes(m, b) if m.depth is not None else np.zeros(0, np.int64)
                probs = []
                if m.depth is None:
                    probs.append("the mesh has no depths yet")
                elif len(dry):
                    probs.append(f"{len(dry):,} node{'s' if len(dry) != 1 else ''} with a depth of zero or less")
                if b.ibtype == 32:
                    probs.append("type 32 also needs water levels, which are not supported here; use River (type 22)")
                p = RV.flow_problem(f, *run) if run and run[1] > run[0] else ("has no discharge" if f is None else None)
                if p:
                    probs.append(p)
                r = {"index": i, "name": RV.river_name(m, i), "nodes": int(len(b.nodes)), "ibtype": int(b.ibtype),
                     "length": float(BC._edge_m(m, b.nodes[:-1], b.nodes[1:]).sum()), "problems": probs, "flow": None,
                     "area": float(RV.node_shares(m, b)[2].sum()) if m.depth is not None and not len(dry) and len(b.nodes) > 1 else None,
                     "dry": self.merc[dry[:500]].round(12).tolist()}
                if f is not None:
                    q, t = np.asarray(f["q"], float), f["times"]
                    r["flow"] = {"constant": t is None, "source": f["source"], "min": float(q.min()), "max": float(q.max()),
                                 "mean": float(q.mean() if t is None else np.sum(0.5 * (q[1:] + q[:-1]) * np.diff(t)) / (t[-1] - t[0]))}
                    if t is not None:
                        k = _thin_series(q, 400)
                        r["flow"].update(n=int(len(q)), start=RV.when(t[0]), end=RV.when(t[-1]), step=RV.duration(RV.series_step(f)),
                                         t=t[k].tolist(), q=q[k].tolist())
                        if len(q) <= 2000 and req.get("rows") == i:
                            r["flow"]["text"] = "\n".join(f"{RV.when(a)}, {v:.10g}" for a, v in zip(t, q))
                out.append(r)
            return {"ok": True, "version": self.version, "rivers": out, "run": run}

    def _set_flows(self, flows, msg):
        new = RV.set_flow(self.mesh, flows)
        self._push_undo()
        self.mesh = new
        self.version += 1
        self.log.append(msg)
        return {"ok": True, "changed": 1, "message": msg, "light": True}

    def river_set(self, req):
        """Name a river (index, with the version it was listed at) and/or give it a constant discharge, a typed series
        (text) or none (clear)."""
        with self.lock:
            if req.get("version") != self.version:
                return {"ok": False, "changed_since": True, "message": "The mesh changed since the rivers were listed: try again."}
            i = int(req["index"])
            if i not in RV.river_boundaries(self.mesh):
                return {"ok": False, "message": "That boundary is not a river."}
            f = self.mesh.boundaries[i].flow
            name = " ".join(str(req.get("name") or "").split())[:60] or (f or {}).get("name") or RV.river_name(self.mesh, i)
            try:
                if req.get("clear"):
                    return self._set_flows({i: None}, f"{name}: discharge removed")
                if req.get("text") is not None:
                    r = RV.read_series(text=str(req["text"]))
                    if r["q"].shape[1] != 1:
                        raise ValueError("give one discharge per line")
                    f = RV.make_flow(r["q"][:, 0], r["times"], name, "typed")
                    what = f"{len(f['q']):,} times from {RV.when(f['times'][0])} to {RV.when(f['times'][-1])}"
                elif req.get("q") not in (None, ""):
                    f = RV.make_flow(float(req["q"]), None, name)
                    what = f"{f['q'][0]:,.6g} m3/s"
                elif f is not None:
                    f, what = {**f, "name": name}, "renamed"
                else:
                    return {"ok": False, "message": "Give the river a discharge first."}
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            return self._set_flows({i: f}, f"{name}: {what}")

    def rivers_read(self, req):
        """What a table of discharge holds: its columns, times and range, to match them to rivers."""
        try:
            r = RV.read_series(clean_path(req["path"]))
        except (ValueError, OSError) as e:
            return {"ok": False, "message": str(e)}
        q = r["q"]
        cols = []
        for k, nm in enumerate(r["names"]):
            v = q[:, k][np.isfinite(q[:, k])]
            cols.append({"name": nm, "min": float(v.min()) if len(v) else None, "max": float(v.max()) if len(v) else None,
                         "missing": int(len(q) - len(v))})
        return {"ok": True, "path": req["path"], "columns": cols, "times": int(len(q)), "start": RV.when(r["times"].min()),
                "end": RV.when(r["times"].max()), "source": r["source"]}

    def rivers_assign(self, req):
        """Give rivers the columns of a table: match = {river index: column number}; one undo step."""
        with self.lock:
            if req.get("version") != self.version:
                return {"ok": False, "changed_since": True, "message": "The mesh changed since the rivers were listed: try again."}
            try:
                r = RV.read_series(clean_path(req["path"]))
                flows, said = {}, []
                for i, k in (req.get("match") or {}).items():
                    i, k = int(i), int(k)
                    if not 0 <= k < r["q"].shape[1] or i not in RV.river_boundaries(self.mesh):
                        raise ValueError("no such river or column")
                    old = self.mesh.boundaries[i].flow
                    named = not r["names"][k].startswith("column ")
                    nm = (old or {}).get("name") or (r["names"][k] if named else RV.river_name(self.mesh, i))
                    miss = int((~np.isfinite(r["q"][:, k])).sum())
                    flows[i] = RV.make_flow(r["q"][:, k], r["times"], nm, r["source"] + f", {r['names'][k]}")
                    said.append(nm + (f" ({miss:,} missing values filled between their neighbours)" if miss else ""))
            except (ValueError, OSError) as e:
                return {"ok": False, "message": str(e)}
            if not flows:
                return {"ok": False, "message": "Choose a column for at least one river."}
            return self._set_flows(flows, f"discharge from {r['source']}: " + ", ".join(said))

    # -- labelled boundaries: list, find on the map, delete
    LIST_LIMIT = 200

    def bc_list(self, req):
        """The labelled boundaries, longest first within each type (at most `limit` rows per type), with counts
        and the mesh version the indexes belong to; with index=i, that boundary's line on the map instead."""
        with self.lock:
            m = self.mesh
            if "index" in req:
                i = int(req["index"])
                if req.get("version") != self.version or not 0 <= i < len(m.boundaries):
                    return {"ok": False, "changed_since": True, "message": "The mesh changed: the list was read again."}
                return {"ok": True, "index": i, "lines": self._bc_lines(m.boundaries[i])}
            rows = BC.list_strings(m)
            counts, out = {}, []
            lim = int(req.get("limit") or self.LIST_LIMIT)
            for t in BC.STRING_TYPES:
                rt = sorted((r for r in rows if r["type"] == t), key=lambda r: -r["length"])
                if rt:
                    counts[t] = len(rt)
                    out += rt[:lim]
            return {"ok": True, "version": self.version, "counts": counts, "rows": out}

    def _bc_lines(self, b):
        """One boundary as map lines (both faces for a weir), thinned to 20,000 points."""
        out = []
        for s in ([b.nodes] if b.back is None else [b.nodes, b.back]):
            step = max(1, len(s) // 20000)
            k = np.arange(0, len(s), step)
            out.append(self.merc[s[k if k[-1] == len(s) - 1 else np.r_[k, len(s) - 1]]].round(9).tolist())
        return out

    def bc_at(self, req):
        """The labelled boundary nearest a map point, within r."""
        with self.lock:
            m, p = self.mesh, np.array([float(req["x"]), float(req["y"])])
            c = getattr(self, "_bc_segs", None)
            if c is None or c[0] != self.version:
                A, B, I = [], [], []
                for i, b in enumerate(m.boundaries):
                    for s in ([b.nodes] if b.back is None else [b.nodes, b.back]):
                        A.append(s[:-1]); B.append(s[1:]); I.append(np.full(max(len(s) - 1, 0), i))
                cat = lambda x: np.concatenate(x) if x else np.zeros(0, np.int64)
                c = self._bc_segs = (self.version, cat(A), cat(B), cat(I))
            _, A, B, I = c
            if not len(I):
                return {"ok": False, "message": "The mesh has no labelled boundaries."}
            a, ab = self.merc[A], self.merc[B] - self.merc[A]
            t = np.clip(((p - a) * ab).sum(1) / np.maximum((ab * ab).sum(1), 1e-300), 0, 1)
            d = np.hypot(*(a + t[:, None] * ab - p).T)
            k = int(np.argmin(d))
            if d[k] > float(req.get("r", 1e-6)):
                return {"ok": False, "message": "Click on a labelled boundary (zoom in if it is hard to hit)."}
            i = int(I[k])
            b = m.boundaries[i]
            return {"ok": True, "index": i, "version": self.version, "type": BC.string_type(b),
                    "nodes": int(len(b.all_nodes())), "lines": self._bc_lines(b)}

    def bc_delete(self, req):
        """Delete labels: index (with the version it was listed at), type, or all (weirs too when asked).  One undo
        step; nodes and elements stay."""
        with self.lock:
            if "index" in req:
                if req.get("version") != self.version:
                    return {"ok": False, "changed_since": True, "message": "The mesh changed since the list was read: choose the boundary again."}
                which = [int(req["index"])]
            else:
                which = str(req.get("type") or "all")
            try:
                new, gone = BC.delete_strings(self.mesh, which, bool(req.get("weirs")))
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            if not gone:
                return {"ok": False, "message": "There are no such boundaries to delete."}
            loops = self._bc_cache()["loops"]
            self._push_undo()
            self.mesh = new
            self._bcc["tkey"] = (id(new.tri), new.tri.shape, new.n_nodes)      # same loops
            self.version += 1
            plural = lambda n, t: (f"{n:,} weir" if t == "weir" else f"{n:,} {t}" if t == "node string" else f"{n:,} {t} boundar") \
                + (("s" if n > 1 else "") if t in ("weir", "node string") else ("ies" if n > 1 else "y"))
            msg = "deleted " + ", ".join(plural(n, t) for t, n in gone.items()) + " (labels only; the mesh is unchanged)"
            self.log.append(msg)
            return {"ok": True, "changed": 1, "message": msg, "deleted": gone, "counts": BC.boundary_counts(new, loops),
                    "layers": self._bc_layers(), "light": True}

    def _bc_layers(self):
        """Line layers showing the boundary strings (open, mainland, island, river, weir)."""
        self._drop_generated(("bc",))
        m = self.mesh
        groups = {"open boundaries": [], "mainland boundaries": [], "island boundaries": [], "river boundaries": [], "weirs": []}
        for b in m.boundaries:
            if b.back is not None:
                for a, c in zip(b.nodes, b.back):
                    groups["weirs"].append(m.xy[[a, c]])
                groups["weirs"] += [m.xy[b.nodes], m.xy[b.back]]
                continue
            t = BC.string_type(b)
            key = f"{t} boundaries" if f"{t} boundaries" in groups else "mainland boundaries"
            groups[key].append(m.xy[b.nodes])
        out = []
        colours = {"open boundaries": "cyan", "mainland boundaries": "orange", "island boundaries": "yellow",
                   "river boundaries": "#2f6fd6", "weirs": "magenta"}
        for name, parts in groups.items():
            if not parts:
                continue
            L = G.LineLayer(name, "", G.CRS.geographic(), parts, [False] * len(parts), [f"{len(parts)} string(s)"])
            info = self._register_layer(L, role="bc")
            info["generated"] = L.info["generated"] = True      # kept on the stored info too, for a page reload
            info["colour"] = L.info["colour"] = colours[name]
            L.generated = "bc"
            out.append(info)
        return out

    # -- patches (Edit by hand): fill empty space and/or remesh a drawn area, previewed then accepted
    def patch_area(self, req):
        """Preview (default) or accept (accept=true, the preview just shown) a patch in a drawn polygon (map
        coordinates): mode fill / remesh / both; size 'sizefx' (the size function, when built), 'neighbours' or a
        number of metres.  Above 20,000 elements it answers large=N until allow_large=true."""
        with self.lock:
            m = self.mesh
            if m is None:
                return {"ok": False, "message": "No mesh to patch."}
            if req.get("accept"):
                pend = getattr(self, "_patch_pending", None)
                if pend is None or pend["version"] != self.version:
                    return {"ok": False, "message": "Preview the patch again: the mesh changed since."}
                self._patch_pending = None
                if pend["area"] is not None:
                    return self._patch_put(pend["area"], pend["mesh"], pend["message"])
                res = self._replace_mesh(pend["mesh"], pend["message"])
                res["message"] = pend["message"]
                return res
            if req.get("discard"):
                self._patch_pending = None
                return {"ok": True, "changed": 0}
            reg = req.get("region") or {}
            if reg.get("type") != "polygon" or len(reg.get("coords") or []) < 3:
                return {"ok": False, "message": "Draw a polygon or box first."}
            poly = self.view.from_merc(np.array(reg["coords"], float))
            mode = req.get("mode") or "both"
            size_req = req.get("size", "sizefx")
            D, S = self.build.get("domain"), self.build.get("efx")
            to_ll = (lambda xy: np.asarray(xy, float)) if m.geographic else (lambda xy: self.view.lonlat(np.asarray(xy, float)))
            size_fn, size, note = None, None, ""
            if size_req == "sizefx":
                if S is not None:
                    size_fn = lambda ll: self.intended_size_lonlat(ll, inside_only=False)
                else:
                    note = " (no size function built: sizes from the neighbouring elements)"
            elif size_req not in (None, "", "neighbours"):
                size = float(size_req)
            ll_to_mesh = None
            if not m.geographic:
                mc = mesh_crs(self.view)
                if mc is not None:
                    ll_to_mesh = lambda ll: mc.from_lonlat(ll[:, 0], ll[:, 1])
                elif size_fn is not None or D is not None:
                    note += " (the mesh's coordinate system is not known: the meshing boundary and size function are not used)"
                    size_fn = None
            t0 = time.time()
            run = lambda mesh, labels: MO.patch(mesh, poly, mode=mode, size=size, size_fn=size_fn, domain=D, allow_large=bool(req.get("allow_large")),
                                                mesh_to_ll=None if m.geographic or ll_to_mesh is None else to_ll, ll_to_mesh=ll_to_mesh, labels=labels)
            area = None
            try:
                got = self._patch_nearby(reg["coords"], lambda mesh: run(mesh, False)) if self._is_large() else None
                if got is not None:
                    area, r = got
                    m = area.mesh                                # from here on the piece of mesh round the patch
                else:
                    r = run(m, True)
            except ValueError as e:
                return {"ok": False, "message": str(e)}
            if r.info.get("large"):
                n = int(r.info["large"])
                return {"ok": False, "large": n, "message": f"This patch is large (about {n:,} elements); Generate mesh or a nest "
                                                           f"may suit it better. Go ahead?"}
            if not r.changed:
                return {"ok": False, "message": (r.info.get("message") or "nothing changed").capitalize()}
            new = r.mesh
            # depths of nodes that are new here, from the elevation models when there are any
            if new.depth is not None:
                from scipy.spatial import cKDTree
                members = self._dem_stack(None)
                mc = mesh_crs(self.view)
                if members and mc is not None:
                    d, _ = cKDTree(m.xy).query(new.xy)
                    nodes = np.flatnonzero(d > 0)
                    if len(nodes):
                        layer = G.RasterStack("the elevation model stack", members) if len(members) > 1 else members[0]
                        try:
                            new2, info = G.interp_depth(new, layer, mc, nodes, *getattr(self, "depth_method", ("linear", 1.0)), True, 0.0, -np.inf, np.inf, False, "ignore")
                            if info.get("set"):
                                new = new2
                                note += f"; depths of {info['set']:,} new nodes from the elevation models"
                        except Exception:
                            pass
            msg = (r.info.get("message") or "patch") + note + f" ({time.time() - t0:.1f} s)"
            self._patch_pending = {"version": self.version, "mesh": new, "message": msg, "area": area}
            n_kept = m.n_elems - int(r.info.get("removed", 0))
            tri = new.tri[n_kept:]
            mm = self.view.to_merc(new.xy)
            from ..operators import _quality
            q = _quality(MO._frame(new)[1], tri)
            cen = m.centroids()
            removed = []
            if r.info.get("removed"):
                removed = np.flatnonzero(points_in_polygon(cen, poly)).tolist()
            qa = _quality(MO._frame(m)[1], m.tri[removed]) if removed else np.zeros(0)
            if area is not None:
                removed_full = area.elems[removed].tolist()
            return {"ok": True, "changed": 0, "preview": True, "message": msg, "mode": r.info.get("mode", mode),
                    "tris": mm[tri].round(10).reshape(-1, 6).tolist(), "q": q.round(3).tolist(), "removed": removed if area is None else removed_full,
                    "added": int(len(tri)), "n_removed": int(r.info.get("removed", 0)),
                    "q_before": [float(qa.min()), float(qa.mean())] if len(qa) else None,
                    "q_after": [float(q.min()), float(q.mean())] if len(q) else None}

    def mesh_op(self, req):
        with self.lock:
            op = req.get("op")
            m = self.mesh
            t0 = time.time()
            poly = None
            if req.get("region") and req["region"].get("type") == "polygon":
                poly = self.view.from_merc(np.array(req["region"]["coords"], float))
                poly = np.vstack([poly, poly[:1]])
            if op in ("remesh", "extract") and poly is None:
                return {"ok": False, "message": "Draw a polygon or box first (Select an area)."}
            if op == "remesh":                   # the same code as the Patch tool's Remesh
                h = req.get("h")
                run = lambda mesh, labels: MO.patch(mesh, poly, mode="remesh", size=None if h in (None, "") else float(h), max_elems=None, labels=labels)
                got = self._patch_nearby(req["region"]["coords"], lambda mesh: run(mesh, False)) if self._is_large() else None
                if got is not None and got[1].changed:
                    return self._patch_put(got[0], got[1].mesh, f"{got[1].info['message']} ({time.time() - t0:.1f} s)")
                r = run(m, True)
            elif op == "extract":
                r = MO.extract(m, poly, keep=req.get("keep", "inside"))
            elif op == "merge":
                other = read_mesh(clean_path(req["path"]))
                r = MO.merge(m, other, gap=float(req.get("gap") or 3.0))
            elif op == "courant":
                if m.depth is None:
                    return {"ok": False, "message": "The mesh has no depths: interpolate bathymetry first."}
                r = MO.bound_courant(m, dt=float(req["dt"]), cr_max=float(req.get("cr") or 0.5),
                                     coast=bool(req.get("coast", True)), max_turn=float(req.get("turn") or 25))
            elif op == "timestep":
                if self._real_depth(m) is None:
                    return {"ok": False, "message": "The mesh has no depths: interpolate bathymetry first."}
                from .. import timestep as TS
                r = TS.mend(m, float(req["dt"]), float(req.get("cr") or TS.LIMIT), self.thresholds.velocity, coast=bool(req.get("coast", True)), max_turn=float(req.get("turn") or 25))
            elif op == "refine":                      # what is too coarse for the time step (coarse.py): all of it, or the place an element is in
                if self._real_depth(m) is None:
                    return {"ok": False, "message": "The mesh has no depths: interpolate bathymetry first."}
                r = self._refine(m, req)
                if isinstance(r, dict):
                    return r
            else:
                return {"ok": False, "message": f"unknown operation {op}"}
            if not r.changed:
                return {"ok": False, "message": r.info.get("message", "nothing changed")}
            msg = r.info.get("message") or f"{op}: {r.changed:,} changes"
            if op == "courant":
                cr = Q.courant_number(r.mesh, float(req["dt"]))
                over = int((cr > float(req.get("cr") or 0.5)).sum())
                msg = (f"Courant limit: {r.changed:,} edges collapsed ({r.info.get('coastal', 0):,} along the coast), "
                       f"{m.n_nodes:,} -> {r.mesh.n_nodes:,} nodes; {over:,} nodes still over the limit "
                       f"(largest {np.nanmax(cr):.2f}: sharp corners, fixed nodes and narrow places)")
            return self._replace_mesh(r.mesh, f"{msg} ({time.time() - t0:.1f} s)")

    # -- nested meshes merged into the current mesh (OceanMesh2D plus), with blend zones
    def _ll(self, xy, geographic):
        if geographic:
            return np.asarray(xy, float)
        ll = self.view.lonlat(np.asarray(xy, float))
        if ll is None:
            raise ValueError("the mesh has no coordinate system: say which it is in first")
        return ll

    def _merc_loops(self, loops, geographic):
        out = []
        for l in loops:
            ll = self._ll(l, geographic)
            out.append(lonlat_to_merc(ll[:, 0], ll[:, 1]).round(12).tolist())
        return out

    def display_mask(self, req):
        """Hide a line layer inside the nests that do not use it (a shoreline assigned to other nests): each
        segment belongs to the finest nest whose outline contains its middle; it is drawn when that nest uses the
        layer, or when no nest contains it.  req: {id, nests: [{outline: layer id | 'extent', uses: bool}]}."""
        with self.lock:
            L = self.layers.get(int(req["id"]))
            if L is None or L.kind != "lines" or not hasattr(L, "_seg_mid"):
                return {"ok": False, "message": "not a line layer"}
            nests = req.get("nests") or []
            sig = json.dumps(nests, sort_keys=True)
            if sig == L._mask_sig:
                return {"ok": True, "changed": False, "hidden": int(getattr(L, "_hidden", 0))}
            M = L._seg_mid.astype(float)
            gov = np.full(len(M), -1)
            for k, n in enumerate(nests):
                o = n.get("outline")
                if o in (None, "", "extent"):
                    gov[:] = k
                    continue
                O = self.layers.get(int(o))
                rings = [np.asarray(q, float) for q, c in zip(getattr(O, "parts", []), getattr(O, "closed", [])) if len(q) >= 3] if O is not None else []
                if not rings:
                    continue
                allr = np.vstack(rings)
                lo, hi = allr.min(0), allr.max(0)
                cand = np.flatnonzero((M[:, 0] >= lo[0]) & (M[:, 0] <= hi[0]) & (M[:, 1] >= lo[1]) & (M[:, 1] <= hi[1]))
                if len(cand):
                    ins = ED.inpoly(M[cand], ED.ring_edges(rings))
                    gov[cand[ins]] = k
            uses = np.array([bool(n.get("uses", True)) for n in nests] + [True])
            show = uses[gov]                                   # gov -1 picks the last entry: shown
            full = np.frombuffer(L._payload_all, np.float32).reshape(-1, 4)
            L._payload = full[show].tobytes() if not show.all() else L._payload_all
            L._mask_sig, L._hidden = sig, int((~show).sum())
            return {"ok": True, "changed": True, "hidden": L._hidden, "shown": int(show.sum())}

    def nest_add(self, req):
        """Add a mesh file to the nest plan, drawn as a layer (its edges, or its outline when it is large)."""
        with self.lock:
            if self.mesh is None:
                return {"ok": False, "message": "Open or build the parent mesh first."}
            try:
                p = clean_path(req["path"])
                m = read_mesh(p).oriented()
            except (OSError, ValueError, KeyError) as e:
                return {"ok": False, "message": f"could not read the nest mesh: {e}"}
            if bool(m.geographic) != bool(self.mesh.geographic):
                return {"ok": False, "message": "The nest and the parent must both be in longitude/latitude, or both in the "
                                                "parent's projection: project one of them first."}
            self._nest_seq += 1
            sid = self._nest_seq
            from ..meshops import _loops_of
            loops = [m.xy[np.r_[l, l[:1]]] for l in _loops_of(m.tri)]
            if m.n_elems <= 150_000:
                e = m.edges
                parts = [p2 for p2 in m.xy[e]] + loops
                note = f"{m.n_nodes:,} nodes, {m.n_elems:,} elements (its edges)"
            else:
                parts = loops
                note = f"{m.n_nodes:,} nodes, {m.n_elems:,} elements (its outline: too many edges to draw)"
            parts = [self._ll(q, m.geographic) for q in parts]
            name = req.get("name") or f"nest {sid}: {Path(p).name}"
            L = G.LineLayer(name, str(p), G.CRS.geographic(), parts, [False] * len(parts), [note])
            info = self._register_layer(L, role="nestmesh")
            info["generated"] = L.info["generated"] = True
            info["colour"] = L.info["colour"] = ["#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf", "#8c564b"][(sid - 1) % 6]
            L.generated = "nestmesh"
            self.nest_plan[sid] = {"mesh": m, "path": str(p), "name": name, "layer": info["id"]}
            from ..quality import element_quality, element_size
            q, h = element_quality(m), element_size(m)
            return {"ok": True, "step": sid, "layer": info, "name": name, "nodes": m.n_nodes, "elements": m.n_elems,
                    "q_min": float(q.min()), "h_min": float(h.min()), "h_median": float(np.median(h))}

    def nest_remove(self, req):
        with self.lock:
            s = self.nest_plan.pop(int(req["step"]), None)
            if s is None:
                return {"ok": False, "message": "no such nest"}
            self.layers.pop(s["layer"], None)
            return {"ok": True, "layer": s["layer"]}

    def _plan_parent(self, upto, steps_before):
        """The mesh a step is merged into: the current mesh with the earlier steps merged (cached)."""
        m = self.mesh
        if not steps_before:
            return m
        sig = json.dumps([self.version, [[int(s["step"]), s.get("settings") or {}] for s in steps_before]], sort_keys=True)
        cache = getattr(self, "_plan_cache", None)
        if cache and cache[0] == sig:
            return cache[1]
        for st in steps_before:
            r = MO.merge(m, self.nest_plan[int(st["step"])]["mesh"], **self._merge_opts(self._zone_to_mesh(st.get("settings"))))
            m = r.mesh
        self._plan_cache = (sig, m)          # adjusting a later step does not merge the earlier ones again
        return m

    @staticmethod
    def _merge_opts(s):
        s = dict(s or {})
        num = lambda k, d=None: d if s.get(k) in (None, "") else float(s[k])
        o = {"gap": num("gap", 3.0), "width_m": num("width_m"), "lock": num("lock", 2.0), "lock_m": num("lock_m"),
             "grade": num("grade", 0.15), "smooth": int(num("smooth", 6))}
        if s.get("zone"):
            o["zone"] = np.asarray(s["zone"], float)
        return o

    def _zone_to_mesh(self, settings):
        """A drawn zone polygon comes in map coordinates; merge wants mesh coordinates."""
        s = dict(settings or {})
        if s.get("zone_merc"):
            z = self.view.from_merc(np.asarray(s["zone_merc"], float))
            s["zone"] = np.vstack([z, z[:1]]).tolist()
        return s

    def nest_zone(self, req):
        """Outlines of a step's blend zone and lock line, to draw while its settings are adjusted."""
        with self.lock:
            st = self.nest_plan.get(int(req["step"]))
            if st is None:
                return {"ok": False, "message": "no such nest"}
            try:
                parent = self._plan_parent(int(req["step"]), req.get("before") or [])
                o = self._merge_opts(self._zone_to_mesh(req.get("settings")))
                o.pop("grade"); o.pop("smooth")
                z = MO.merge_zone(parent, st["mesh"], **o)
            except (ValueError, KeyError) as e:
                return {"ok": False, "message": str(e)}
            geo = parent.geographic
            return {"ok": True, "footprint": self._merc_loops(z["footprint"], geo), "zone": self._merc_loops(z["zone"], geo),
                    "lock": self._merc_loops(z["lock"], geo), "removed": z["removed"], "lock_m": z["lock_m"],
                    "how": z["how"], "nest_edge_m": z["nest_edge_m"]}

    def nest_preview(self, req, max_tris=200_000):
        """Merge one step without keeping it: the stitched elements near the zone (with their quality) and the
        report, to judge the settings."""
        with self.lock:
            st = self.nest_plan.get(int(req["step"]))
            if st is None:
                return {"ok": False, "message": "no such nest"}
            t0 = time.time()
            try:
                parent = self._plan_parent(int(req["step"]), req.get("before") or [])
                r = MO.merge(parent, st["mesh"], **self._merge_opts(self._zone_to_mesh(req.get("settings"))))
            except (ValueError, KeyError) as e:
                return {"ok": False, "message": str(e)}
            if not r.changed:
                return {"ok": False, "message": r.info.get("message", "nothing merged")}
            out = r.mesh
            o = self._merge_opts(self._zone_to_mesh(req.get("settings")))
            z = MO.merge_zone(parent, st["mesh"], **{k: v for k, v in o.items() if k not in ("grade", "smooth")})
            from ..patch import points_in_polygon
            ll_out = self._ll(out.xy, out.geographic)
            cen = ll_out[out.tri].mean(axis=1)
            near = np.zeros(out.n_elems, bool)
            for loop in z["lock"] or z["zone"]:
                near |= points_in_polygon(cen, self._ll(loop, out.geographic))
            idx = np.flatnonzero(near)[:max_tris]
            from ..quality import element_quality
            q = element_quality(out)
            m = lonlat_to_merc(ll_out[:, 0], ll_out[:, 1])
            tris = m[out.tri[idx]].round(12).tolist()
            from ..quality import element_quality as EQ
            qin = min(float(EQ(parent).min()), float(EQ(st["mesh"]).min()))
            hist = np.histogram(q[idx], bins=20, range=(0, 1))[0].tolist() if len(idx) else []
            return {"ok": True, "triangles": tris, "quality": q[idx].round(4).tolist(), "hist": hist,
                    "inputs_min_quality": qin, **{k: v for k, v in r.info.items() if k != "message"},
                    "message": r.info["message"] + f" (preview, {time.time() - t0:.1f} s)"}

    def nest_merge_all(self, req):
        """Merge the plan's steps in order into the current mesh, as one undo step."""
        with self.lock:
            steps = req.get("steps") or [{"step": k} for k in self.nest_plan]
            if not steps:
                return {"ok": False, "message": "Add nest meshes to the plan first."}
            t0 = time.time()
            m, reports = self.mesh, []
            for k, st in enumerate(steps):
                s = self.nest_plan.get(int(st["step"]))
                if s is None:
                    return {"ok": False, "message": f"step {st['step']} is not in the plan"}
                _stop_check_safe()
                r = MO.merge(m, s["mesh"], **self._merge_opts(self._zone_to_mesh(st.get("settings"))))
                if not r.changed:
                    return {"ok": False, "message": f"{s['name']}: {r.info.get('message')}"}
                reports.append({"name": s["name"], **{x: y for x, y in r.info.items()}})
                m = r.mesh
            lines = [f"{i + 1}. {rp['name']}: {rp['message']}" for i, rp in enumerate(reports)]
            out = self._replace_mesh(m, f"merged {len(reports)} nest mesh(es) in order ({time.time() - t0:.1f} s): " + " | ".join(lines))
            out["steps"] = reports
            return out

    def open_mesh(self, path):
        p = clean_path(path)
        mesh = read_mesh(p)
        self.set_mesh(mesh, p)
        self.generated_from = None
        FILES.remember(p)
        msg = f"opened {p} ({mesh.n_nodes:,} nodes)"
        self.log.append(msg)
        return {"ok": True, "message": msg}

    # -- node moves (incremental)
    def move_node(self, req):
        with self.lock:
            t0 = time.time()
            m = self.mesh
            nodes = [int(v) for v in (req.get("nodes") or [req["node"]])]
            tm = np.array(req.get("targets") or [[req["x"], req["y"]]], float)
            targets = self.view.from_merc(tm)
            if self._is_large():
                r = self._finish(self._locally(self._near(nodes), lambda c, area: c.move_node({**req, "nodes": self._local_ids(area, nodes), "targets": tm.tolist()})),
                                 t0, lambda r, of: nodes[0])
                if r is not None:
                    return r
            new, info = O.move_nodes(m, nodes, targets, min_quality=float(req.get("min_quality", 0.0)),
                                     allow_boundary=bool(req.get("allow_boundary", False)),
                                     resample=bool(req.get("resample", True)),
                                     require_improvement=bool(req.get("require_improvement", False)))
            if info["moved"] == 0:
                if info["refused"]:
                    w0, m0, w1, m1 = next(iter(info["quality"].values()))
                    why = "it would not raise quality around the node; untick 'accept only improvements' to allow it"
                elif info["skipped"]:
                    why = "the node is locked (boundary, boundary string or fixed); tick 'allow boundary nodes' to move boundary nodes"
                else:
                    why = "no valid position in that direction"
                return {"ok": True, "changed": 0, "refused": bool(info["refused"]), "message": f"Not moved: {why}.",
                        "t": info["t"].tolist()}
            before = self.report.counts()
            self._push_undo()
            moved = np.array(nodes)[np.asarray(info["t"]) > 0]
            self.merc[moved] = self.view.to_merc(new.xy[moved])
            nflip = 0
            if req.get("auto_flip"):
                new, nflip, _ = O.flip_around(new, moved)
            self.mesh = new
            E = new.ring_elements(moved, 3 if nflip else 2)
            self.report = update_report(self.report, new, E)
            self._update_fields(E)
            dirty = sorted(set(self.chunk_of[E].tolist()))
            self._touch(dirty)
            self.version += 1
            after = self.report.counts()
            changed_cats = self._touched_categories(before, E)
            qa = info["quality"].get(int(moved[0]))
            qtxt = f"; worst quality {qa[0]:.3f} -> {qa[2]:.3f}, mean {qa[1]:.3f} -> {qa[3]:.3f}" if qa and len(moved) == 1 else ""
            msg = (f"moved {len(moved)} node(s) {100 * float(np.min(np.asarray(info['t'])[np.asarray(info['t']) > 0])):.0f}% of the way{qtxt}"
                   + (f", {nflip} edge flip(s) around it" if nflip else "") + f" in {1000 * (time.time() - t0):.0f} ms")
            self.log.append(msg)
            return {"ok": True, "changed": int(len(moved)), "message": msg, "dirty": dirty, "t": info["t"].tolist(),
                    "issue_changes": {k: [before.get(k, 0), after.get(k, 0)] for k in changed_cats if before.get(k, 0) != after.get(k, 0)},
                    "changed_categories": changed_cats,
                    "node": self.node_info(int(moved[0])) if len(moved) == 1 else None}

    # -- patch edits (incremental)
    def region_mask(self, region, rings):
        m = self.mesh
        kind = region.get("type", "all")
        if kind == "polygon":
            poly = self.view.from_merc(np.array(region["coords"], float))
            return select_elements(m, polygon=poly, rings=rings)
        if kind == "bbox":
            x0, y0, x1, y1 = region["coords"]
            poly = self.view.from_merc(np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], float))
            return select_elements(m, polygon=poly, rings=rings)
        if kind == "issues":
            cats = region.get("categories") or [k for k, v in self.report.issues.items() if v.count]
            mask = self.report.element_mask(m, cats)
            if region.get("bbox"):
                x0, y0, x1, y1 = region["bbox"]
                c = self._tri_merc(m.tri).mean(axis=1)
                mask &= (c[:, 0] >= x0) & (c[:, 0] <= x1) & (c[:, 1] >= y0) & (c[:, 1] <= y1)
            return select_elements(m, elements=mask, rings=rings)
        if kind == "elements":
            return select_elements(m, elements=np.asarray(region["index"], np.int64), rings=rings)
        return np.ones(m.n_elems, bool)

    def run(self, req):
        with self.lock:
            t0 = time.time()
            m = self.mesh
            rings = int(req.get("rings", 2))
            mask = self.region_mask(req.get("region", {"type": "all"}), rings)
            if not mask.any():
                return {"ok": False, "message": "The selection contains no elements."}
            if self._is_large() and int(mask.sum()) <= A.MOST:
                E = np.flatnonzero(mask)
                r = self._finish(self._locally(E, lambda c, area: c.run({**req, "region": {"type": "elements", "index": np.searchsorted(area.elems, E)}, "rings": 0})), t0)
                if r is not None:
                    return r
            before = self.report.counts()
            th = Thresholds(**{**asdict(self.thresholds), **req.get("thresholds", {})})
            detail = ""
            if req.get("mode") == "climb":
                ops = req.get("ops") or list(DEFAULT_SEQUENCE)
                ops = [(o, (req.get("params") or {}).get(o, {})) for o in ops]
                res = improve(m, ops, elements=mask, rings=0, thresholds=th, objective=Objective(th),
                              max_rounds=int(req.get("max_rounds", 4)), strategy=req.get("strategy", "first"),
                              final_check=False)
                new, nm, em = res.mesh, res.node_map, res.elem_map
                changed = sum(s.changes for c in res.climbs for s in c.steps if s.accepted)
                detail = "\n\n".join(c.table() for c in res.climbs[:5])
                label = f"hill climb ({len(ops)} operators) on {int(mask.sum()):,} elements"
            else:
                name = req["op"]
                params = {**O.OPERATORS[name][2], **(req.get("params") or {})}
                new, changed, nm, em = apply_on_region(m, name, mask, params, return_maps=True)
                label = f"{O.OPERATORS[name][1]} on {int(mask.sum()):,} elements"
            if changed == 0 or new is m or nm is None:
                return {"ok": True, "changed": 0, "message": f"{label}: nothing changed.", "seconds": time.time() - t0}
            facts = self._change_facts(m, new, nm, em)
            self._push_undo()
            dirty = self._after_patch(new, nm, em)
            after = self.report.counts()
            diff = {k: [before.get(k, 0), after.get(k, 0)] for k in set(before) | set(after) if before.get(k, 0) != after.get(k, 0)}
            msg = f"{label}: {changed:,} changes in {time.time() - t0:.1f} s"
            self.log.append(msg)
            return {"ok": True, "changed": changed, "message": msg, "issue_changes": diff, "dirty": dirty,
                    "changed_categories": self._touched_categories(before, self._last_E), "detail": detail,
                    "review": facts, "seconds": time.time() - t0}

    def _after_patch(self, new, nm, em, touched_old_nodes=None, boundary_changed=None):
        old = self.mesh
        changed = np.setdiff1d(np.arange(new.n_elems), em[em >= 0])
        removed = np.flatnonzero(em < 0)
        E = new.ring_elements(np.unique(new.tri[changed].ravel()), 1) if len(changed) else changed
        if touched_old_nodes is not None:
            tn = nm[np.asarray(touched_old_nodes, np.int64)]
            tn = tn[tn >= 0]
            if len(tn):
                E = np.union1d(E, new.ring_elements(tn, 2))
        # did the boundary change inside the edited region?  (compare boundary nodes there, by position)
        def bset(mesh, elems):
            if len(elems) == 0:
                return set()
            sub, es, nidx = mesh.local_submesh(elems)
            complete = np.isin(nidx, np.unique(mesh.tri[elems].ravel()))
            return set(map(tuple, np.round(mesh.xy[nidx[sub.boundary_nodes & complete]], 9).tolist()))
        if boundary_changed is None:
            boundary_changed = bset(old, removed) != bset(new, changed)
        self.mesh = new
        self.report = update_report(self.report, new, E, nm, em, recheck_global=boundary_changed)
        # positions: carry over, recompute for new and moved nodes
        merc = np.zeros((new.n_nodes, 2))
        ok = nm >= 0
        merc[nm[ok]] = self.merc[ok]
        nodes_new = np.unique(new.tri[changed].ravel())
        merc[nodes_new] = self.view.to_merc(new.xy[nodes_new])
        self.merc = merc
        # chunks: carry assignments over, assign the new elements
        chunk_of = np.zeros(new.n_elems, np.int64)
        okE = em >= 0
        chunk_of[em[okE]] = self.chunk_of[okE]
        if len(changed):
            chunk_of[changed] = self.tree.assign(self._tri_merc(new.tri[changed]).mean(axis=1))
        dirty = set(self.chunk_of[removed].tolist()) | set(chunk_of[E].tolist())
        self.chunk_of = chunk_of
        self.chunk_elems = [np.zeros(0, np.int64)] * self.tree.n_leaves
        self._rebuild_chunk_lists()
        self._update_fields(E, elem_map=em)
        dirty = sorted(dirty)
        self._touch(dirty)
        self.version += 1
        self._last_E = E
        return dirty

    def undo_redo(self, which):
        with self.lock:
            src, dst = (self.undo, self.redo) if which == "undo" else (self.redo, self.undo)
            if not src:
                return {"ok": False, "message": f"Nothing to {which}."}
            return self._flow_back(src, dst, lambda: self._undo_redo(which, src, dst))

    def _undo_redo(self, which, src, dst):
        with self.lock:
            if isinstance(src[-1][0], A.Change):
                return self._step(src, dst, which)
            self.mesh._f13_state = (dict(self.f13_meta), set(self.f13_default_set))
            dst.append((self.mesh, self.report))
            self.mesh, self.report = src.pop()
            if getattr(self.mesh, "_f13_state", None) is not None:
                self.f13_meta, self.f13_default_set = dict(self.mesh._f13_state[0]), set(self.mesh._f13_state[1])
            for k in [k for k in self.fields if k.startswith("f13")]:
                self.fields.pop(k)
            if hasattr(self.mesh, "crs_text") and (self.mesh.geographic != self.view.geographic or
                                                     (not self.mesh.geographic and self.mesh.crs_text != self.utm)):
                self.utm = self.mesh.crs_text               # undoing or redoing a projection
                self.view = ViewTransform(self.mesh.xy, self.mesh.geographic, self.utm)
            self.version += 1
            self.fields.pop("elevation", None)          # the depths may differ between the two meshes
            self._full_prepare()
            self.log.append(which)
            return {"ok": True, "message": which, "dirty": list(range(self.tree.n_leaves))}

    def set_thresholds(self, th):
        with self.lock:
            self.thresholds = Thresholds(**{**asdict(self.thresholds), **th})
            self.report = find_issues(self.mesh, self.thresholds)
            self.fields.pop("issues", None)
            self.fields.pop("courant", None)
            self.fields.pop("fine", None)
            self.fields.pop("timestep", None)
            self.version += 1
            return {"ok": True}

    def save(self, path, overwrite=False, renumber=False, fmt=None, constraints=True):
        """Save the mesh: by extension (.14/.grd/.gr3 ADCIRC, .2dm SMS, .msh WAVEWATCH III), or fmt 'schism'
        (hgrid.gr3 in the mesh's coordinates, plus hgrid.ll in longitude/latitude when it is projected)."""
        with self.lock:
            p = Path(path).expanduser()
            if p.exists() and not overwrite:
                return {"ok": False, "message": f"{p} exists; tick overwrite to replace it."}
            extra = ""
            if renumber:
                r = self.renumber()
                extra = f" ({r['message']})"
            if fmt == "schism" or p.suffix.lower() == ".msh":
                ll = self.mesh.xy if self.mesh.geographic else self.view.lonlat(self.mesh.xy)
                if p.suffix.lower() == ".msh" and ll is None:
                    return {"ok": False, "message": "WAVEWATCH III needs longitude/latitude: say which coordinate system the mesh is in first."}
            if fmt == "schism":
                llp = p.with_name("hgrid.ll") if p.name == "hgrid.gr3" else p.with_suffix(".ll")
                if not self.mesh.geographic and ll is not None and llp.exists() and not overwrite:
                    return {"ok": False, "message": f"{llp} exists; tick overwrite to replace it."}
                files, notes = write_mesh(p, self.mesh, fmt="schism", overwrite=overwrite,
                                          lonlat=None if self.mesh.geographic else ll)
                msg = "Saved SCHISM " + " and ".join(str(f) for f in files) + ("; " + "; ".join(notes) if notes else "")
            elif p.suffix.lower() == ".msh":
                write_mesh(p, self.mesh, overwrite=overwrite, lonlat=ll)
                msg = f"Saved WAVEWATCH III grid {p} (Gmsh, longitude/latitude, open boundary nodes as points)"
            else:
                write_mesh(p, self.mesh, overwrite=overwrite, constraints=constraints)
                self.done_save(p)
                msg = f"Saved {p}"
                if constraints and len(self.mesh.constraints):
                    from ..io import constraints_path
                    msg += f", with its {len(self.mesh.constraints):,} constraint edges in {constraints_path(p).name}"
            self.log.append(msg)
            FILES.remember(p)
            return {"ok": True, "message": msg + extra, "renumbered": bool(renumber)}


def _thin_series(q, n):
    """Indexes of at most about n points of a series that keep its shape: the ends, and each stretch's lowest and highest."""
    m = len(q)
    if m <= n:
        return np.arange(m)
    cuts = np.linspace(0, m, n // 2 + 1).astype(int)
    k = [a + f(q[a:b]) for a, b in zip(cuts[:-1], cuts[1:]) for f in (np.argmin, np.argmax)]
    return np.unique(np.r_[0, k, m - 1])


def _ranges_text(txt, n=3):
    rows = []
    for part in str(txt).replace("\n", ";").split(";"):
        vals = part.replace(",", " ").split()
        if not vals:
            continue
        if len(vals) != n:
            raise ValueError(f"each range needs {n} numbers: '{part.strip()}'")
        rows.append([float(v) for v in vals])
    return rows


def _num_or_ranges(v, default=0.0, n=3):
    if v in (None, "", False):
        return default
    if isinstance(v, (int, float)):
        return float(v)
    txt = str(v).strip()
    if ";" in txt or len(txt.replace(",", " ").split()) > 1:
        return _ranges_text(txt, n)
    return float(txt)


def size_options(d):
    """SizeOptions from the page's form values."""
    o = EF.SizeOptions()
    num = lambda k, default: default if d.get(k) in (None, "") else float(d[k])
    o.h0 = None if d.get("h0") in (None, "") else float(d["h0"])
    both = bool(d.get("use_dis", True)) and bool(d.get("use_fs"))      # one shoreline function: feature size wins
    o.dis = num("dis", 0.0) if d.get("use_dis", True) and not both else 0.0
    o.fs = (-abs(num("fs", 3.0)) if d.get("fs_auto") else num("fs", 3.0)) if d.get("use_fs") else 0.0
    o.both_shore = both
    o.wl = _num_or_ranges(d.get("wl")) if d.get("use_wl") else 0.0
    o.period = num("period", 12.42) * 3600
    o.slp = _num_or_ranges(d.get("slp")) if d.get("use_slp") else 0.0
    fl = str(d.get("fl") or "none")
    kind, _, arg = fl.partition(":")
    if kind == "rossby":
        o.fl = -abs(float(arg or 1))
    elif kind == "baroclinic":
        o.fl = ("rossby_baroclinic", float(arg or 1))
    elif kind == "lowpass":
        o.fl = [float(arg)]
    elif kind == "highpass":
        o.fl = [0.0, float(arg)]
    elif kind == "bandpass":
        a, b = [float(x) for x in arg.replace(" ", "").split(",")]
        o.fl = [a, b]
    else:
        o.fl = 0.0
    o.ch = num("ch", 0.0) if d.get("use_ch") else 0.0
    o.angle = num("angle", 60.0)
    o.min_el_ch = num("min_el_ch", 100.0)
    o.max_el = _num_or_ranges(d.get("max_el"), math.inf)
    o.max_el_ns = num("max_el_ns", math.inf)
    o.max_el_land = num("max_el_land", math.inf)
    o.land_from = num("land_from", None)
    o.bounds = _ranges_text(d.get("bounds"), 4) if d.get("bounds") else []
    o.g = _num_or_ranges(d.get("g"), 0.2)
    dt = str(d.get("dt") or "").strip().lower()
    o.dt = -1.0 if dt in ("", "off", "none") else (0.0 if dt == "auto" else float(dt))
    o.cr = (num("cr_min", 0.0), num("cr_max", 0.5))
    o.model = "schism" if d.get("model") == "schism" else "adcirc"
    return o


def clean_path(path):
    """Accept paths pasted with quotes (Windows "Copy as path") or with ~."""
    p = str(path).strip().strip('"').strip("'").strip()
    return str(Path(p).expanduser())


FILE_KINDS = {"mesh": (".14", ".grd", ".gr3", ".ll", ".2dm", ".msh"), "project": (".om2c",), "report": (".zip",), "vector": (".shp", ".geojson", ".json"),
              "f13": (".13",), "table": (".txt", ".csv", ".table"), "page": (".html", ".htm"), "points": (".xyz", ".txt", ".csv", ".dat", ".pts"), "f15": (".15",), "tides": (".nc",),
              "track": (".dat", ".txt", ".csv", ".22", ".atcf"), "owi": (".win", ".pre", ".221", ".222", ".txt", ".dat"),
              "data": (".shp", ".geojson", ".json", ".kml", ".wkt", ".txt", ".csv", ".xy", ".dat", ".tif", ".tiff", ".asc", ".nc")}


def list_dir(d, kind="data"):
    """Folder listing for the page's file browser (folders, then files of the wanted kind)."""
    d = clean_path(d) if d else str(Path.home())
    p = Path(d)
    if p.is_file():
        p = p.parent
    if not p.exists():
        p = Path.home()
    exts = FILE_KINDS.get(kind, ())
    dirs, files = [], []
    try:
        for e in sorted(p.iterdir(), key=lambda e: e.name.lower()):
            if e.name.startswith("."):
                continue
            try:
                if e.is_dir():
                    dirs.append(e.name)
                elif not exts or e.suffix.lower() in exts:
                    files.append({"name": e.name, "size": e.stat().st_size})
            except OSError:
                continue
    except PermissionError:
        pass
    drives = [f"{c}:\\" for c in string.ascii_uppercase if os.path.exists(f"{c}:\\")] if os.name == "nt" else []
    return {"dir": str(p), "parent": str(p.parent) if p.parent != p else None, "dirs": dirs, "files": files,
            "drives": drives, "home": str(Path.home()), "sep": os.sep}


MESH_PATHS = {"/api/done/one", "/api/done/settle", "/api/timestep/fit", "/api/timestep/apply", "/api/timestep/all", "/api/channels", "/api/channels/carry", "/api/channels/fit", "/api/channels/apply", "/api/walk/batch", "/api/bc", "/api/bc/snap", "/api/bc/path", "/api/bc/assign", "/api/bc/list", "/api/bc/at", "/api/bc/delete", "/api/rivers", "/api/rivers/set", "/api/rivers/assign", "/api/edge_labels", "/api/meshop", "/api/pick", "/api/run", "/api/undo", "/api/redo", "/api/save", "/api/move", "/api/node_at", "/api/hover",
              "/api/stats", "/api/labels", "/api/edge_at", "/api/flip", "/api/select", "/api/interp", "/api/heights", "/api/delete",
              "/api/renumber", "/api/add_node", "/api/add_element", "/api/thresholds", "/api/crs", "/api/reproject",
              "/api/crs_info", "/api/mesh/title", "/api/inspect", "/api/node_plan", "/api/node_insert"}


def make_handler(state: State):
    class Handler(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, fmt, *args):      # quiet
            pass

        def _send(self, code, body: bytes, ctype):
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _here(self):
            """A page is open as long as this answer goes on (an app counts them, to know when nobody is left)."""
            self.close_connection = True
            self.send_response(200)
            self.send_header("Content-Type", "text/event-stream")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Connection", "close")
            self.end_headers()
            with state.pages_lock:
                state.pages += 1
            try:
                while not state.quitting:
                    self.wfile.write(b": here\n\n")
                    self.wfile.flush()
                    if select.select([self.connection], [], [], 10.0)[0] and not self.connection.recv(64):
                        break                                # the page was closed
            except OSError:
                pass
            finally:
                with state.pages_lock:
                    state.pages -= 1

        def _json(self, obj, code=200):
            self._last_result = obj
            path = getattr(self, "_post_path", None)
            if code == 200 and path in State.HISTORY and isinstance(obj, dict):
                try:
                    with state.lock:
                        state.note_history(path, getattr(self, "_post_req", {}) or {}, obj)
                except Exception:                     # the history never stops an action's answer
                    traceback.print_exc()
            self._send(code, json.dumps(obj, allow_nan=False, default=_jsonable).encode(), "application/json")

        def do_GET(self):
            try:
                u = urlparse(self.path)
                q = {k: v[0] for k, v in parse_qs(u.query).items()}
                parts = [p for p in u.path.split("/") if p]
                if len(parts) == 1 and parts[0] in ICON_FILES:
                    return self._send(200, (HERE / "icons" / parts[0]).read_bytes(), ICON_FILES[parts[0]])
                if not parts or parts[0] == "index.html":
                    return self._send(200, (HERE / "index.html").read_bytes(), "text/html; charset=utf-8")
                if parts == ["api", "app"]:
                    return self._json({"ok": True, "app": bool(state.app and not state.quitting), "pages": state.pages})
                if parts == ["api", "here"]:
                    return self._here()
                if parts == ["ended"]:                           # the page after Quit: shown, then the server stops
                    self._send(200, ENDED.encode("utf-8"), "text/html; charset=utf-8")
                    if getattr(state, "quitting", False):
                        threading.Timer(0.2, self.server.shutdown).start()
                    return None
                if parts == ["report"]:                          # the last quality report, as written
                    return self._send(200, (state.report_page or "No report has been written yet.").encode("utf-8"), "text/html; charset=utf-8")
                if parts[:2] == ["api", "meta"]:
                    with state.lock:
                        return self._json(state.meta())
                if parts[:2] == ["api", "map_plane"]:
                    with state.lock:
                        return self._json(state.map_plane())
                if parts[:2] == ["api", "issues"]:
                    cats = q["cats"].split(",") if q.get("cats") else None
                    with state.lock:
                        return self._json(state.issues_payload(int(q.get("limit", 250000)), cats))
                if parts[:2] == ["api", "chunk"] and state.mesh is None:
                    return self._send(404, b"", "application/octet-stream")
                if parts[:2] == ["api", "chunk"] and len(parts) == 4:
                    cid = int(parts[2])
                    with state.lock:
                        body = state.chunk_geom(cid) if parts[3] == "geom" else state.chunk_values(cid, q.get("field", "quality"))
                    return self._send(200, body, "application/octet-stream")
                if parts[:2] == ["api", "summary"]:
                    with state.lock:
                        return self._json(state.quick_summary())
                if parts[:2] == ["api", "progress"]:              # read without the state lock
                    return self._json(PROGRESS.snapshot())
                if parts[:2] == ["api", "job"]:
                    j = state.job or {}
                    return self._json({"running": bool(j.get("running")), "done": bool(j.get("done")), "error": j.get("error"),
                                       "progress": j.get("progress", 0), "log": (j.get("log") or [])[-6:],
                                       "cancelled": bool(j.get("cancelled")), "messages": (j.get("messages") or [])[-200:],
                                       "live": j.get("live"), "eta": j.get("eta"), "stage": j.get("stage"),
                                       "elapsed": time.time() - j["t0"] if j.get("running") and j.get("t0") else None,
                                       **(j["plan"].view() if j.get("plan") is not None else {"steps": [], "share": 0.0, "left": None}), "curve": j.get("curve") or [], "cores": PAR.cores(),
                                       "doing": PROGRESS.snapshot().get("detail") if j.get("running") else "",
                                       "result": j.get("result"),
                                       "constraints": j.get("constraints") if not j.get("running") else None})
                if parts[:2] == ["api", "layer"] and len(parts) == 4 and parts[3] == "vertices":
                    with state.lock:
                        lay = state.layers.get(int(parts[2]))
                        body = getattr(lay, "vertex_payload", b"") if lay is not None else b""
                    return self._send(200, body, "application/octet-stream")
                if parts[:2] == ["api", "layers"]:
                    with state.lock:
                        return self._json(state.layer_list())
                if parts[:2] == ["api", "layer"] and len(parts) == 4:
                    with state.lock:
                        lay = state.layers.get(int(parts[2]))
                        body = lay._payload if lay is not None else b""
                    return self._send(200 if lay is not None else 404, body, "application/octet-stream")
                if parts[:2] == ["api", "range"]:
                    with state.lock:
                        v = state.field(q.get("field", "quality"))
                    v = v[np.isfinite(v)]
                    pct = np.percentile(v, [0, 1, 2, 50, 98, 99, 100]).tolist() if v.size else [0] * 7
                    return self._json({"percentiles": pct})
                self._send(404, b"not found", "text/plain")
            except Exception as exc:
                traceback.print_exc()
                DEBUG.error("GET " + urlparse(self.path).path, exc)
                self._json({"ok": False, "message": str(exc), "error": True}, 500)

        def _take_file(self):
            """The contents of a file dropped on the page.  Only from the page itself: another web site cannot send this header."""
            size = int(self.headers.get("Content-Length") or 0)
            self.close_connection = True                     # what is not read must not be taken for the next request
            if self.headers.get("X-OceanMeshStudio") != "drop":
                return self._json({"ok": False, "message": "Not from the viewer's page."}, 403)
            name = (parse_qs(urlparse(self.path).query).get("name") or [""])[0]
            try:
                p = state.take(name, self.rfile, size)
            except (ValueError, OSError) as e:
                DEBUG.record("action", path="/api/drop", params={"name": name, "size": size}, result="failed", message=str(e))
                return self._json({"ok": False, "message": f"{name} was not copied: {getattr(e, 'strerror', None) or e}."})
            DEBUG.record("action", path="/api/drop", params={"name": name, "size": size}, result="ok")
            return self._json({"ok": True, "path": str(p)})

        def do_POST(self):
            path = urlparse(self.path).path
            if path == "/api/drop":
                return self._take_file()
            token = PROGRESS.start(path) if path not in QUICK_PATHS else None
            t0 = time.time()
            self._last_result, self._post_req = None, None
            try:
                self._do_post()
            finally:
                if token is not None:
                    PROGRESS.finish(token)
                if path not in QUICK_PATHS and not path.startswith("/api/debug/"):
                    r = self._last_result if isinstance(self._last_result, dict) else {}
                    DEBUG.record("action", path=path, params=self._post_req or {}, seconds=round(time.time() - t0, 2),
                                 result="stopped" if r.get("cancelled") else ("ok" if r.get("ok", True) else "failed"),
                                 message=str(r.get("message", ""))[:300])

        def _do_post(self):
            try:
                n = int(self.headers.get("Content-Length", 0))
                req = json.loads(self.rfile.read(n) or b"{}")
                path = urlparse(self.path).path
                self._post_path, self._post_req = path, req
                if "x" in req:
                    state._round_the_globe(req)
                if path == "/api/cancel":                   # answered at once: the action itself is on another thread
                    running = bool(state.job and state.job.get("running"))
                    if req.get("after_iteration"):
                        if running:
                            CANCEL.request_finish()
                    elif running or PROGRESS.active():       # with nothing to stop, the next action must not be stopped
                        CANCEL.request()
                    return self._json({"ok": True, "running": running})
                if path not in QUICK_PATHS and not (state.job and state.job.get("running")):
                    CANCEL.clear()
                if path in MESH_PATHS and state.mesh is None:
                    return self._json({"ok": False, "message": "No mesh yet: open one, or build one in the Build stage."})
                if path == "/api/files":
                    return self._json(list_dir(req.get("dir"), req.get("kind", "data")))
                if path == "/api/layer/from_points":
                    return self._json(state.layer_from_points(req))
                if path == "/api/layer/contours":
                    return self._json(state.contour_layer(req))
                if path == "/api/build/forming":             # without the state lock: a generation is running
                    F = state.forming if state.job and state.job.get("running") else None
                    return self._json({"ok": True, "same": True, "round": 0} if F is None else F.picture(req["box"], req.get("have")))
                if path == "/api/build/transition":
                    return self._json(state.transition(req))
                if path == "/api/size_check":
                    return self._json(state.size_check(req))
                if path == "/api/debug/client":                # the page's own errors and failed actions
                    for ev in (req.get("events") or [])[:200]:
                        if isinstance(ev, dict):
                            DEBUG.record("page", **{str(k): v for k, v in ev.items() if k not in ("t", "kind")})
                    return self._json({"ok": True})
                if path == "/api/debug/report":
                    p = DEBUG.report(clean_path(req["path"]) if req.get("path") else None, state, req.get("note") or "",
                                     req.get("client"))
                    n = len(DEBUG.events("error")) + len(DEBUG.events("page"))
                    return self._json({"ok": True, "path": str(p), "errors": n,
                                       "message": f"Debug report saved: {p} ({n} error{'s' if n != 1 else ''} recorded this session)"})
                if path == "/api/layer/fastcopy":
                    return self._json(state.fast_copy_layer(req))
                if path == "/api/layer/smooth":
                    return self._json(state.smooth_layer(req))
                if path == "/api/issues/clusters":
                    return self._json(state.issue_clusters(req))
                if path == "/api/sample":
                    return self._json(state.sample(req))
                if path == "/api/examples/find":
                    return self._json(state.find_example_data(req))
                if path == "/api/mesh/patch":
                    return self._json(state.patch(req))
                if path == "/api/walk/batch":
                    return self._json(state.walk_batch(req))
                if path == "/api/issues/cluster_tris":
                    return self._json(state.cluster_triangles(req))
                if path == "/api/build/constraints":
                    return self._json(state.constraints_build(req))
                if path == "/api/constraints/edit":
                    return self._json(state.constraints_edit(req))
                if path == "/api/constraints/undo":
                    return self._json(state.constraints_undo(req))
                if path == "/api/constraints/redo":
                    return self._json(state.constraints_undo(req, redo=True))
                if path == "/api/constraints/delete":
                    return self._json(state.constraints_delete(req))
                if path == "/api/constraints/restore":
                    return self._json(state.constraints_restore(req))
                if path == "/api/constraints/export":
                    return self._json(state.constraints_export(req))
                if path == "/api/constraints/import":
                    return self._json(state.constraints_import(req))
                if path == "/api/constraints/sets":
                    with state.lock:
                        return self._json(state._cset_payload())
                if path == "/api/build/edgefx_style":
                    return self._json(state.edgefx_style(req))
                if path == "/api/size/compare":
                    return self._json(state.size_compare(req))
                if path == "/api/export/sizetiff":
                    return self._json(state.export_size_tiff(req))
                if path == "/api/mesh/clear":
                    return self._json(state.clear_mesh(bool(req.get("everything"))))
                if path == "/api/project/save":
                    return self._json(state.save_project(req))
                if path == "/api/quit":
                    r = state.quit(req)
                    if r["ok"]:                              # (should the page not ask for its last page)
                        last = threading.Timer(5.0, self.server.shutdown)
                        last.daemon = True
                        last.start()
                    return self._json(r)
                if path == "/api/autosave":
                    return self._json(state.autosave(req))
                if path == "/api/recent":
                    return self._json({"ok": True, "files": FILES.recent()})
                if path == "/api/dropped":
                    return self._json(state.dropped(req))
                if path == "/api/recovery":
                    return self._json(state.recovery(req))
                if path == "/api/mesh/title":
                    return self._json(state.set_title(req))
                if path == "/api/project/open":
                    return self._json(state.load_project(req))
                if path == "/api/export/domains":
                    return self._json(state.export_domains(req))
                if path == "/api/open":
                    return self._json(state.open_mesh(req["path"]))
                if path == "/api/build/domain":
                    return self._json(state.build_domain(req))
                if path == "/api/layer/from_polygon":
                    return self._json(state.layer_from_polygon(req))
                if path == "/api/channels/check":
                    return self._json(state.check_channels(req))
                if path == "/api/channels/carry":
                    return self._json(state.carry_channels(req))
                if path == "/api/channels/fit":
                    return self._json(state.channel_fit(req))
                if path == "/api/channels/apply":
                    return self._json(state.channel_apply(req))
                if path == "/api/channels/doubt":
                    return self._json(state.flow_doubt(req))
                if path == "/api/timestep":
                    return self._json(state.time_steps(req))
                if path == "/api/timestep/fit":
                    return self._json(state.step_fit(req))
                if path == "/api/timestep/apply":
                    return self._json(state.step_apply(req))
                if path == "/api/done":
                    return self._json(state.done_places())
                if path == "/api/done/one":
                    return self._json(state.done_one(req))
                if path == "/api/done/settle":
                    return self._json(state.done_settle(req))
                if path == "/api/timestep/all":
                    return self._json(state.step_all(req))
                if path == "/api/report/file":
                    return self._json(state.report_file(req))
                if path == "/api/transect":
                    return self._json(state.transect(req))
                if path == "/api/build/size_at":
                    return self._json(state.size_at(req))
                if path == "/api/bc":
                    return self._json(state.boundaries(req))
                if path == "/api/bc/snap":
                    return self._json(state.bc_snap(req["x"], req["y"], req.get("r", 1e-6)))
                if path == "/api/bc/path":
                    return self._json(state.bc_path(req))
                if path == "/api/bc/assign":
                    return self._json(state.bc_assign(req))
                if path == "/api/build/state":            # a page reload: the settings of the last build
                    with state.lock:
                        return self._json({"ok": True, "recipe": state.build.get("recipe"), "page": state.build.get("page") if state.build.get("domain") is not None else None,
                                           "efx": state.build.get("efx") is not None, **state.weirs_info()})
                if path == "/api/build/recipe":
                    with state.lock:
                        state.build["recipe"] = req.get("recipe")
                    return self._json({"ok": True})
                if path == "/api/weirs":
                    with state.lock:
                        return self._json({"ok": True, **state.weirs_info()})
                if path == "/api/weirs/fix":
                    return self._json(state.weir_fix(req))
                if path == "/api/bc/list":
                    return self._json(state.bc_list(req))
                if path == "/api/bc/at":
                    return self._json(state.bc_at(req))
                if path == "/api/bc/delete":
                    return self._json(state.bc_delete(req))
                if path == "/api/rivers":
                    return self._json(state.rivers_info(req))
                if path == "/api/rivers/set":
                    return self._json(state.river_set(req))
                if path == "/api/rivers/read":
                    return self._json(state.rivers_read(req))
                if path == "/api/rivers/assign":
                    return self._json(state.rivers_assign(req))
                if path == "/api/bc_layers":
                    with state.lock:
                        return self._json({"ok": True, "layers": state._bc_layers() if state.mesh is not None else []})
                if path == "/api/channels":
                    return self._json(state.channels(req))
                if path == "/api/patch":
                    return self._json(state.patch_area(req))
                if path == "/api/meshop":
                    return self._json(state.mesh_op(req))
                if path == "/api/build/invert":
                    return self._json(state.build_invert())
                if path == "/api/build/edgefx":
                    return self._json(state.build_edgefx(req))
                if path == "/api/build/estimate":
                    return self._json(state.build_estimate(req))
                if path == "/api/layer/display_mask":
                    return self._json(state.display_mask(req))
                if path == "/api/nest/add":
                    return self._json(state.nest_add(req))
                if path == "/api/nest/remove":
                    return self._json(state.nest_remove(req))
                if path == "/api/nest/zone":
                    return self._json(state.nest_zone(req))
                if path == "/api/nest/preview":
                    return self._json(state.nest_preview(req))
                if path == "/api/nest/merge":
                    return self._json(state.nest_merge_all(req))
                if path == "/api/wind/info":
                    return self._json(state.wind_info(req))
                if path == "/api/dems/order":
                    return self._json(state.set_dem_order(req))
                if path == "/api/landcover/table":
                    return self._json(state.landcover_table(req))
                if path == "/api/landcover/save_table":
                    return self._json(state.landcover_save_table(req))
                if path == "/api/f13/default":
                    return self._json(state.f13_default(req))
                if path == "/api/inspect":
                    with state.lock:
                        return self._json(state.inspect(req))
                if path == "/api/f13/info":
                    return self._json(state.f13_info())
                if path == "/api/f13/set":
                    return self._json(state.f13_set(req))
                if path == "/api/f13/io":
                    return self._json(state.f13_io(req))
                if path == "/api/f15/write":
                    return self._json(state.f15_write(req))
                if path == "/api/vector/check":
                    return self._json(state.vector_check(req))
                if path == "/api/vector/fix":
                    return self._json(state.vector_fix(req))
                if path == "/api/vector/parts":
                    return self._json(state.vector_parts(req))
                if path == "/api/vector/select":
                    return self._json(state.vector_select(req))
                if path == "/api/vector/edit":
                    return self._json(state.vector_edit(req))
                if path == "/api/vector/save":
                    return self._json(state.vector_save(req))
                if path == "/api/cores":
                    return self._json(state.cores(req))
                if path == "/api/build/time":
                    return self._json(state.build_time(req))
                if path == "/api/build/generate":
                    return self._json(state.build_generate(req))
                if path == "/api/pick":
                    with state.lock:
                        return self._json(state.pick(req["x"], req["y"]))
                if path == "/api/node_at":
                    with state.lock:
                        return self._json(state.node_at(req["x"], req["y"], req.get("r", 1e-6)))
                if path == "/api/hover":
                    with state.lock:
                        return self._json(state.hover(req["x"], req["y"], req.get("r", 1e-6)))
                if path == "/api/select":
                    with state.lock:
                        return self._json(state.selection(req["region"], int(req.get("rings", 0))))
                if path == "/api/stats":
                    with state.lock:
                        return self._json(state.stats(req.get("region")))
                if path == "/api/edge_labels":
                    with state.lock:
                        return self._json(state.edge_labels(req["bbox"], req.get("limit", 6000)))
                if path == "/api/labels":
                    with state.lock:
                        return self._json(state.labels(req["bbox"], req.get("field", "quality"), int(req.get("limit", 4000))))
                if path == "/api/edge_at":
                    with state.lock:
                        return self._json(state.edge_at(req["x"], req["y"]))
                if path == "/api/node_plan":
                    return self._json(state.node_plan(req))
                if path == "/api/node_insert":
                    return self._json(state.node_insert(req))
                if path == "/api/interp/note":
                    return self._json(state.interp_note(req))
                if path == "/api/flip":
                    return self._json(state.flip(req))
                if path == "/api/crs":
                    return self._json(state.set_crs(req.get("utm")))
                if path == "/api/crs_info":
                    return self._json(state.crs_info())
                if path == "/api/reproject":
                    return self._json(state.project(req))
                if path == "/api/move":
                    return self._json(state.move_node(req))
                if path == "/api/run":
                    return self._json(state.run(req))
                if path in ("/api/undo", "/api/redo"):
                    return self._json(state.undo_redo(path.rsplit("/", 1)[1]))
                if path == "/api/thresholds":
                    return self._json(state.set_thresholds(req))
                if path == "/api/save":
                    return self._json(state.save(req["path"], bool(req.get("overwrite")), bool(req.get("renumber")), req.get("format"),
                                                 bool(req.get("constraints", True))))
                if path == "/api/layer/add":
                    return self._json(state.add_layer(req["path"], req.get("crs")))
                if path == "/api/layer/remove":
                    return self._json(state.remove_layer(req["id"], bool(req.get("dry_run")), req.get("nests")))
                if path == "/api/heights":
                    return self._json(state.heights(req))
                if path == "/api/heights/forget":
                    return self._json(state.heights_forget(req))
                if path == "/api/interp":
                    return self._json(state.interp(req))
                if path == "/api/delete":
                    return self._json(state.delete(req))
                if path == "/api/add_node":
                    return self._json(state.add_node(req))
                if path == "/api/add_element":
                    return self._json(state.add_element(req))
                if path == "/api/renumber":
                    return self._json(state.renumber())
                self._send(404, b"not found", "text/plain")
            except CANCEL.Cancelled:
                state.after_cancel()
                self._json({"ok": False, "cancelled": True, "message": "Stopped: nothing was changed."})
            except Exception as exc:
                traceback.print_exc()
                DEBUG.error("POST " + urlparse(self.path).path, exc, params=getattr(self, "_post_req", None) or {})
                self._json({"ok": False, "error": True, "message": f"{type(exc).__name__}: {exc}"}, 500)

    return Handler


def _jsonable(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        v = float(o)
        return v if math.isfinite(v) else None
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return str(o)


def serve(path=None, port=8765, host="127.0.0.1", utm=None, dt=None, open_browser=True, thresholds=None, leaf=65536,
          layers=(), ready=None):
    """Serve the viewer until it is ended.  ready(state, httpd, port): called once it can be reached, for an app (app.py)."""
    t0 = time.time()
    mesh = None
    if path:
        path = clean_path(path)
        print(f"Reading {path} ...", flush=True)
        mesh = read_mesh(path)
        print(f"  {mesh.n_nodes:,} nodes, {mesh.n_elems:,} elements ({time.time() - t0:.1f} s)", flush=True)
    th = thresholds or Thresholds()
    if dt:
        th.dt = dt
    t1 = time.time()
    state = State(mesh, path, utm=utm, thresholds=th, leaf=leaf)
    state.utm = utm
    if mesh is not None:
        print(f"  checked and chunked in {time.time() - t1:.1f} s; {state.tree.n_leaves} chunks", flush=True)
        print(state.report, flush=True)
    else:
        print("  no mesh: open one in the page, or build one in the Build stage", flush=True)
    for lp in layers or ():
        spec = str(lp).split("@", 1)
        try:
            r = state.add_layer(spec[0], spec[1] if len(spec) > 1 else None)
            print(f"  layer {r['name']}: " + "; ".join(r["notes"]), flush=True)
        except Exception as exc:
            print(f"  could not load {lp}: {exc}", flush=True)
    # the port may be held by a viewer that is still running (another Terminal window, or one closed without
    # stopping it): use the next free port rather than stopping
    httpd = None
    for p in range(port, port + 30):
        try:
            httpd = ThreadingHTTPServer((host, p), make_handler(state))
            break
        except OSError as exc:
            if getattr(exc, "errno", None) not in (48, 98, 10048, 10013):     # address in use (macOS, Linux, Windows)
                raise
            if p == port:
                print(f"  port {port} is in use (probably another viewer still running); trying the next ones", flush=True)
    if httpd is None:
        raise SystemExit(f"No free port between {port} and {port + 29}: stop the other viewers, or give --port.")
    if p != port:
        print(f"  using port {p}", flush=True)
    port = p
    url = f"http://{host}:{port}/"
    print(f"Viewer at {url}  (File, Quit in the page or Ctrl+C here ends it)", flush=True)
    DEBUG.record("note", message=f"viewer started at {url}", mesh=str(path or ""), system=DEBUG.system_info())
    if DEBUG.session_log():
        print(f"  session log: {DEBUG.session_log()}", flush=True)
    if ready is not None:
        state.app = True
        ready(state, httpd, port)
    if open_browser:
        import webbrowser
        threading.Timer(0.5, lambda: webbrowser.open(url)).start()
    try:
        httpd.serve_forever()
        print("Ended from the page.", flush=True)
    except KeyboardInterrupt:
        pass
    finally:
        httpd.server_close()
    return state
