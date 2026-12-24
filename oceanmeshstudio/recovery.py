"""Copies of unsaved work, so that a crash or a closed terminal does not lose it.

Each viewer with unsaved work has a folder of its own in the cache (~/.cache/oceanmeshstudio/recovery, or
$OCEANMESHSTUDIO_CACHE/recovery) with a project file, the mesh and hand-edited lines as arrays, and a lock that is held
while the program runs.  A folder nobody holds the lock of belongs to a viewer that has ended: its work can be restored.

The mesh is kept with write_mesh_copy / read_mesh_copy: every number the same to the last bit, and quick to write.  The files hold arrays
and text only (nothing in them can run).

Author: Keith Roberts.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import time
import uuid
from pathlib import Path

import numpy as np

from .debuglog import cache_dir
from .mesh import BoundaryString, Mesh

KEEP = 5                                    # copies of ended viewers that are kept
PROJECT, ABOUT, LOCK = "work.om2c", "about.json", "running.lock"
_ID = re.compile(r"\d{8}-\d{6}-\d+-[0-9a-f]{4}")
_mine = set()                               # folders of this program


# ----------------------------------------------------------------------------- a mesh as arrays
def _text(obj):
    return np.frombuffer(json.dumps(obj).encode(), np.uint8)


def _untext(a):
    return json.loads(np.asarray(a, np.uint8).tobytes().decode())


def mesh_arrays(mesh: Mesh):
    """A copy of everything a mesh holds, as named arrays.  A copy, because large meshes are edited in place."""
    n = mesh.n_nodes
    out = {"xy": mesh.xy.copy(), "tri": mesh.tri.astype(np.int32 if n < 2 ** 31 else np.int64), "constraints": mesh.constraints.copy(),
           "fixed": np.flatnonzero(mesh.fixed), "frozen": np.flatnonzero(mesh.frozen)}
    names = {"node": [], "elem": []}
    for kind, attrs in (("node", mesh.node_attrs), ("elem", mesh.elem_attrs)):
        for k, v in attrs.items():
            if v.dtype.hasobject:                              # not numbers or text: nothing the program makes
                continue
            out[f"{kind}{len(names[kind])}"] = v.copy()
            names[kind].append(k)
    strings = []
    for i, b in enumerate(mesh.boundaries):
        out[f"b{i}"] = np.asarray(b.nodes).copy()
        if b.back is not None:
            out[f"back{i}"] = np.asarray(b.back).copy()
        flow = None if b.flow is None else {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in b.flow.items()}
        strings.append({"kind": b.kind, "ibtype": None if b.ibtype is None else int(b.ibtype), "extra": b.extra, "flow": flow})
    out["about"] = _text({"title": mesh.title, "geographic": bool(mesh.geographic), "names": names, "strings": strings})
    return out


def _put(path, arrays):
    """Write arrays to a file, whole or not at all."""
    path = Path(path)
    part = path.with_name(path.name + ".part")
    try:
        with open(part, "wb") as fh:
            np.savez(fh, **arrays)
        os.replace(part, path)
    finally:
        part.unlink(missing_ok=True)


def write_mesh_copy(path, mesh):
    """Write a mesh (or the arrays mesh_arrays made of it) exactly."""
    _put(path, mesh if isinstance(mesh, dict) else mesh_arrays(mesh))


def read_mesh_copy(path) -> Mesh:
    with np.load(path, allow_pickle=False) as z:
        a = {k: z[k] for k in z.files}
    m = _untext(a["about"])
    strings = []
    for i, s in enumerate(m["strings"]):
        flow = s["flow"]
        if flow is not None:
            flow = {k: np.asarray(v, float) if k in ("q", "times") and v is not None else v for k, v in flow.items()}
        strings.append(BoundaryString(s["kind"], a[f"b{i}"], s["ibtype"], s["extra"], a.get(f"back{i}"), flow))
    mark = lambda k, n: np.isin(np.arange(n), a[k]) if len(a[k]) else np.zeros(n, bool)
    return Mesh(a["xy"], a["tri"], {k: a[f"node{i}"] for i, k in enumerate(m["names"]["node"])},
                {k: a[f"elem{i}"] for i, k in enumerate(m["names"]["elem"])}, strings, mark("fixed", len(a["xy"])), mark("frozen", len(a["tri"])),
                m["geographic"], None, m["title"], a["constraints"])


def write_lines(path, parts):
    parts = [np.asarray(p, float).reshape(-1, 2) for p in parts]
    _put(path, {"points": np.vstack(parts) if parts else np.zeros((0, 2)), "ends": np.cumsum([len(p) for p in parts], dtype=np.int64)})


def read_lines(path):
    with np.load(path, allow_pickle=False) as z:
        return [p for p in np.split(z["points"], z["ends"][:-1])] if len(z["ends"]) else []


# ----------------------------------------------------------------------------- one folder for each viewer
def folder():
    return cache_dir() / "recovery"


def _hold(path):
    """Lock a file for the life of the program and return it, or None when another program holds it.  The lock goes with the
    program however it ends, and helper programs do not inherit it."""
    fh = open(path, "a+b")
    try:
        if os.name == "nt":
            import msvcrt
            fh.seek(0)
            msvcrt.locking(fh.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.lockf(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return fh
    except OSError:
        fh.close()
        return None


def _let_go(fh):
    if fh is None:
        return
    try:
        if os.name == "nt":
            import msvcrt
            fh.seek(0)
            msvcrt.locking(fh.fileno(), msvcrt.LK_UNLCK, 1)
    except OSError:
        pass
    fh.close()


def _running(d):
    """Whether the viewer a folder belongs to still runs."""
    if str(d) in _mine:
        return True
    p = d / LOCK
    if not p.exists():
        return False
    try:
        fh = _hold(p)
    except OSError:                                            # cannot even be opened: held by another program on Windows
        return True
    if fh is None:
        return True
    _let_go(fh)
    return False


class Session:
    """The folder of this viewer, made when there is first something to keep."""

    def __init__(self):
        self.dir, self._lock = None, None

    def open(self):
        if self.dir is None:
            prune()
            d = folder() / f"{time.strftime('%Y%m%d-%H%M%S')}-{os.getpid()}-{uuid.uuid4().hex[:4]}"
            d.mkdir(parents=True)
            _mine.add(str(d))
            self.dir, self._lock = d, _hold(d / LOCK)
        return self.dir

    def finish(self, doc, about):
        """Put a new project file in place (its arrays are written already), then remove arrays it does not use."""
        d = self.open()
        for name, obj in ((PROJECT, doc), (ABOUT, about)):
            part = d / (name + ".part")
            part.write_text(json.dumps(obj), encoding="utf-8")
            os.replace(part, d / name)
        used = {str(e.get("lines")) for e in doc["layers"]} | {str((doc.get("mesh") or {}).get("file"))}
        for p in d.glob("*.npz"):
            if p.name not in used:
                p.unlink(missing_ok=True)

    def clear(self):
        """The work is saved, or not wanted: remove its copy."""
        d, self.dir = self.dir, None
        if d is not None:
            _let_go(self._lock)
            self._lock = None
            shutil.rmtree(d, ignore_errors=True)
            _mine.discard(str(d))


def ended():
    """Work of viewers that have ended, newest first: {id, saved, title, nodes, nests, layers, project, path}."""
    out = []
    root = folder()
    for d in sorted(root.iterdir(), reverse=True) if root.is_dir() else []:
        if not _ID.fullmatch(d.name) or not (d / PROJECT).exists():
            continue
        try:
            if _running(d):
                continue
            about = json.loads((d / ABOUT).read_text(encoding="utf-8")) if (d / ABOUT).exists() else {}
        except (OSError, ValueError):
            about = {}
        out.append({"title": "", "nodes": 0, "nests": 0, "layers": 0, "project": "", **about,
                    "id": d.name, "saved": about.get("saved") or (d / PROJECT).stat().st_mtime, "path": str(d / PROJECT)})
    return sorted(out, key=lambda r: -r["saved"])


def find(ident):
    """The kept work with this id; ValueError when there is none (or its viewer still runs)."""
    for r in ended():
        if r["id"] == ident:
            return r
    raise ValueError("That copy is not there any more.")


def discard(ident):
    shutil.rmtree(Path(find(ident)["path"]).parent, ignore_errors=True)


def prune(keep=KEEP):
    """Remove all but the newest copies of ended viewers, and folders with nothing in them."""
    for r in ended()[keep:]:
        shutil.rmtree(Path(r["path"]).parent, ignore_errors=True)
    root = folder()
    for d in root.iterdir() if root.is_dir() else []:
        if _ID.fullmatch(d.name) and not (d / PROJECT).exists() and time.time() - d.stat().st_mtime > 3600 and not _running(d):
            shutil.rmtree(d, ignore_errors=True)


def describe(r):
    """One line about a copy, for people."""
    what = ([f"mesh {r['title']!r} of {r['nodes']:,} nodes"] if r["nodes"] else []) + [f"{r[k]} {k[:-1] if r[k] == 1 else k}" for k in ("nests", "layers") if r[k]]
    return f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(r['saved']))}  " + (", ".join(what) or "settings") + (f"  (project {r['project']})" if r["project"] else "")
