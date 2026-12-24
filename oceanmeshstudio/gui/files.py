"""Recent files, and files dropped on the page.

A browser tells a page a dropped file's name, size, date and contents, but not where it is.  So the file is looked for where files were used
last and in the usual folders, by name, size and date; only one that is not found is copied, to FOLDER in the home folder.

Author: Keith Roberts.
"""
from __future__ import annotations

import json
import os
import shutil
import threading
import time
from pathlib import Path

from .. import debuglog as DEBUG

FOLDER = "OceanMeshStudio files"                 # in the home folder: copies of dropped files that were not found
KEEP = 8
PROJECTS = (".om2c",)
POINTS = (".xyz",)                              # heights for crests and ridges
MESHES = (".14", ".grd", ".gr3", ".2dm", ".msh")
SHAPE = (".shx", ".dbf", ".prj")                # what belongs to a .shp
SIDE = SHAPE + (".cpg", ".sbn", ".sbx", ".qpj", ".ovr", ".xml", ".tfw")
SKIP = {".git", "node_modules", "__pycache__", "Library", ".Trash", "miniconda3", "anaconda3", "site-packages", "AppData"}
_lock = threading.Lock()


# ----------------------------------------------------------------------------- recent files
def _recent_file():
    return DEBUG.cache_dir() / "recent.json"


def recent():
    """The projects and meshes used last that still exist, newest first: [{path, kind, time}]."""
    try:
        rows = json.loads(_recent_file().read_text(encoding="utf-8"))
        return [r for r in rows if isinstance(r, dict) and r.get("path") and Path(r["path"]).is_file()][:KEEP]
    except (OSError, ValueError, TypeError):
        return []


def remember(path):
    """Put a project or mesh at the head of the list.  Never an error: the list is a convenience."""
    p = Path(path)
    kind = "project" if p.suffix.lower() in PROJECTS else "mesh" if p.suffix.lower() in MESHES else None
    if kind is None:
        return
    try:
        p = str(p.resolve())
        with _lock:
            rows = [{"path": p, "kind": kind, "time": time.time()}] + [r for r in recent() if r["path"] != p]
            f = _recent_file()
            f.parent.mkdir(parents=True, exist_ok=True)
            part = f.with_name(f"{f.name}.{os.getpid()}.part")
            part.write_text(json.dumps(rows[:KEEP]), encoding="utf-8")
            os.replace(part, f)
    except OSError:
        pass


# ----------------------------------------------------------------------------- dropped files
def _is(p, f):
    try:
        st = p.stat()
        return p.is_file() and st.st_size == int(f["size"]) and abs(st.st_mtime - float(f["modified"]) / 1000) < 2.5
    except (OSError, KeyError, TypeError, ValueError):
        return False


def look_for(files, near, seconds=1.5):
    """Where dropped files are: {name: path or None}.  First in the folders `near`, then below the usual ones, for a moment only."""
    found = {f["name"]: None for f in files}
    home = Path.home()
    seen, tops = set(), []
    for d in [*near, Path.cwd(), home / "Downloads", home / "Desktop", home / "Documents", home]:
        try:
            d = Path(d).resolve()
        except OSError:
            continue
        if str(d) not in seen and d.is_dir():
            seen.add(str(d))
            tops.append(d)
    by_name = {f["name"]: f for f in files}

    def check(d, names):
        for n in names:
            if found.get(n, "") is None and _is(d / n, by_name[n]):
                found[n] = str(d / n)
    for d in tops:
        check(d, by_name)
    t0 = time.time()
    for top in tops:
        if top in (home, Path(top.anchor)):                       # too much to look through
            continue
        for d, dirs, names in os.walk(top):
            if None not in found.values() or time.time() - t0 > seconds:
                return found
            depth = len(Path(d).parts) - len(top.parts)
            dirs[:] = [] if depth >= 4 else [x for x in dirs if x not in SKIP and not x.startswith(".")]
            check(Path(d), set(names) & set(by_name))
    return found


class Files:
    """Mixed into server.State."""

    def dropped(self, req):
        """What to do with dropped files: {open: [{path, kind}], copy: [{name, to}], problems: [text]}.  req: files [{name, size, modified}] and
        folders the page used last.  The page copies those under `copy` (see take) and then opens them."""
        from .server import FILE_KINDS
        files = [{**f, "name": Path(str(f.get("name", "")).replace("\\", "/")).name} for f in (req.get("files") or [])[:200]]
        ext = lambda n: Path(n).suffix.lower()
        kind = lambda n: "project" if ext(n) in PROJECTS else "mesh" if ext(n) in MESHES else "points" if ext(n) in POINTS else "data" if ext(n) in FILE_KINDS["data"] else "side" if ext(n) in SIDE else None
        problems = [f"{f['name']}: this kind of file is not opened by dropping it" for f in files if kind(f["name"]) is None]
        files = [f for f in files if kind(f["name"])]
        for k in ("project", "mesh"):
            if sum(kind(f["name"]) == k for f in files) > 1:
                return {"ok": False, "message": f"Drop one {k} at a time."}
        near = [d for d in req.get("folders") or [] if d] + [str(Path(r["path"]).parent) for r in recent()]
        near += [str(Path(L.info["path"]).parent) for L in self.layers.values() if L.info.get("path")] + ([str(self.path.parent)] if self.path else [])
        where = look_for(files, near)
        opens, copies, stems = [], [], {}
        folder = Path.home() / FOLDER
        have = {f["name"].lower() for f in files}
        for f in files:
            n, k = f["name"], kind(f["name"])
            if k == "side":
                continue
            if where[n]:
                opens.append({"path": where[n], "kind": k})
                continue
            stem = Path(n).stem
            parts = [n]
            if ext(n) == ".shp":                                       # found files have their parts beside them; a copy needs them too
                lack = [stem + e for e in SHAPE if (stem + e).lower() not in have]
                if lack:
                    problems.append(f"{n} was not found on this computer, so it would be copied, and a shapefile needs its other files: drop {', '.join(lack)} with it, or use Add data")
                    continue
            parts += [g["name"] for g in files if kind(g["name"]) == "side" and g["name"].lower().startswith(stem.lower() + ".")]
            if stem not in stems:
                j = 1
                while any((folder / f"{stem}{'' if j == 1 else f'_{j}'}{p[len(stem):]}").exists() for p in parts):
                    j += 1
                stems[stem] = f"{stem}{'' if j == 1 else f'_{j}'}"
            for p in parts:
                copies.append({"name": p, "to": stems[stem] + p[len(stem):]})
            opens.append({"path": str(folder / (stems[stem] + n[len(stem):])), "kind": k, "copied": True})
        if not opens and not problems:
            problems.append("Those files go with others: drop the .shp (or the elevation model) with them.")
        opens.sort(key=lambda o: ("project", "mesh", "data").index(o["kind"]))
        return {"ok": True, "open": opens, "copy": copies, "problems": problems, "folder": str(folder)}

    @staticmethod
    def take(name, source, size):
        """Write the contents of a dropped file (`size` bytes from the stream `source`) to FOLDER; an existing file is never replaced."""
        from .server import BAD_NAME, FILE_KINDS
        n = Path(str(name).replace("\\", "/")).name
        ext = Path(n).suffix.lower()
        if not n or n.startswith(".") or BAD_NAME.search(n) or ext not in PROJECTS + MESHES + SIDE + FILE_KINDS["data"]:
            raise ValueError(f"{name!r} is not a file the viewer takes")
        folder = Path.home() / FOLDER
        folder.mkdir(parents=True, exist_ok=True)
        free = shutil.disk_usage(folder).free
        if size > free - 200_000_000:
            raise ValueError(f"there is not enough room on the disk for {n} ({size / 1e9:.1f} GB)")
        p, part = folder / n, folder / (n + ".part")
        if p.exists():
            raise ValueError(f"{p} is there already")
        try:
            with open(part, "wb") as fh:
                left = size
                while left > 0:
                    b = source.read(min(left, 1 << 20))
                    if not b:
                        raise ValueError(f"{n} did not arrive whole")
                    fh.write(b)
                    left -= len(b)
            os.replace(part, p)
        finally:
            part.unlink(missing_ok=True)
        return p
