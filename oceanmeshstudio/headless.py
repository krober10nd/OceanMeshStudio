"""Build the mesh of a saved project without the viewer: from the command line (`oceanmeshstudio build project.om2c`) or from Python.

    from oceanmeshstudio import build_project
    r = build_project("harbor.om2c", "harbor_30m.14", {"harbor.h0": 30})        # {"path", "nodes", "elements", ...}

The project holds the request the viewer's page sends when it builds, and the same code answers it here, so the mesh is the same.

Author: Keith Roberts.
"""
from __future__ import annotations

import copy
import json
import time
from pathlib import Path

# settings that can be changed for a run: in the nest itself, in its sizes, and of the generation
NEST = {"h0", "window", "narrow", "min_area", "level", "floodplain", "enabled"}
SIZES = {"dis", "fs", "wl", "period", "slp", "ch", "angle", "min_el_ch", "max_el", "max_el_ns", "g", "bounds", "dt", "cr_min", "cr_max", "model"}
SWITCH = {"dis": "use_dis", "fs": "use_fs", "wl": "use_wl", "slp": "use_slp", "ch": "use_ch"}      # 0 turns the function off, a value on
GENERATION = {"itmax": "itmax", "quality": "qual_tol", "clean": "clean", "even": "even", "start": "start", "lines": "meeting", "lost": "lost"}
WORDS = {"start": ("front", "random"), "lines": ("share", "apart")}      # settings that are one of these
SCALED = ("max_el", "max_el_ns", "max_el_land", "min_el_ch")                                                         # lengths of elements, besides h0


EARLIER = ("this project was saved before version 2.0: its mesh now starts from rows of points along the shoreline and lines that meet share nodes, so it will differ from before "
           "(start=random and lines=apart give the earlier ways)")


class ProjectError(ValueError):
    """Something about the project, the settings or the output that keeps a mesh from being built."""


def _value(v):
    s = str(v).strip()
    if s.lower() in ("true", "yes", "on"):
        return True
    if s.lower() in ("false", "no", "off"):
        return False
    return s


def _number(key, v):
    try:
        return float(v)
    except (TypeError, ValueError):
        raise ProjectError(f"{key} must be a number, not {v!r}") from None


def _which(nests, name):
    """The nests a setting is for: by name, number (from 1) or 'all'."""
    if name.lower() == "all":
        return nests
    hit = [n for n in nests if str(n.get("name", "")).lower() == name.lower()]
    if not hit and name.isdigit() and 1 <= int(name) <= len(nests):
        hit = [nests[int(name) - 1]]
    if len(hit) != 1:
        raise ProjectError((f"two nests are called {name!r}: give the number" if hit else f"there is no nest {name!r}") + f" ({_names(nests)})")
    return hit


def _names(nests):
    return "nests: " + ", ".join(f"{k} {n.get('name')}" for k, n in enumerate(nests, 1)) + "; or all"


def change(request, settings=None, scale=None):
    """The build request with settings changed ({"harbor.h0": 30, "all.g": 0.15, "itmax": 60}) and sizes multiplied.  Returns (request, notes)."""
    req = copy.deepcopy(request)
    nests, notes = req["nests"], []
    if scale is not None:
        k = _number("scale", scale)
        if not k > 0:
            raise ProjectError("scale must be more than 0")
        for n in nests:
            n["h0"] = float(n["h0"]) * k
            for key in SCALED:
                v = n["size"].get(key)
                if v not in (None, ""):
                    if any(c in str(v) for c in " ;"):
                        raise ProjectError(f"nest {n['name']!r}: {key} changes with elevation ({v}); scale cannot change it, give it with --set")
                    n["size"][key] = float(v) * k
        for f in req.get("features") or []:
            for key in ("h", "max"):
                if f.get(key):
                    f[key] = float(f[key]) * k
        notes.append(f"every size multiplied by {k:g}")
    for full, v in (settings or {}).items():
        where, dot, key = str(full).strip().rpartition(".")
        v = _value(v)
        if not dot and key in GENERATION:
            if key in WORDS and v not in WORDS[key]:
                raise ProjectError(f"{key} must be {' or '.join(WORDS[key])}, not {v!r}")
            req["generate"][GENERATION[key]] = v if key in ("clean", "even") or key in WORDS else _number(key, v)
            notes.append(f"{key} = {v}")
            continue
        if key not in NEST | SIZES:
            raise ProjectError(f"there is no setting {key!r}. For a nest: {', '.join(sorted(NEST | SIZES))}. For the generation: {', '.join(GENERATION)}")
        if not dot:
            if len(nests) > 1:
                raise ProjectError(f"say which nest {key} is for, as in {nests[-1]['name']}.{key}={v} ({_names(nests)})")
            where = "all"
        for n in _which(nests, where):
            old = n.get(key) if key in NEST else n["size"].get(key)
            if key == "enabled":
                n[key] = bool(v)
            elif key in NEST:
                n[key] = _number(key, v)
                if key == "h0" and not n[key] > 0:
                    raise ProjectError("h0 must be more than 0")
            else:
                size, use = n["size"], SWITCH.get(key)
                on = v is not False and str(v) not in ("0", "0.0", "")
                if on or use is None:
                    size[key] = "" if v is False else v                      # values may be ranges by elevation, 'auto', 'off'
                if use:
                    size[use] = on
                    if on and key in ("dis", "fs"):                            # one shoreline function at a time, as in the viewer
                        size[SWITCH["fs" if key == "dis" else "dis"]] = False
            notes.append(f"{n['name']}: {key} = {v} (was {old if old not in (None, '') else 'not set'})")
    return req, notes


def _remap(req, idmap):
    """The request with this session's layer numbers."""
    one = lambda i: i if i in (None, "", "extent") else idmap.get(str(i), i)
    for n in req["nests"]:
        n["outline"] = one(n.get("outline"))
        if n.get("flood") not in (None, ""):
            n["flood"] = one(n["flood"])
        for k in ("dems", "shorelines", "constraints"):
            n[k] = [int(one(i)) for i in n.get(k) or []]
    for k in ("features", "weirs"):
        for f in req.get(k) or []:
            f["id"] = int(one(f["id"]))
    for k in ("channels", "constraints"):
        req[k] = [int(one(i)) for i in req.get(k) or []]
    return req


def _ok(r, what):
    if not r.get("ok"):
        raise ProjectError(f"{what}: {r.get('message')}")
    return r


def build_project(project, out=None, settings=None, *, scale=None, depths=True, boundaries=True, overwrite=False, estimate=False, fix=False, target=None, model="adcirc", command="", say=print):
    """Build the mesh of a project file.

    out: the mesh file, its kind by the extension (default: the mesh's name in the project, beside it; an existing file is not replaced).
    settings: changes for this run, {"harbor.h0": 30, "all.g": 0.15, "itmax": 60}.  scale: multiply every element size.
    depths, boundaries: add depths from the project's elevation models, and ocean, land and island boundaries.
    fix: then fix the obvious ones (obvious.py): quality, the channels against the project's elevation models, and with a target (seconds) the time step.
    estimate: only work out about how many nodes it will have.
    Returns {"path", "nodes", "elements", "quality", "issues", "seconds", "mesh"} or, with estimate, {"nodes"}.  ProjectError says what is wrong.
    """
    from .gui.server import State, free_path, mesh_name
    from .io import write_mesh
    from .quality import element_quality
    project = Path(project).expanduser()
    t0 = time.time()
    try:
        doc = json.loads(project.read_text())
    except (OSError, ValueError) as e:
        raise ProjectError(f"{project} could not be read ({getattr(e, 'strerror', None) or e})") from None
    if doc.get("format") != State.PROJECT_FORMAT:
        raise ProjectError(f"{project.name} is not an OceanMeshStudio project")
    asked = (doc.get("state") or {}).get("build_request")
    if not asked or not asked.get("nests"):
        raise ProjectError(f"{project.name} has no nests to build" if not (doc.get("state") or {}).get("nests") else
                           f"{project.name} was saved by an earlier version: open it in the viewer and save it once")
    req, notes = change(asked, settings, scale)
    changed = bool(notes)
    # where the mesh goes, before any work
    if out is not None:
        out = Path(out).expanduser()
        if out.exists() and not overwrite and not estimate:
            raise ProjectError(f"{out} is there already: give another name, or --overwrite")
        if out.suffix.lower() not in (".14", ".grd", ".gr3", ".2dm", ".msh"):
            raise ProjectError(f"{out.name}: the mesh file must end in .14, .grd, .gr3, .2dm or .msh")
        if not out.resolve().parent.is_dir():
            raise ProjectError(f"there is no folder {out.resolve().parent}")
    st = State(None, None)
    r = _ok(st.load_project({"path": str(project), "without_mesh": True}), "The project could not be opened")
    if r["missing"]:
        raise ProjectError("not found: " + ", ".join(str(m) for m in r["missing"]))
    say(f"{project.name}: {len(req['nests'])} nest{'s' if len(req['nests']) != 1 else ''}, {len(r['layers'])} data layers")
    for n in notes:
        say(f"  {n}")
    req = _remap(req, r["idmap"])
    gen = req["generate"]
    if "start" not in gen:
        say("  " + EARLIER)
    if estimate:
        e = _ok(st.build_estimate(req), "No estimate")
        say(e["message"])
        return {"nodes": e["nodes"]}
    ask = st._globe_question(st._nests_from(req["nests"], req))
    if ask:
        say("  " + ask.replace(" Continue anyway?", ""))
    d = _ok(st.build_domain({**req, "go_ahead": True}), "The domain was not built")
    say(f"domain: {d['area_km2']:,.0f} km2 ({d['seconds']:.1f} s)")
    for w in d.get("weir_issues") or []:
        say(f"  weir: {w['message']}")
    s = _ok(st.build_edgefx(req), "The sizes were not built")
    say(f"sizes: {s['h_min']:,.0f} to {s['h_max']:,.0f} m, about {s['estimate_nodes']:,} nodes ({s['seconds']:.1f} s)")
    for n in s["notes"]:
        if n.startswith("check: "):
            say("  " + n)
    sets = (st.build.get("csets") or {}).get("sets") or []
    if sets and changed:
        if any(c.get("edited") for c in sets):
            say("  constraint sets are made again for the new sizes: edits made to them by hand are left out")
        st.build["csets"] = None
        sets = []
    st.path = None
    _ok(st.build_generate({**gen, "sets": [int(c["nest"]) for c in sets] if sets else None, "bc": "domain" if boundaries else "none", "name": None}), "The mesh was not generated")
    said = 0
    while True:
        job = st.job
        running = job["running"]
        for m in job["messages"][said:]:
            say("  " + ("warning: " if m["kind"] == "warning" else "") + m["text"])
            said += 1
        if not running:
            break
        time.sleep(0.05)
    if job["error"]:
        raise ProjectError(f"The mesh was not generated: {job['error']}")
    if depths:
        page = doc.get("state") or {}
        off = {str(i) for i in page.get("dem_off") or []}
        dems = [r["idmap"][str(i)] for i in page.get("dem_order") or [] if str(i) not in off and str(i) in r["idmap"]] or [L.info["id"] for L in st._dem_stack(cuts=False)]
        if dems:
            form = ((doc.get("state") or {}).get("forms") or {}).get("improve") or {}
            i = _ok(st.interp({"layer": "stack", "layers": dems, "method": form.get("im") or "linear", "N": form.get("iN") or 1}), "No depths")
            say(f"depths: {i['message']}")
            if st.flow_again or st.flow_kept:
                c = st.carry_channels({"again": True})
                say(f"channels: {c['message']}" if c.get("ok") else f"  warning: the channels were not matched: {c['message']}")
        else:
            say("depths: none, because the project has no elevation model")
    done = None
    if fix:
        from . import obvious
        from .changes import Changes
        done = Changes().begin(command or "build", project)
        known = st._real_depth(st.mesh) is not None
        if target is not None and not known:
            raise ProjectError("The time step depends on the depth, and this mesh has no depths")
        try:
            m, done = obvious.fix(st.mesh, target=target, model=model, dems=st._dem_stack() if known else None, thresholds=st.thresholds, done=done, place=None if st.mesh.geographic else st.view.lonlat,
                                  files=[L.info.get("path") or L.name for L in st._dem_stack(cuts=False)], say=say)
        except ValueError as e:
            raise ProjectError(f"Not fixed: {e}") from None
        obvious.tell(done, say=say)
        st.set_mesh(m)
    name = gen.get("name") or project.stem
    path = out if out is not None else free_path(project.resolve().parent, mesh_name(name))
    import dataclasses
    mesh = dataclasses.replace(st.mesh, title=path.stem if out is not None else mesh_name(name))
    path = write_mesh(path, mesh, overwrite=overwrite, constraints=True) or path
    path = Path(path[0] if isinstance(path, (list, tuple)) else path)
    if done is not None and done.save(path):
        say(f"wrote {path.name}.changes.json: open the mesh in the viewer to see on the map what was done and what is left")
    q, quality = st.report.counts(), float(element_quality(mesh).mean())
    issues = {k: v for k, v in q.items() if v}
    say(f"wrote {path}: {mesh.n_nodes:,} nodes, {mesh.n_elems:,} elements, mean quality {quality:.3f}, "
        + (", ".join(f"{v} {k.replace('_', ' ')}" for k, v in issues.items()) or "no issues") + f" ({time.time() - t0:.0f} s)")
    return {"path": str(path), "nodes": mesh.n_nodes, "elements": mesh.n_elems, "quality": quality, "issues": issues,
            "seconds": time.time() - t0, "mesh": mesh}
