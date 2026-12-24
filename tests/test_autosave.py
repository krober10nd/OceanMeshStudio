"""Autosave: exact copies of a mesh, what counts as unsaved work, whole-or-nothing writes, and finding the work of a viewer that was killed."""
import json
import os
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pytest

from oceanmeshstudio import recovery as RC
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.mesh import BoundaryString, Mesh
from oceanmeshstudio.rivers import make_flow
from oceanmeshstudio.synthetic import coastal_mesh

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(autouse=True)
def own_cache(tmp_path, monkeypatch):
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))


def full_mesh():
    m = coastal_mesh(1500, seed=2, defects=False)
    rng = np.random.default_rng(0)
    m.node_attrs["f13:mannings_n_at_sea_floor"] = rng.random(m.n_nodes) / 3
    for k in range(12):
        m.node_attrs[f"f13:surface_directional_effective_roughness_length:{k}"] = rng.random(m.n_nodes).astype(np.float32)
    m.elem_attrs["pair"] = rng.random((m.n_elems, 2))
    m.elem_attrs["material"] = rng.integers(0, 5, m.n_elems)
    b = np.flatnonzero(m.boundary_nodes)
    strings = [BoundaryString("open", b[:9], 0), BoundaryString("land", b[10:20], 24, ["2.5 1 1"] * 10, b[30:40]),
               BoundaryString("land", b[50:60], 22, None, None, make_flow([1.0, 2.0, 1 / 3], [0, 3600, 7200], "James", "a.csv")),
               BoundaryString("land", b[70:75], 21, None, None, make_flow(100.0))]
    return Mesh(m.xy, m.tri, m.node_attrs, m.elem_attrs, strings, np.arange(m.n_nodes) % 97 == 0, np.arange(m.n_elems) % 89 == 0, True, None, "caf\u00e9", m.tri[5:9, :2])


def same(a, b):
    assert (a.title, a.geographic) == (b.title, b.geographic)
    for k in ("xy", "tri", "fixed", "frozen", "constraints"):
        assert np.array_equal(getattr(a, k), getattr(b, k)) and getattr(a, k).dtype == getattr(b, k).dtype, k
    for x, y in ((a.node_attrs, b.node_attrs), (a.elem_attrs, b.elem_attrs)):
        assert list(x) == list(y) and all(np.array_equal(x[k], y[k]) and x[k].dtype == y[k].dtype for k in x)
    assert len(a.boundaries) == len(b.boundaries)
    for s, t in zip(a.boundaries, b.boundaries):
        assert (s.kind, s.ibtype, s.extra) == (t.kind, t.ibtype, t.extra) and np.array_equal(s.nodes, t.nodes)
        assert (s.back is None) == (t.back is None) and (s.back is None or np.array_equal(s.back, t.back))
        assert (s.flow is None) == (t.flow is None)
        if s.flow:
            assert s.flow["name"] == t.flow["name"] and np.array_equal(s.flow["q"], t.flow["q"])
            assert (s.flow["times"] is None) == (t.flow["times"] is None) and (s.flow["times"] is None or np.array_equal(s.flow["times"], t.flow["times"]))


def test_mesh_copy_is_exact(tmp_path):
    m = full_mesh()
    RC.write_mesh_copy(tmp_path / "m.npz", m)
    same(m, RC.read_mesh_copy(tmp_path / "m.npz"))


def test_lines_round_trip(tmp_path):
    for parts in ([], [np.random.default_rng(1).random((5, 2)), np.zeros((1, 2)), np.random.default_rng(2).random((7, 2))]):
        RC.write_lines(tmp_path / "l.npz", parts)
        q = RC.read_lines(tmp_path / "l.npz")
        assert len(q) == len(parts) and all(np.array_equal(a, b) for a, b in zip(parts, q))


def test_a_failed_write_leaves_the_old_file(tmp_path, monkeypatch):
    p = tmp_path / "m.npz"
    RC.write_mesh_copy(p, full_mesh())
    before = p.read_bytes()

    def full(fh, **k):
        fh.write(b"half")
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(np, "savez", full)
    with pytest.raises(OSError):
        RC.write_mesh_copy(p, full_mesh())
    assert p.read_bytes() == before and [f.name for f in tmp_path.glob("m*")] == ["m.npz"]


# -- what counts as unsaved
def page(**state):
    return {"ui_layers": {}, "state": {"nests": [], "nest_plan": [], **state}}


def move(st, dx=1e-5):
    v = int(np.flatnonzero(~st.mesh.boundary_nodes)[7])
    x, y = st.merc[v]
    r = st.move_node({"node": v, "x": float(x) + dx * 1e-3, "y": float(y), "only_better": False})
    assert r["ok"], r
    return v


def test_nothing_to_keep_until_something_changes():
    st = State(coastal_mesh(1500, seed=2, defects=False), "a.14")
    assert st.autosave({**page(), "mark": "start"}) == {"ok": True, "unsaved": False, "at": None}
    assert st.autosave(page())["unsaved"] is False and not RC.folder().exists()
    v = move(st)
    r = st.autosave(page())
    assert r["unsaved"] and r["written"]
    d = st._session.dir
    f = [p for p in d.glob("mesh_*.npz")]
    assert len(f) == 1 and np.array_equal(RC.read_mesh_copy(f[0]).xy[v], st.mesh.xy[v])
    assert st.autosave(page())["written"] is False                                 # nothing new since
    move(st)
    assert st.autosave(page())["written"] and len(list(d.glob("mesh_*.npz"))) == 1    # the older copy is gone
    assert st.autosave({**page(), "mark": "mesh"})["unsaved"] is False and not d.exists()


def test_nests_are_work_and_colours_are_not():
    st = State(None, None)
    st.autosave({**page(), "mark": "start"})
    assert not st.autosave({**page(), "ui_layers": {"1": {"colour": "red", "alpha": 0.2}}})["unsaved"]
    p = page(nests=[{"name": "a", "h0": 100}])
    assert st.autosave(p)["written"] and not st.autosave(p)["written"]
    p["state"]["view"] = {"zoom": 3}
    assert not st.autosave(p)["written"]
    p["state"]["nests"][0]["h0"] = 50
    assert st.autosave(p)["written"]
    d = st._session.dir
    assert json.loads((d / RC.PROJECT).read_text())["state"]["nests"][0]["h0"] == 50
    assert not st.autosave({**p, "mark": "saved"})["unsaved"] and not d.exists()
    p["state"]["nests"][0]["h0"] = 25
    assert st.autosave({**p, "off": True}) == {"ok": True, "unsaved": True, "at": None} and st._session.dir is None


def test_busy_session_is_not_waited_for():
    import threading
    st = State(None, None)
    st.autosave({**page(), "mark": "start"})
    held, done = threading.Event(), threading.Event()

    def work():
        with st.lock:
            held.set()
            done.wait(20)
    t = threading.Thread(target=work)
    t.start()
    held.wait()
    t0 = time.time()
    r = st.autosave(page(nests=[{"h0": 1}]))
    done.set()
    t.join()
    assert r == {"ok": True, "busy": True} and time.time() - t0 < 5


def test_failure_is_said_and_the_next_one_works(monkeypatch):
    st = State(coastal_mesh(1500, seed=2, defects=False), None)
    st.autosave({**page(), "mark": "start"})
    move(st)
    assert st.autosave(page())["ok"]
    kept = RC.read_mesh_copy(next(st._session.dir.glob("mesh_*.npz")))
    move(st)
    real = np.savez

    def full(*a, **k):
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(np, "savez", full)
    r = st.autosave(page())
    assert not r["ok"] and "No space left" in r["message"]
    doc = json.loads((st._session.dir / RC.PROJECT).read_text())
    assert np.array_equal(RC.read_mesh_copy(st._session.dir / doc["mesh"]["file"]).xy, kept.xy)      # the earlier copy is whole
    monkeypatch.setattr(np, "savez", real)
    assert st.autosave(page())["written"]


# -- restoring
def end(st):
    """As if the program had ended: its lock is gone."""
    d = st._session.dir
    RC._let_go(st._session._lock)
    RC._mine.discard(str(d))
    st._session.dir = None
    return d.name


def test_restore_brings_it_all_back(tmp_path):
    from oceanmeshstudio import nodal as N
    m = full_mesh()
    src = tmp_path / "mine.14"
    st = State(m, src)
    st.f13_meta["mannings_n_at_sea_floor"] = N.attribute_info("mannings_n_at_sea_floor", {})
    st.f13_default_set.add("mannings_n_at_sea_floor")
    st.project_path = tmp_path / "p.om2c"
    st.autosave({**page(), "mark": "start"})
    ring = [[0.29, 0.38], [0.30, 0.38], [0.30, 0.39]]
    lid = st.layer_from_polygon({"coords": ring, "role": "domain", "name": "outline"})["id"]
    parts = [np.asarray(q).copy() for q in st.layers[lid].parts]
    move(st)
    assert st.autosave({**page(nests=[{"name": "a", "outline": lid, "h0": 100}]), "ui_layers": {str(lid): {"role": "domain"}}})["written"]
    now, ident = st.mesh, end(st)
    s2 = State(None, None)
    w = s2.recovery({"ask": True})["work"]
    assert [(r["id"], r["nodes"], r["nests"], r["layers"], r["project"]) for r in w] == [(ident, now.n_nodes, 1, 1, str(tmp_path / "p.om2c"))]
    assert s2.recovery({"ask": True})["work"] == [] and len(s2.recovery({})["work"]) == 1        # a page that is reloaded does not ask again
    r = s2.load_project({"recover": ident})
    assert r["ok"] and not r["missing"] and r["project"] == str(tmp_path / "p.om2c")
    same(now, s2.mesh)
    assert s2.f13_default_set == st.f13_default_set and s2.f13_meta == st.f13_meta and s2.path == src and not src.exists()
    L = s2.layers[r["idmap"][str(lid)]]
    assert all(np.array_equal(a, b) for a, b in zip(parts, L.parts))
    # the old copy goes only once the restored work has its own
    assert len(RC.ended()) == 1
    a = s2.autosave({**page(nests=[{"name": "a"}]), "replaces": ident})
    assert a["written"] and RC.ended() == []
    same(now, RC.read_mesh_copy(next(s2._session.dir.glob("mesh_*.npz"))))


def test_edited_shoreline_comes_back_edited(tmp_path):
    p = tmp_path / "coast.geojson"
    line = np.random.default_rng(3).random((40, 2)).cumsum(axis=0) / 50 + [-75, 38]
    p.write_text(json.dumps({"type": "Feature", "properties": {"a": 1}, "geometry": {"type": "LineString", "coordinates": line.tolist()}}))
    st = State(None, None)
    lid = st.add_layer(str(p))["id"]
    st.autosave({**page(), "mark": "start"})
    assert st.autosave(page())["unsaved"] is False                    # a layer from a file is not work
    from oceanmeshstudio.crs import lonlat_to_merc
    x, y = lonlat_to_merc(np.array([-74.5]), np.array([38.2]))[0]
    assert st.vector_edit({"id": lid, "op": "move", "part": 0, "index": 4, "x": float(x), "y": float(y)})["ok"]
    assert st.autosave(page())["written"]
    files = sorted(f.name for f in st._session.dir.glob("lines_*.npz"))
    assert st.vector_edit({"id": lid, "op": "undo"})["ok"] and st.vector_edit({"id": lid, "op": "move", "part": 0, "index": 5, "x": float(x), "y": float(y)})["ok"]
    assert st.autosave(page())["written"] and sorted(f.name for f in st._session.dir.glob("lines_*.npz")) != files
    want, ident = st.layers[lid].parts[0], end(st)
    s2 = State(None, None)
    r = s2.load_project({"recover": ident})
    L = s2.layers[r["idmap"][str(lid)]]
    assert np.array_equal(L.parts[0], want) and L.edited and L.info["edited_from"] == str(p)


def test_only_the_newest_are_kept_and_names_are_checked():
    ids = []
    for k in range(7):
        st = State(None, None)
        st.autosave({**page(), "mark": "start"})
        st.autosave(page(nests=[{"h0": k}]))
        d = st._session.dir
        ids.append(end(st))
        about = json.loads((d / RC.ABOUT).read_text())
        (d / RC.ABOUT).write_text(json.dumps({**about, "saved": 1000.0 + k}))
    RC.prune()
    assert [r["id"] for r in RC.ended()] == ids[:1:-1]
    for bad in ("..", "../..", "", ids[0], "x"):
        with pytest.raises(ValueError):
            RC.discard(bad)
    st = State(None, None)
    assert len(st.recovery({"discard": ids[-1]})["work"]) == 4 and not st.recovery({"discard": ids[-1]})["ok"]


def viewer(code, env):
    return subprocess.Popen([sys.executable, "-c", code], cwd=ROOT, env=env, stdout=subprocess.PIPE, text=True)


def test_a_viewer_that_was_killed(tmp_path, capsys):
    """A real viewer with unsaved work: not offered while it runs, offered once it has been killed; the command line gets the mesh out."""
    from oceanmeshstudio.cli import main
    code = ("import oceanmeshstudio.gui.server as V, threading\n"
            "from http.server import ThreadingHTTPServer\n"
            "from oceanmeshstudio.synthetic import coastal_mesh\n"
            "st = V.State(coastal_mesh(1500, seed=2, defects=False), None)\n"
            "h = ThreadingHTTPServer(('127.0.0.1', 0), V.make_handler(st)); print(h.server_address[1], flush=True); h.serve_forever()")
    p = viewer(code, dict(os.environ))
    try:
        port = int(p.stdout.readline())

        def post(path, req):
            r = urllib.request.Request(f"http://127.0.0.1:{port}{path}", json.dumps(req).encode(), {"Content-Type": "application/json"})
            with urllib.request.urlopen(r, timeout=60) as f:
                return json.loads(f.read())
        post("/api/autosave", {**page(), "mark": "start"})
        assert post("/api/mesh/title", {"title": "before the crash"})["ok"]
        assert post("/api/autosave", page(nests=[{"h0": 5}]))["written"]
        assert RC.ended() == [] and len(list(RC.folder().iterdir())) == 1
    finally:
        p.kill()
        p.wait(30)
    r = RC.ended()
    assert len(r) == 1 and r[0]["title"] == "before the crash"
    assert main(["recover"]) == 0
    out = capsys.readouterr().out
    assert "before the crash" in out and out.startswith("1  ")
    assert main(["recover", "1", str(tmp_path / "back.14")]) == 0
    from oceanmeshstudio import read_mesh
    assert read_mesh(tmp_path / "back.14").n_nodes == r[0]["nodes"] and len(RC.ended()) == 1


def test_projects_are_written_as_before(tmp_path):
    st = State(full_mesh(), None)
    st.layer_from_polygon({"coords": [[0.29, 0.38], [0.30, 0.38], [0.30, 0.39]], "role": "domain", "name": "outline"})
    assert st.save_project({"path": str(tmp_path / "p.om2c"), **page()})["ok"]
    doc = json.loads((tmp_path / "p.om2c").read_text())
    assert doc["layers"][0]["parts"] and "lines" not in doc["layers"][0] and doc["mesh"]["file"] == "p_mesh.14" and doc["mesh"]["nodal"]["file"] == "p_mesh.13"
