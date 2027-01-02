"""Running generation: the two stops, the time estimate, message kinds, naming and saving (part E)."""
import threading
import time

import numpy as np
import pytest

from oceanmeshstudio import cancel
from oceanmeshstudio import quality as Q, speed
from oceanmeshstudio import geodata as G
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.domain import Domain, Nest
from oceanmeshstudio.edgefx import SizeOptions, build_size
from oceanmeshstudio.gui.server import State, free_path, mesh_name
from oceanmeshstudio.io import read_mesh
from oceanmeshstudio.meshgen import generate

BOX = np.array([[-75, 38], [-74.6, 38], [-74.6, 38.4], [-75, 38.4]], float)
ISLAND = np.array([[-74.85, 38.15], [-74.75, 38.13], [-74.72, 38.22], [-74.83, 38.25]], float)
ROAD = np.array([[-74.97, 38.05], [-74.65, 38.32]], float)


def layer(name, parts, closed):
    return G.LineLayer(name, "", CRS.geographic(), [np.array(p, float) for p in parts], [closed] * len(parts))


def valid(m):
    a, b, c = (m.xy[m.tri[:, i]] for i in range(3))
    used = np.zeros(m.n_nodes, bool)
    used[m.tri] = True
    return bool(((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0] > 0).all() and used.all())


@pytest.fixture
def state(tmp_path):
    """A state with its domain and size function built (about 4,000 nodes), a constraint line and a folder."""
    st = State(None, None)
    o = st._register_layer(layer("outline", [BOX], True), role="domain")["id"]
    s = st._register_layer(layer("coast", [ISLAND], True), role="shoreline")["id"]
    c = st._register_layer(layer("road", [ROAD], False), role="constraint")["id"]
    req = {"nests": [{"name": "bay", "outline": o, "shorelines": [s], "dems": [], "h0": 500, "constraints": [c], "size": {"use_dis": True, "dis": 0.02}}]}
    assert st.build_domain(req)["ok"] and st.build_edgefx(req)["ok"]
    st.folder = str(tmp_path)
    return st


def wait(st, what=lambda j: not j["running"], limit=120):
    t = time.time()
    while not what(st.job):
        assert time.time() - t < limit, st.job["log"][-3:]
        time.sleep(0.01)
    return st.job


@pytest.mark.parametrize("at", [1, 10, 23])
def test_after_this_iteration_keeps_a_valid_mesh(at):
    D = Domain([Nest("bay", [BOX], [layer("coast", [ISLAND], True)], h0=500, size=SizeOptions(dis=0.02), constraints=[layer("road", [ROAD], False)])])
    seen, said = [], []

    def step(it, *a):
        seen.append(it)
        if it == at:
            cancel.request_finish()

    def say(it, n, msg):
        said.append(msg)
        if at == 10 and "short bars merged" in msg:                # every tenth iteration merges and splits, with no step()
            cancel.request_finish()
    m = generate(D, build_size(D), itmax=60, qual_tol=9, on_iteration=step, progress=say, init="random")
    assert seen[-1] == (9 if at == 10 else at)                     # not one iteration more
    assert sum(f"stopped after iteration {at}, as asked" in s for s in said) == 1
    assert valid(m) and m.constraint_edges_present().all() and len(m.constraints) > 30


def test_state_stop_after_iteration(state):
    assert state.build_generate({"itmax": 100, "qual_tol": 0.999, "start": "random", "name": "early", "folder": state.folder})["ok"]
    wait(state, lambda j: j["live"] and j["live"]["iteration"] >= 5)
    cancel.request_finish()
    j = wait(state)
    k = j["result"]["iterations"]
    assert j["done"] and j["result"]["stopped"] == "iteration" and 5 <= k < 40 and valid(state.mesh)
    assert f"stopped after iteration {k}" in state.mesh_history[0]["label"] and "cleaned" not in state.mesh_history[0]["label"]
    assert any("not cleaned" in m["text"] for m in j["messages"])
    assert not cancel.finish_requested()                            # the next action is not affected
    assert read_mesh(j["result"]["path"]).n_nodes == state.mesh.n_nodes


def test_state_stop_now_keeps_the_earlier_mesh(state):
    state.build_generate({"itmax": 6, "clean": False, "name": "first", "folder": state.folder})
    wait(state)
    before = state.mesh
    state.build_generate({"itmax": 100, "qual_tol": 0.999, "start": "random", "name": "second", "folder": state.folder})
    wait(state, lambda j: j["live"] and j["live"]["iteration"] >= 3)
    t = time.time()
    cancel.request()
    j = wait(state)
    assert time.time() - t < 1.0 and j["cancelled"] and state.mesh is before and not cancel.requested()
    assert not list((state.path.parent).glob("second*"))


def test_stop_while_cleaning(state, monkeypatch):
    from oceanmeshstudio import pipeline
    calls = []
    real = pipeline.hill_climb

    def climb(*a, **k):
        calls.append(1)
        cancel.request_finish()
        return real(*a, **k)
    monkeypatch.setattr(pipeline, "hill_climb", climb)
    state.build_generate({"itmax": 8, "clean": True, "name": "c", "folder": state.folder})
    j = wait(state)
    assert j["done"] and len(calls) == 1 and j["result"]["stopped"] == "cleaning" and valid(state.mesh)
    assert "cleaning stopped early" in state.mesh_history[0]["label"]


def test_size_and_distance_stop_inside_a_large_evaluation():
    from oceanmeshstudio import parallel as par
    D = Domain([Nest("bay", [BOX], [], h0=2000, size=SizeOptions(max_el=3000))])
    P = D.data[0].grid.points()
    P = np.tile(P, (1 + 3 * par.GRAIN // len(P), 1))
    parts = np.concatenate([D.sdf(P[i:i + 5000]) for i in range(0, len(P), 5000)])
    assert np.array_equal(D.sdf(P), parts)                          # done in pieces, which change nothing
    cancel.request()
    with pytest.raises(cancel.Cancelled):
        D.sdf(P)


def test_names_and_free_paths(tmp_path):
    assert mesh_name("  Delaware   Bay v3.14 ") == "Delaware Bay v3"
    assert mesh_name("Baía de Todos os Santos") == "Baía de Todos os Santos"
    for bad in ("", "a/b", "a\\b", "a:b", 'say "x"', "con", "LPT1.x", ".hidden", "end.", "x" * 81):
        with pytest.raises(ValueError):
            mesh_name(bad)
    (tmp_path / "m.14").write_text("mine")
    (tmp_path / "m_2.14").write_text("mine")
    assert free_path(tmp_path, "m").name == "m_3.14"


def test_named_and_saved_without_replacing(state):
    from pathlib import Path
    d = Path(state.folder)
    for want in ("Delaware Bay v3", "Delaware Bay v3_2"):
        pre = state.build_time({"name": "Delaware Bay v3", "folder": state.folder, "itmax": 6})
        assert pre["file"] == want + ".14"
        assert state.build_generate({"itmax": 6, "clean": False, "name": "Delaware Bay v3", "folder": state.folder})["ok"]
        j = wait(state)
        p = d / f"{want}.14"
        assert j["result"]["saved"] and p.read_text().splitlines()[0] == want and state.mesh.title == want and state.path == p
        assert (d / f"{want}.14.constraints.txt").exists() or list(d.glob(want + "*constraints*"))
        first = first if want.endswith("_2") else p.read_bytes()
    assert (d / "Delaware Bay v3.14").read_bytes() == first and not list(d.glob("generated*"))
    assert not state.build_generate({"name": "a/b"})["ok"]


def test_folder_follows_the_project(state, tmp_path):
    (tmp_path / "proj").mkdir()
    state.project_path = tmp_path / "proj" / "p.om2c"
    assert state.build_time({"name": "x"})["folder"] == str(tmp_path / "proj")
    assert state.build_time({"name": "x", "folder": str(tmp_path / "gone")})["folder"] == str(tmp_path / "proj")


def test_a_mesh_that_cannot_be_saved_stays_open(state, monkeypatch):
    from oceanmeshstudio.gui import server

    def full(*a, **k):
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(server, "write_mesh", full)
    state.build_generate({"itmax": 6, "clean": False, "name": "x", "folder": state.folder})
    j = wait(state)
    assert j["done"] and not j["result"]["saved"] and state.mesh.n_nodes > 1000
    w = [m for m in j["messages"] if m["kind"] == "warning"]
    assert len(w) == 1 and "NOT saved" in w[0]["text"] and "No space left" in w[0]["text"]
    assert j["messages"][-1]["kind"] == "done" and j["messages"][-1]["text"].endswith("1 warning")


def test_messages_live_line_and_time_left(state, monkeypatch):
    """The clock is the test's own, one second for each iteration reported, and the estimate is read after each: nothing depends on the computer's speed."""
    from oceanmeshstudio.gui import server
    real, now, left = server.MG.generate, [1.0e9], []

    class Clock:
        time = staticmethod(lambda: now[0])

        def __getattr__(self, name):
            return getattr(time, name)

    def generate(*a, on_iteration, **k):
        def step(it, n, *rest):
            now[0] += 1.0
            on_iteration(it, n, *rest)
            left.append((it, n, state.job["eta"]))
        return real(*a, on_iteration=step, **k)
    monkeypatch.setattr(server, "time", Clock())
    monkeypatch.setattr(server.MG, "generate", generate)
    monkeypatch.setattr(server.SPEED, "rates", lambda nodes=None: ({"iteration": 1e-4, "final": 1e-4, "clean": 2e-4, "even": 5e-4}, True))
    monkeypatch.setattr(server.SPEED, "record", lambda *a: None)             # the made-up times are not kept for later estimates
    state.build_generate({"itmax": 40, "qual_tol": 0.999, "start": "random", "clean": True, "name": "x", "folder": state.folder})
    j = wait(state)
    assert j["done"] and not j["error"]
    assert not any(m["text"].startswith("iteration ") and "/" in m["text"].split(":")[0] for m in j["messages"])      # one live line instead
    assert j["live"]["iteration"] == 40 and j["live"]["target"] == 0.999
    assert {it for it, _, _ in left} >= {it for it in range(1, 41) if it % 10} | {40}         # (every tenth may add or remove nodes, and is then not reported)
    assert all(eta == pytest.approx((40 - it) * 1.0 + n * 3e-4) for it, n, eta in left)      # the iterations left, finishing and cleaning
    assert {m["kind"] for m in j["messages"]} <= {"progress", "warning", "done"}


def test_time_estimate_learns_from_runs(state):
    speed._file().unlink(missing_ok=True)
    a = state.build_time({"name": "x", "itmax": 60})
    b = state.build_time({"name": "x", "itmax": 120})
    assert not a["known"] and 1000 < a["nodes"] < 20000 and b["seconds"] > 1.3 * a["seconds"]
    for _ in range(2):
        state.build_generate({"itmax": 60, "qual_tol": 0.999, "clean": False, "name": "x", "folder": state.folder})
        t = time.time()
        wait(state)
        took = time.time() - t
        e = state.build_time({"name": "x", "itmax": 60, "clean": False})
    assert e["known"] and e["seconds"] / 2 < took + 0.5 < 2 * e["seconds"] + 0.5
    speed._file().write_text("not json")
    assert not state.build_time({"name": "x"})["known"]             # a damaged file is ignored


def test_cancel_with_nothing_running_does_not_stop_the_next_action():
    import json
    import urllib.request
    from http.server import ThreadingHTTPServer
    from oceanmeshstudio.gui.server import make_handler
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(State(None, None)))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    try:
        for body in ({}, {"after_iteration": True}):
            r = urllib.request.Request(f"http://127.0.0.1:{httpd.server_address[1]}/api/cancel", json.dumps(body).encode(), {"Content-Type": "application/json"})
            assert json.loads(urllib.request.urlopen(r).read())["ok"]
            assert not cancel.requested() and not cancel.finish_requested()
    finally:
        httpd.shutdown(); httpd.server_close()


def test_trimming_from_one_neighbour_table_is_the_same():
    from oceanmeshstudio import operators as O
    from oceanmeshstudio.synthetic import coastal_mesh
    rng = np.random.default_rng(0)
    for seed in range(4):
        m = coastal_mesh(2500, seed=seed, defects=bool(seed % 2)).planar()
        keep = rng.random(m.n_elems) > 0.25                         # a ragged mesh with long chains to peel
        m = m.subset_elements(keep)
        a, b = O.delete_dangling.__wrapped__(m), O._delete_dangling_by_rebuilding(m, 1000)
        assert a.changed == b.changed > 50 and a.info == b.info
        assert np.array_equal(a.mesh.xy, b.mesh.xy) and np.array_equal(a.mesh.tri, b.mesh.tri)


# -- generation that starts with the front ---------------------------------------------------------------------------

def test_the_front_tells_how_far_it_is(state):
    seen = []
    real = state.build_generate
    assert real({"itmax": 100, "name": "f", "folder": state.folder})["ok"]
    assert state.job["stage"] == "front"

    def look(j):
        v = j["live"]
        if v:
            seen.append(("rows", v["laid"], v["expected"], j["eta"]) if "laid" in v else ("iterations", v["iteration"]))
        return not j["running"]
    j = wait(state, look)
    rows = [s for s in seen if s[0] == "rows"]
    assert j["done"] and not j["error"] and rows and rows == sorted(rows, key=lambda r: r[1]) and all(r[3] > 0 for r in rows)
    assert abs(rows[0][2] / state.mesh.n_nodes - 1) < 0.3                    # the number it counts towards
    assert any("points laid in rows from" in m["text"] for m in j["messages"])
    assert j["result"]["iterations"] < 40 and valid(state.mesh)              # little is left for the forces


def test_after_this_iteration_during_the_front(state, monkeypatch):
    from oceanmeshstudio import front
    real = front.fill

    def fill(*a, **k):
        cancel.request_finish()
        return real(*a, **k)
    monkeypatch.setattr(front, "fill", fill)
    assert state.build_generate({"name": "f", "folder": state.folder})["ok"]
    j = wait(state)
    assert j["done"] and j["result"]["stopped"] and j["result"]["iterations"] == 0 and valid(state.mesh)
    assert state.mesh.constraint_edges_present().mean() > 0.9 and not cancel.finish_requested()


def test_stop_now_during_the_front(state, monkeypatch):
    from oceanmeshstudio import front
    state.build_generate({"name": "first", "folder": state.folder})
    wait(state)
    before, real = state.mesh, front.fill

    def fill(*a, **k):
        cancel.request()
        return real(*a, **k)
    monkeypatch.setattr(front, "fill", fill)
    state.build_generate({"name": "second", "folder": state.folder})
    j = wait(state)
    assert j["cancelled"] and state.mesh is before and not list(state.path.parent.glob("second*"))


def test_a_start_that_does_not_exist_is_refused(state):
    r = state.build_generate({"start": "middle", "name": "x", "folder": state.folder})
    assert not r["ok"] and "front" in r["message"] and state.job is None


def test_too_much_of_the_constraints_lost(state, monkeypatch):
    """Known beforehand: refused at once.  Found at the end: the earlier mesh stays."""
    r = state.constraints_build({})
    assert r["ok"] and r["stats"]["length_kept"] > 0.9 * r["stats"]["length"] and "of their length in the water is kept" in r["message"]
    C = state.build["csets"]
    kept = C["stats"]["length_kept"]
    C["stats"]["length_kept"] = 0.4 * C["stats"]["length"]
    r = state.build_generate({"name": "x", "folder": state.folder})
    assert not r["ok"] and "40%" in r["message"] and state.job is None
    assert state.build_generate({"name": "a", "folder": state.folder, "lost": 0.7})["ok"]
    assert wait(state)["done"]
    C["stats"]["length_kept"] = kept
    before = state.mesh
    from oceanmeshstudio.mesh import Mesh
    monkeypatch.setattr(Mesh, "constraint_edges_present", lambda self: np.arange(len(self.constraints)) % 10 == 0)
    assert state.build_generate({"name": "b", "folder": state.folder})["ok"]
    j = wait(state)
    assert "ConstraintsLost" in j["error"] and state.mesh is before


def test_what_is_left_is_named_with_its_places(state):
    state.build_generate({"name": "x", "folder": state.folder})
    j = wait(state)
    m = [m for m in j["messages"] if "angle" in m["text"]]
    a = Q.element_angles(state.mesh).min(axis=1)
    assert len(m) == 1 and (("at least" in m[0]["text"]) == (a.min() >= 30))
    said = []
    state._say_what_is_left(state.mesh, lambda t, at=None: said.append((t, at)), least=40.0)
    assert said[0][0].startswith(f"{(a < 40).sum():,} element") and len(said[0][1]) == min(2000, (a < 40).sum()) and len(said[0][1][0]) == 3


def test_the_ways_of_the_constraints_are_kept_in_a_project(state, tmp_path):
    state.constraints_build({"meeting": "apart"})
    assert state.build["csets"]["meeting"] == "apart"
    p = tmp_path / "p.om2c"
    assert state.save_project({"path": str(p), "state": {}, "ui_layers": {}})["ok"]
    st = State(None, None)
    assert st.load_project({"path": str(p)})["ok"] and st.build["csets"]["meeting"] == "apart"
