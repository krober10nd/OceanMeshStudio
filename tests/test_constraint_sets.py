"""Constraint sets as Build step 4: one per nest, edited by hand, checked, saved, chosen for generation (change
rework-inputs-layers-and-constraints, part E).

Author: Keith Roberts.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pytest

from oceanmeshstudio import constraints as C
from oceanmeshstudio import geodata as G
from oceanmeshstudio.crs import CRS

sys.path.insert(0, str(Path(__file__).resolve().parent))


def _line_set():
    P = np.c_[np.arange(6, dtype=float) * 100, np.zeros(6)]
    return C.make_set(P, np.c_[np.arange(5), np.arange(1, 6)], np.full(6, 100.0))


def test_edits():
    cs = _line_set()
    assert cs.stats["chains"] == 1 and not cs.closed[0]
    m = C.move_node(cs, 2, [200, 30])
    assert np.allclose(m.points[2], [200, 30]) and len(m.segs) == 5
    ins = C.insert_node(cs, 0, [50, 0])
    assert len(ins.points) == 7 and len(ins.segs) == 6 and ins.stats["chains"] == 1
    d = C.delete_node(cs, 2)                      # bridged
    assert len(d.points) == 5 and len(d.segs) == 4 and d.stats["chains"] == 1
    e = C.delete_edge(cs, 2)                      # cut in two
    assert len(e.segs) == 4 and e.stats["chains"] == 2
    ring = C.add_edge(cs, 0, 5)
    assert ring.closed == [True] and C.chains_as_lines(ring)[0][0] == C.chains_as_lines(ring)[0][-1]


def test_checks():
    cs = _line_set()
    f = C.check_set(C.move_node(cs, 2, [110, 0]))
    assert f["dense"].tolist() == [False, True, False, False, False]       # 10 m from node 1: dense
    assert f["sparse"].tolist() == [False, False, True, False, False]      # 190 m to node 3: sparse
    cross = C.make_set(np.vstack([cs.points, [[250, -100], [250, 100]]]), np.vstack([cs.segs, [[6, 7]]]), np.full(8, 1000.0))
    assert C.check_set(cross)["cross"].sum() == 2


def test_add_line_snaps_and_merge_joins():
    class Size:
        h0 = 100.0
        def __call__(self, P):
            return np.full(len(np.atleast_2d(P)), 100.0)
    cs = _line_set()
    out = C.add_line(cs, np.array([[500.0, 10.0], [500.0, 400.0]]), Size(), 100.0, snap=0.5)
    assert len(out.points) > len(cs.points) and out.stats["chains"] == 1          # joined to node 5
    a, b = _line_set(), C.make_set(np.array([[500.0, 0], [500, 100], [500, 200]]), [[0, 1], [1, 2]], np.full(3, 100.0))
    m = C.merge_sets([a, b])
    assert len(m.points) == 8 and m.stats["chains"] == 1


def test_file_round_trip(tmp_path):
    from oceanmeshstudio.domain import Domain, Nest
    from test_nest_shorelines import COARSE, OUTER
    D = Domain([Nest("outer", outline=[OUTER], shorelines=[COARSE], h0=1500.0)])
    ll = np.c_[np.linspace(-75.9, -75.5, 7), np.full(7, 38.5)]
    P = D.from_lonlat(ll)
    cs = C.make_set(P, np.c_[np.arange(6), np.arange(1, 7)], np.full(7, 1500.0))
    cs = C.add_edge(C.make_set(np.vstack([P, D.from_lonlat(np.array([[-75.7, 38.7]]))]), np.vstack([cs.segs, [[3, 7]]]), np.full(8, 1500.0)), 0, 0)
    for ext in (".shp", ".geojson"):
        C.write_set(tmp_path / f"c{ext}", cs, D)
        back = C.read_set(tmp_path / f"c{ext}", D)
        assert len(back.points) == len(cs.points) and len(back.segs) == len(cs.segs)
        key = lambda s, sg: sorted(tuple(sorted((tuple(np.round(s.points[a], 2)), tuple(np.round(s.points[b], 2))))) for a, b in sg)
        assert key(back, back.segs) == key(cs, cs.segs)


@pytest.fixture
def two_nests():
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, INNER, OUTER, lines
    st = State(None, None)
    dom = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    inn = st._register_layer(lines("inset", INNER[:-1]), role="domain")["id"]
    sh = st._register_layer(COARSE, role="shoreline")["id"]
    t = np.linspace(0, 1, 60)
    c1 = st._register_layer(G.LineLayer("levee", "", CRS.geographic(), [np.c_[-75.9 + 0.3 * t, 38.5 + 0.1 * np.sin(4 * t)]], [False]),
                            role="constraint")["id"]
    c2 = st._register_layer(G.LineLayer("road", "", CRS.geographic(), [np.c_[-75.45 + 0.1 * t, 38.4 + 0.2 * t]], [False]),
                            role="constraint")["id"]
    req = {"nests": [{"name": "outer", "outline": dom, "h0": 1500, "shorelines": [sh], "window": 0, "size": {"dis": 0.2, "max_el": 4000},
                      "constraints": [c1]},
                     {"name": "inset", "outline": inn, "h0": 400, "shorelines": [sh], "window": 0, "size": {"dis": 0.2, "max_el": 2000},
                      "constraints": [c2]}], "constraints": [c1, c2]}
    assert st.build_domain(req)["ok"] and st.build_edgefx(req)["ok"]
    return st, req


def _gen(st, **kw):
    assert st.build_generate({"itmax": 20, "clean": True, **kw})["ok"]
    t0 = time.time()
    while st.job["running"] and time.time() - t0 < 300:
        time.sleep(0.2)
    assert st.job["done"] and st.job["error"] is None, st.job["error"]


def test_state_sets_per_nest_edit_undo_and_rebuild(two_nests):
    st, req = two_nests
    r = st.constraints_build({"collar": 0.5, "clean": True})
    assert r["ok"] and [s["nest"] for s in r["sets"]] == [0, 1] and not any(s["stale"] for s in r["sets"])
    assert r["per_layer"] and "one per nest" in r["message"]
    s1 = r["sets"][1]
    x, y = s1["xy"][2]
    e = st.constraints_edit({"nest": 1, "op": "move", "i": 2, "x": x + 2e-6, "y": y})
    assert e["ok"] and e["sets"][1]["edited"] == 1 and np.allclose(e["sets"][1]["xy"][2], [x + 2e-6, y])
    assert st.constraints_undo({"nest": 1})["sets"][1]["edited"] == 0
    assert st.constraints_undo({"nest": 1}, redo=True)["sets"][1]["edited"] == 1
    re = st.constraints_build({})
    assert not re["ok"] and re["confirm"] and re["message"].startswith("Discard 1 hand edit?")
    assert st.constraints_build({"discard": True})["sets"][1]["edited"] == 0
    # a new size function: out of date, not used by default
    st.build_edgefx(req)
    assert all(s["stale"] for s in st._cset_payload()["sets"])


def test_state_generation_uses_the_chosen_edited_sets(two_nests):
    st, req = two_nests
    st.constraints_build({})
    s1 = st._cset_payload()["sets"][1]
    x, y = s1["xy"][3]
    st.constraints_edit({"nest": 1, "op": "move", "i": 3, "x": x + 1e-5, "y": y + 5e-6})
    moved = np.array(st._csets()["sets"][1]["ll"][3])
    _gen(st, sets=[1])                                         # only nest 2's set
    m = st.mesh
    d = np.hypot(*(m.xy - moved).T).min()
    assert d < 1e-9                                            # a node exactly at the moved position
    assert len(m.constraints) == len(st._csets()["sets"][1]["segs"]) and m.constraint_edges_present().all()
    line = [l for l in st.job["log"] if l.startswith("constraint edges:")][0]
    assert "after cleaning" in line
    # an out-of-date set is used as it is when chosen, and the log says so
    st.build_edgefx(req)
    _gen(st, sets=[0])
    assert any("out of date" in l and "used as it is" in l for l in st.job["log"])


def test_state_import_export_and_project_round_trip(two_nests, tmp_path):
    st, req = two_nests
    st.constraints_build({})
    assert st.constraints_export({"nest": 0, "path": str(tmp_path / "c0.shp")})["ok"]
    st.constraints_edit({"nest": 0, "op": "delete_edge", "k": 0})
    im = st.constraints_import({"path": str(tmp_path / "c0.shp"), "nest": 0})
    assert im["ok"] and im["sets"][0]["segments"] == len(st._csets()["sets"][0]["segs"])
    n0 = [len(r["segs"]) for r in st._csets()["sets"]]
    p = tmp_path / "p.om2c"
    assert st.save_project({"path": str(p), "state": {}})["ok"]
    st2 = type(st)(None, None)
    r = st2.load_project({"path": str(p)})
    assert r["ok"] and r["constraint_sets"] == 2
    pay = st2._cset_payload()
    assert [s["segments"] for s in pay["sets"]] == n0 and all(s["stale"] for s in pay["sets"])


# ----------------------------------------------------------------------------- deleting sets (change add-patches-shoreline-edits-and-cleanup, part E)
def test_delete_one_set_asks_for_hand_edits_and_undo_brings_it_back(two_nests):
    st, req = two_nests
    r = st.constraints_build({})
    s1 = r["sets"][1]
    x, y = s1["xy"][2]
    for k in range(3):
        st.constraints_edit({"nest": 1, "op": "move", "i": 2, "x": x + (k + 1) * 1e-6, "y": y})
    q = st.constraints_delete({"nest": 1})
    assert not q["ok"] and q["confirm"] and q["message"] == "Delete the set for nest 2 and its 3 hand edits?"
    d = st.constraints_delete({"nest": 1, "confirm": True})
    assert d["ok"] and [s["nest"] for s in d["sets"]] == [0] and d["can_restore"] and not d["none"]
    back = st.constraints_restore({})
    assert [s["nest"] for s in back["sets"]] == [0, 1] and back["sets"][1]["edited"] == 3 and not back["can_restore"]
    assert np.allclose(back["sets"][1]["xy"][2], [x + 3e-6, y])
    assert not st.constraints_restore({})["ok"]


def test_generation_after_deleting_every_set_keeps_no_constraints(two_nests, tmp_path):
    st, req = two_nests
    st.constraints_build({})
    _gen(st)
    n_before = len(st.mesh.constraints)
    assert n_before > 0
    d = st.constraints_delete({"all": True})
    assert d["ok"] and d["sets"] == [] and d["none"] and d["dropped"] == [] and "no constraints" in d["message"]
    assert len(st.mesh.constraints) == n_before                 # the mesh already generated keeps its constraint edges
    _gen(st)
    assert len(st.mesh.constraints) == 0 and any("constraints: none" in t for t in st.job["log"])
    # kept in a project: reopened, generation still enforces none
    p = tmp_path / "p.om2c"
    assert st.save_project({"path": str(p), "state": {}})["ok"]
    st2 = type(st)(None, None)
    assert st2.load_project({"path": str(p)})["ok"] and st2._csets()["none"]
    # building sets again ends it
    st.constraints_build({})
    assert not st._csets()["none"]


def test_undoing_an_edit_makes_the_sets_current_again(two_nests):
    st, req = two_nests
    c1, dom = req["constraints"][0], req["nests"][0]["outline"]
    st.constraints_build({"nests": req["nests"]})
    stale = lambda: [s["stale"] for s in st._cset_payload()["sets"]]
    geom = lambda i: st.layers[i].info.get("geom", 0)
    assert stale() == [False, False] and geom(c1) == 0
    a = st.vector_edit({"id": c1, "op": "delete", "part": 0, "index": 5})
    assert a["ok"] and a["info"]["geom"] == 1 and all(stale())
    assert st.vector_edit({"id": c1, "op": "undo"})["info"]["geom"] == 0 and not any(stale())
    # another edit is another number, even at the same place in the history
    assert st.vector_edit({"id": c1, "op": "delete", "part": 0, "index": 7})["info"]["geom"] == 2 and all(stale())
    st.constraints_build({"nests": req["nests"]})
    assert not any(stale())
    st.vector_edit({"id": c1, "op": "undo"})                 # back before the state it was built from
    assert all(stale())
    assert st.vector_edit({"id": dom, "op": "undo"})["ok"] is False and geom(dom) == 0


def test_the_oldest_undo_leads_back_to_its_own_number():
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    i = st._register_layer(G.LineLayer("l", "", CRS.geographic(), [np.c_[np.linspace(-75, -74, 300), np.full(300, 38.0)]], [False]))["id"]
    for _ in range(105):
        assert st.vector_edit({"id": i, "op": "delete", "part": 0, "index": 3})["ok"]
    for _ in range(100):
        r = st.vector_edit({"id": i, "op": "undo"})
    assert r["info"]["geom"] == 5 and len(st.layers[i].parts[0]) == 295


def test_constraint_ticks_do_not_need_a_new_domain(two_nests):
    st, req = two_nests
    assert [s["points"] > 0 for s in st.constraints_build({"nests": req["nests"]})["sets"]] == [True, True]
    nests = [{**req["nests"][0], "constraints": []}, req["nests"][1]]
    r = st.constraints_build({"nests": nests, "page": {"nests": nests, "built": {}}})
    assert [s["nest"] for s in r["sets"] if s["points"]] == [1] and not any(s["stale"] for s in r["sets"])
    assert set(r["chain_nest"]) == {1} and len(r["chain_nest"]) == len(r["chains"])
    assert st.build["page"]["nests"][0]["constraints"] == []


def test_a_removed_layer_leaves_the_kept_settings(two_nests):
    st, req = two_nests
    c1 = req["constraints"][0]
    st.build_domain({**req, "page": {"nests": req["nests"], "layers": {str(c1): {"role": "constraint"}}, "built": {}}})
    r = st.remove_layer(c1)
    assert r["ok"]
    assert c1 not in st.build["page"]["nests"][0]["constraints"] and str(c1) not in st.build["page"]["layers"]
