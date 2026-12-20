"""What each mesh was made from and what was done to it: made_from on built layers, the mesh's history, earlier
meshes, kept in project files (change rework-inputs-layers-and-constraints, part F).

Author: Keith Roberts.
"""
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))


def _state():
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, OUTER, lines
    st = State(None, None)
    dom = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    sh = st._register_layer(COARSE, role="shoreline")["id"]
    req = {"nests": [{"name": "n", "outline": dom, "h0": 1500, "shorelines": [sh], "window": 0, "size": {"dis": 0.2, "max_el": 4000}}]}
    return st, req, dom, sh


def _gen(st):
    assert st.build_generate({"itmax": 15, "clean": False})["ok"]
    t0 = time.time()
    while st.job["running"] and time.time() - t0 < 300:
        time.sleep(0.2)
    assert st.job["done"] and st.job["error"] is None


def test_built_layers_name_their_inputs_and_the_mesh_its_history(tmp_path):
    st, req, dom, sh = _state()
    d = st.build_domain(req)
    for info in d["layers"]:
        assert sorted(info["made_from"]) == sorted([dom, sh]) and info["made_by"]["step"] == "domain"
    e = st.build_edgefx(req)
    assert e["layers"][0]["made_by"]["step"] == "size function"
    _gen(st)
    h = st.meta()["history"]
    assert h[0]["step"] == "generated" and h[0]["nodes"] == st.mesh.n_nodes
    assert set(h[0]["layers"]) == {i["id"] for i in d["layers"]} | {e["layers"][0]["id"]}
    assert set(h[0]["inputs"]) == {dom, sh}
    # later steps; hand edits counted together
    st.note_history("/api/move", {}, {"ok": True})
    st.note_history("/api/flip", {}, {"ok": True})
    st.note_history("/api/run", {}, {"ok": True, "changed": 0})          # nothing changed: not recorded
    st.note_history("/api/bc", {}, {"ok": True, "message": "boundaries: 2 open"})
    labels = [s["label"] for s in st.meta()["history"]]
    assert labels[1:] == ["2 hand edits", "boundaries made"]
    # generated again: the first mesh becomes an earlier mesh
    _gen(st)
    m = st.meta()
    assert m["earlier"][0]["history"][1]["label"] == "2 hand edits" and m["history"][0]["step"] == "generated"
    # project round trip, with layer ids renumbered
    p = tmp_path / "p.om2c"
    assert st.save_project({"path": str(p), "state": {}})["ok"]
    st2 = type(st)(None, None)
    st2._register_layer(st.layers[sh], role="shoreline")                # shifts the next ids
    r = st2.load_project({"path": str(p)})
    assert r["ok"]
    new = {v for v in r["idmap"].values()}
    m2 = st2.meta()
    assert m2["history"][0]["step"] == "generated" and set(m2["history"][0]["inputs"]) <= new
    assert len(m2["earlier"]) == 1 and m2["earlier"][0]["history"][0]["step"] == "generated"


def test_opening_a_mesh_starts_its_history(tmp_path):
    from oceanmeshstudio.io import write_mesh
    from oceanmeshstudio.synthetic import coastal_mesh
    from oceanmeshstudio.gui.server import State
    p = tmp_path / "m.14"
    write_mesh(p, coastal_mesh(500, seed=1, defects=False))
    st = State(None, None)
    assert st.open_mesh(str(p))["ok"]
    assert st.meta()["history"][0]["label"] == "opened m.14"
