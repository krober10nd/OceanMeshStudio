"""Removing a layer removes everything about it (change add-patches-shoreline-edits-and-cleanup, part B).

Author: Keith Roberts.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))


def _dem():
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    z = -np.linspace(0, 50, 120 * 120, dtype=np.float32).reshape(120, 120)
    return G.RasterLayer("dem", "", CRS.geographic(), 120, 120, -76.5, 39.2, 1 / 100, -1 / 100,
                         lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])


def _state():
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, INNER, OUTER, lines
    st = State(None, None)
    dom = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    inner = st._register_layer(lines("inset", INNER[:-1]), role="domain")["id"]
    sh = st._register_layer(COARSE, role="shoreline")["id"]
    dem = st._register_layer(_dem())["id"]
    dem2 = st._register_layer(_dem())["id"]
    st.set_dem_order({"order": [dem, dem2]})
    nests = [{"name": "outer", "outline": dom, "h0": 1500, "shorelines": [sh], "dems": [dem, dem2], "constraints": [],
              "size": {"dis": 0.2, "max_el": 4000}},
             {"name": "inset", "outline": inner, "h0": 600, "shorelines": [sh], "dems": [dem], "constraints": [],
              "size": {"dis": 0.2, "max_el": 2000}}]
    return st, {"nests": nests}, dict(dom=dom, inner=inner, sh=sh, dem=dem, dem2=dem2)


def _everything(st):
    """Every place a layer could linger, as text."""
    return json.dumps({"meta": st.meta(), "summary": st.debug_summary(), "build": st.build.get("nests"),
                       "order": st.dem_order, "layers": [L.info for L in st.layers.values()]}, default=str)


def test_dry_run_lists_uses_and_removal_cleans_every_reference(tmp_path):
    st, req, ids = _state()
    d = st.build_domain(req)
    assert d["ok"]
    q = st.remove_layer(ids["sh"], dry_run=True, nests=req["nests"])
    assert q["uses"][:2] == ["nest 1 (shoreline)", "nest 2 (shoreline)"] and ids["sh"] in st.layers
    assert any(u.startswith("made from it:") for u in q["uses"])          # the meshing boundary and region
    q = st.remove_layer(ids["inner"], dry_run=True, nests=req["nests"])
    assert q["uses"] == ["nest 2 (outline): the nest is removed with it"] + [u for u in q["uses"][1:]]
    q = st.remove_layer(ids["dem2"], dry_run=True, nests=req["nests"])
    assert "nest 1 (elevation model)" in q["uses"] and "the elevation model stack" in q["uses"]
    # remove the shoreline, the inset's outline and an elevation model
    names = {k: st.layers[v].name for k, v in ids.items()}
    for k in ("sh", "inner", "dem2"):
        r = st.remove_layer(ids[k], nests=req["nests"])
        assert r["ok"] and r["removed"]
        req["nests"] = st.clean_nests(req["nests"], ids[k])
    assert [n["name"] for n in st.build["nests"]] == ["outer"]           # the inset went with its outline
    assert st.build["nests"][0]["shorelines"] == [] and st.build["nests"][0]["dems"] == [ids["dem"]]
    assert st.dem_order is None or st.dem_order == [ids["dem"]]
    text = _everything(st)
    for k in ("sh", "inner", "dem2"):
        assert f'"id": {ids[k]},' not in text
    # the built layers keep only the shoreline's name, marked removed
    for L in st.layers.values():
        if L.info.get("made_by", {}).get("step") == "domain":
            assert ids["sh"] not in L.info["made_from"] and names["sh"] in L.info["removed_inputs"]
    # a saved project holds no path, id or reference of the removed layers
    p = tmp_path / "p.om2c"
    assert st.save_project({"path": str(p), "state": {"nests": req["nests"]}})["ok"]
    doc = json.loads(p.read_text())
    kept = {e["id"] for e in doc["layers"]}                               # (layers made in memory with no file are not kept)
    assert ids["dom"] in kept and not kept & {ids["sh"], ids["inner"], ids["dem2"]}
    refs = {n["outline"] for n in doc["state"]["nests"]} | {i for n in doc["state"]["nests"]
                                                            for k in ("shorelines", "dems", "constraints") for i in n[k]}
    assert not refs & {ids["sh"], ids["inner"], ids["dem2"]}
    st2 = type(st)(None, None)
    assert st2.load_project({"path": str(p)})["ok"]
    assert names["sh"] not in [L.name for L in st2.layers.values()] and names["inner"] not in [L.name for L in st2.layers.values()]


def test_mesh_history_keeps_only_the_name():
    st, req, ids = _state()
    req["nests"] = req["nests"][:1]
    st.build_domain(req)
    st.build_edgefx(req)
    assert st.build_generate({"itmax": 10, "clean": False})["ok"]
    t0 = time.time()
    while st.job["running"] and time.time() - t0 < 300:
        time.sleep(0.2)
    h = st.meta()["history"][0]
    assert ids["sh"] in h["inputs"]
    name = st.layers[ids["sh"]].name
    st.remove_layer(ids["sh"], nests=req["nests"])
    h = st.meta()["history"][0]
    assert ids["sh"] not in h["inputs"] and str(ids["sh"]) not in h["names"] and h["removed"] == [name]


def test_unused_layer_has_no_uses():
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import lines
    st = State(None, None)
    a = st._register_layer(lines("spare", np.array([[-75, 38], [-74.9, 38.1], [-74.8, 38.0]])))["id"]
    assert st.remove_layer(a, dry_run=True, nests=[])["uses"] == []
    assert st.remove_layer(a, nests=[])["removed"] and a not in st.layers
