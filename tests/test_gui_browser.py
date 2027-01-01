"""Viewer checks in headless Chrome (Playwright): one script per part in tests/browser/.  Skipped where node,
Playwright or Chrome is missing (set PLAYWRIGHT and CHROME to point at them)."""
import os
import shutil
import subprocess
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
NODE = shutil.which("node")
PLAYWRIGHT = os.environ.get("PLAYWRIGHT") or "/opt/npm-tools/node_modules/playwright"
CHROME = os.environ.get("CHROME") or "/usr/bin/google-chrome"
READY = bool(NODE) and Path(PLAYWRIGHT).exists() and Path(CHROME).exists()
pytestmark = pytest.mark.skipif(not READY, reason="needs node, Playwright and Chrome")


def run_part(name, state, env=None):
    from oceanmeshstudio.gui.server import make_handler
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(state))
    th = threading.Thread(target=httpd.serve_forever, daemon=True)
    th.start()
    try:
        url = f"http://127.0.0.1:{httpd.server_address[1]}/"
        r = subprocess.run([NODE, str(HERE / "browser" / "harness.js"), url, str(HERE / "browser" / f"{name}.js")],
                           capture_output=True, text=True, timeout=600,
                           env={**os.environ, "PLAYWRIGHT": PLAYWRIGHT, "CHROME": CHROME, **(env or {})})
        print(r.stdout)
        assert r.returncode == 0, r.stdout + r.stderr
    finally:
        httpd.shutdown()
        httpd.server_close()
        from oceanmeshstudio import cancel
        cancel.clear()                        # a Stop pressed in the page must not reach the next test


@pytest.fixture
def mesh_state():
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(3000, seed=4, defects=False)
    return State(m, None)


def test_part_a_viewer_fixes(mesh_state):
    run_part("part_a", mesh_state)


@pytest.fixture
def state_with_layers(mesh_state):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    z = -np.linspace(0, 50, 100 * 100, dtype=np.float32).reshape(100, 100)
    R = G.RasterLayer("dem", "", CRS.geographic(), 100, 100, -76.2, 38.8, 1 / 240, -1 / 240,
                      lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])
    mesh_state._register_layer(R)
    L = G.LineLayer("coast", "", CRS.geographic(), [np.c_[np.linspace(-76.1, -75.6, 60), np.full(60, 38.6)]], [False])
    mesh_state._register_layer(L, role="shoreline")
    return mesh_state


def test_look_and_motion(mesh_state):
    run_part("look_motion", mesh_state)


def test_part_b_layers_and_mesh_layer(state_with_layers):
    run_part("part_b", state_with_layers)


def test_part_c_table_and_inspect(state_with_layers):
    run_part("part_c", state_with_layers)


@pytest.fixture
def state_with_dems(mesh_state):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    lo, hi = mesh_state.mesh.xy.min(0), mesh_state.mesh.xy.max(0)
    fine = np.full((1300, 1300), -5.0, np.float32)
    coarse = np.full((60, 60), -100.0, np.float32)
    mesh_state._register_layer(G.RasterLayer("fine", "", CRS.geographic(), 1300, 1300, lo[0] - 0.01, hi[1] + 0.01, 1 / 1000, -1 / 1000,
                                             lambda r0, r1, c0, c1, s: fine[r0:r1:s, c0:c1:s]))
    mesh_state._register_layer(G.RasterLayer("coarse", "", CRS.geographic(), 60, 60, lo[0] - 1, hi[1] + 1, 1 / 15, -1 / 15,
                                             lambda r0, r1, c0, c1, s: coarse[r0:r1:s, c0:c1:s]))
    return mesh_state


def test_part_d_elevation_stack(state_with_dems):
    run_part("part_d", state_with_dems)


def test_part_e_wind(mesh_state, tmp_path):
    from test_workflows import _track_file
    trk = _track_file(tmp_path)
    run_part("part_e", mesh_state, {"TRACK": str(trk), "OUTDIR": str(tmp_path)})
    assert (tmp_path / "fort.22").exists() and "WTIMINC" in (tmp_path / "fort.15").read_text()


def test_part_f_nest_meshes(tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.io import write_mesh
    from oceanmeshstudio.meshops import extract, remesh_patch
    from oceanmeshstudio.synthetic import coastal_mesh
    base = coastal_mesh(4000, seed=7, defects=False)
    lo, hi = base.xy.min(0), base.xy.max(0)
    c, span = (lo + hi) / 2, (hi - lo).min()
    def nest(w, h, src):
        cx, cy = c[0], c[1] - 0.05 * span
        poly = np.array([[cx - w, cy - w], [cx + w, cy - w], [cx + w, cy + w], [cx - w, cy + w], [cx - w, cy - w]])
        e = extract(src, poly).mesh
        return remesh_patch(e, None, elements=np.arange(e.n_elems), h=h).mesh
    n1 = nest(0.12 * span, 300.0, base)
    n2 = nest(0.05 * span, 150.0, n1)
    write_mesh(tmp_path / "n1.14", n1); write_mesh(tmp_path / "n2.14", n2)
    run_part("part_f", State(base, None), {"NEST1": str(tmp_path / "n1.14"), "NEST2": str(tmp_path / "n2.14")})


def test_smoke_empty_viewer():
    from oceanmeshstudio.gui.server import State
    run_part("smoke", State(None, None))


def test_project_round_trip(mesh_state, tmp_path):
    from oceanmeshstudio.io import write_mesh
    from oceanmeshstudio.meshops import extract
    from oceanmeshstudio.tiff import write_tiff
    st = mesh_state
    m = st.mesh
    lo, hi = m.xy.min(0), m.xy.max(0)
    write_tiff(tmp_path / "fine.tif", np.full((400, 400), -5.0, np.float32), lo[0] - 0.01, hi[1] + 0.01, 1 / 300, 1 / 300, geographic=True)
    write_tiff(tmp_path / "coarse.tif", np.full((60, 60), -100.0, np.float32), lo[0] - 1, hi[1] + 1, 1 / 15, 1 / 15, geographic=True)
    st.add_layer(str(tmp_path / "fine.tif")); st.add_layer(str(tmp_path / "coarse.tif"))
    state_with_dems = st
    lo, hi = m.xy.min(0), m.xy.max(0)
    c, w = (lo + hi) / 2, (hi - lo).min() * 0.1
    poly = np.array([[c[0] - w, c[1] - w], [c[0] + w, c[1] - w], [c[0] + w, c[1] + w], [c[0] - w, c[1] + w], [c[0] - w, c[1] - w]])
    write_mesh(tmp_path / "nest.14", extract(m, poly).mesh)
    run_part("project", st, {"NEST1": str(tmp_path / "nest.14"), "PROJ": str(tmp_path / "p.om2c")})


def test_nest_shorelines(tmp_path):
    import json
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, INNER, OUTER, lines
    st = State(None, None)
    st._register_layer(lines("domain", OUTER[:-1]), role="domain")
    st._register_layer(lines("nest outline", INNER[:-1]), role="domain")
    st._register_layer(COARSE, role="shoreline")
    fine = tmp_path / "fine.geojson"
    ring = [[-75.25, 38.4], [-75.15, 38.4], [-75.15, 38.6], [-75.25, 38.6], [-75.25, 38.4]]
    fine.write_text(json.dumps({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {},
                    "geometry": {"type": "Polygon", "coordinates": [ring]}}]}))
    run_part("nest_shorelines", st, {"FINE": str(fine)})


def test_constraints_view():
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, OUTER, lines
    st = State(None, None)
    st._register_layer(lines("domain", OUTER[:-1]), role="domain")
    st._register_layer(COARSE, role="shoreline")
    t = np.linspace(0, 1, 40)
    st._register_layer(G.LineLayer("roads_and_levees_us_medium_shoreline_polygon", "", CRS.geographic(), [np.c_[-75.9 + 0.8 * t, np.full(40, 38.5)],
                                                                    np.c_[np.full(40, -75.7), 38.3 + 0.4 * t]], [False, False]), role="constraint")
    run_part("constraints_view", st)


def test_constraints_only_in_their_nest():
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, INNER, OUTER, lines
    st = State(None, None)
    st._register_layer(lines("domain", OUTER[:-1]), role="domain")
    st._register_layer(lines("nest outline", INNER[:-1]), role="domain")
    st._register_layer(COARSE, role="shoreline")
    t = np.linspace(0, 1, 80)
    st._register_layer(G.LineLayer("levee", "", CRS.geographic(), [np.c_[-75.7 + 0.45 * t, 38.5 + 0.0 * t]], [False]), role="constraint")
    run_part("constraints_nest", st)


def test_build_step_focus():
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, OUTER, lines
    st = State(None, None)
    st._register_layer(lines("domain", OUTER[:-1]), role="domain")
    st._register_layer(COARSE, role="shoreline")
    run_part("build_focus", st)


def test_progress_box_and_stop(tmp_path, monkeypatch):
    from oceanmeshstudio import tiff
    from oceanmeshstudio.gui.server import State
    z = np.cumsum(np.random.default_rng(0).normal(size=(512, 512)), axis=1).astype(np.float32)
    p = tmp_path / "slow.tif"
    tiff.write_tiff(p, z, -76, 39, 0.001, 0.001, epsg=4326, geographic=True, compression="deflate", tile=16)
    real = tiff._decode_block

    def slow(*a, **k):                        # about 3 s for the 1,024 blocks: time to see the box
        import time
        time.sleep(0.003)
        return real(*a, **k)
    monkeypatch.setattr(tiff, "_decode_block", slow)
    monkeypatch.setenv("OCEANMESHSTUDIO_WORKERS", "1")
    run_part("progress", State(None, None), {"SLOW_TIF": str(p)})


def test_empty_start(tmp_path):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.io import write_mesh
    from oceanmeshstudio.synthetic import coastal_mesh
    shore = tmp_path / "shore.geojson"
    G.write_features(str(shore), [([np.c_[np.linspace(-76, -75, 30), np.full(30, 38.5)]], {"name": "s"})], polygons=False)
    mesh = tmp_path / "m.14"
    write_mesh(str(mesh), coastal_mesh(800, seed=2, defects=False))
    run_part("empty_start", State(None, None), {"SHORE": str(shore), "MESH": str(mesh)})


def test_size_conflicts():
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, OUTER, lines
    st = State(None, None)
    st._register_layer(lines("domain", OUTER[:-1]), role="domain")
    st._register_layer(COARSE, role="shoreline")
    run_part("size_conflicts", st)


def _constraint_state():
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, OUTER, lines
    st = State(None, None)
    st._register_layer(lines("domain", OUTER[:-1]), role="domain")
    st._register_layer(COARSE, role="shoreline")
    t = np.linspace(0, 1, 60)
    st._register_layer(G.LineLayer("levee", "", CRS.geographic(), [np.c_[-75.9 + 0.45 * t, 38.55 + 0.08 * np.sin(4 * t)]], [False]),
                       role="constraint")
    return st


def test_constraint_step():
    run_part("constraint_step", _constraint_state())


def test_out_of_date_results_leave_the_map():
    run_part("stale_results", _constraint_state())


def test_constraint_edit():
    run_part("constraint_edit", _constraint_state())


def test_layer_icons():
    import json

    import numpy as np

    from oceanmeshstudio.geodata import topo_colours
    from oceanmeshstudio.gui.server import State
    z = np.array([[-60.0, -30.0, 20.0, 40.0]])
    run_part("layer_icons", State(None, None), {"TOPO": json.dumps(topo_colours(z, np.ones_like(z))[0, :, :3].tolist())})


def test_layer_tree():
    run_part("layer_tree", _constraint_state())


def test_debug_report(tmp_path, monkeypatch):
    import json
    import zipfile
    from oceanmeshstudio import debuglog
    from oceanmeshstudio.gui.server import State
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    monkeypatch.setattr(debuglog, "_file", None)
    monkeypatch.setattr(debuglog, "_file_path", None)
    rep = tmp_path / "rep.zip"
    run_part("debug_report", State(None, None), {"REPORT": str(rep)})
    with zipfile.ZipFile(rep) as z:
        txt = z.read("report.txt").decode()
        page = json.loads(z.read("page.json"))
    assert "added a shapefile that is not there" in txt
    kinds = {(e.get("kind"), e.get("message", "")[:30]) for e in page["events"]}
    assert ("console error", "test: a drawing call failed") in kinds
    assert any(k == "failed" and m.startswith("Could not load file.shp") for k, m in kinds)
    assert "/api/layer/add" in txt


def test_layer_remove(tmp_path):
    import json
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, INNER, OUTER, lines
    st = State(None, None)
    st._register_layer(lines("domain", OUTER[:-1]), role="domain")
    st._register_layer(lines("nest outline", INNER[:-1]), role="domain")
    st._register_layer(COARSE, role="shoreline")
    spare = tmp_path / "spare.geojson"
    spare.write_text(json.dumps({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {},
                     "geometry": {"type": "LineString", "coordinates": [[-75.6, 38.3], [-75.5, 38.35]]}}]}))
    run_part("layer_remove", st, {"SPARE": str(spare)})


def test_constraint_set_delete():
    run_part("cset_delete", _constraint_state())


def test_shoreline_edit(tmp_path):
    import json
    from oceanmeshstudio.gui.server import State
    coast = tmp_path / "coast.geojson"
    coast.write_text(json.dumps({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"name": "shore"},
                     "geometry": {"type": "LineString", "coordinates": [[-75.5 + 0.01 * k, 38.3 + 0.002 * (k % 3)] for k in range(60)]}}]}))
    run_part("shoreline_edit", State(None, None), {"COAST": str(coast)})
    assert (tmp_path / "coast_edited.geojson").exists()


@pytest.mark.parametrize("large", [False, True])
def test_patch_tool(large):
    import json
    from oceanmeshstudio.crs import lonlat_to_merc
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.meshops import extract
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(3000, seed=4, defects=False)
    lo, hi = m.xy.min(0), m.xy.max(0)
    c, w = 0.5 * (lo + hi), 0.08 * (hi - lo)
    box = np.array([[c[0] - w[0], c[1] - w[1]], [c[0] + w[0], c[1] - w[1]], [c[0] + w[0], c[1] + w[1]], [c[0] - w[0], c[1] + w[1]]])
    cut = extract(m, box, keep="outside").mesh                   # a hole to fill
    outer = box + np.array([3 * w[0], 0])                        # an area of elements to remesh
    merc = lambda b: lonlat_to_merc(b[:, 0], b[:, 1]).tolist()
    st = State(cut, None, leaf=400)
    if large:                                                    # as on a mesh of millions: only what is round the patch
        st.local_from = 0
        st._hook()
    run_part("patch", st, {"BOX": json.dumps(merc(box)), "OUTER": json.dumps(merc(outer))})


def test_file_text_is_escaped(tmp_path):
    import json
    from oceanmeshstudio.gui.server import State
    name = "coast<img src=y onerror=window.__xss2=1>"
    p = tmp_path / f"{name}.geojson"
    p.write_text(json.dumps({"type": "FeatureCollection", "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:OGC:1.3:CRS84"}},
                             "features": [{"type": "Feature", "properties": {},
                                           "geometry": {"type": "LineString", "coordinates": [[-75.5, 38.3], [-75.4, 38.35]]}}]}))
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    st = State(None, None)
    # a coordinate system whose name is markup, as a crafted .prj could give
    L = G.LineLayer("lines", "", CRS("tm", "UTM <img src=x onerror=window.__xss1=1>", -75.0, 0.9996, 500000.0, 0.0),
                    [np.array([[-75.5, 38.3], [-75.4, 38.35]])], [False])
    st._register_layer(L, role="shoreline")
    run_part("escape_text", st, {"LAYER": str(p)})


def test_delete_boundaries(tmp_path):
    from oceanmeshstudio.gui.server import State
    from test_boundary_delete import plate
    run_part("bc_delete", State(plate(), tmp_path / "a.14"))


def test_select_and_move_points_together():
    from test_shoreline_edit import _lines_state
    x = np.linspace(-75, -74, 21)
    st, _ = _lines_state([np.c_[x, np.full(21, 38.5)], np.c_[x, np.full(21, 38.6)]], [False, False])
    run_part("vector_group", st)


def test_weirs():
    from oceanmeshstudio.gui.server import State
    from test_weirs import BOX, STRAIGHT, UP, layer
    st = State(None, None)
    st._register_layer(layer("outline", [BOX], True), role="domain")
    st._register_layer(layer("one", [STRAIGHT]), role="weir")
    st._register_layer(layer("two", [UP]), role="weir")
    run_part("weirs", st)


def test_river_discharge(tmp_path):
    from oceanmeshstudio.gui.server import State
    from test_rivers import bay
    (tmp_path / "q.csv").write_text("date,Passaic,Hudson\n2026-01-01,40,300\n2026-01-02,90,800\n2026-01-03,60,500\n2026-01-04,50,400\n")
    run_part("rivers", State(bay(), tmp_path / "a.14"), {"TABLE": str(tmp_path / "q.csv"), "OUT": str(tmp_path)})
    assert (tmp_path / "fort.15").exists() and len((tmp_path / "fort.20").read_text().split()) == 1 + 4 * 10


def test_generation_run(tmp_path):
    from oceanmeshstudio.gui.server import State
    from test_generation_run import BOX, ISLAND, layer
    st = State(None, None)
    st._register_layer(layer("outline", [BOX], True), role="domain")
    st._register_layer(layer("coast", [ISLAND], True), role="shoreline")
    run_part("generation_run", st, {"OUT": str(tmp_path)})
    assert [p.name for p in tmp_path.glob("*.14")] == ["Delaware Bay v3.14"]


def test_add_node_and_drawing_keys(tmp_path):
    from oceanmeshstudio.gui.server import State
    from test_add_node import _dem
    from test_boundary_delete import plate
    st = State(plate(), tmp_path / "a.14")
    st._register_layer(_dem(400))
    run_part("add_node", st)


def test_nest_options_without_an_elevation_model():
    from test_layer_remove import _dem
    st = _constraint_state()
    st._register_layer(_dem())
    run_part("nest_options", st)


def test_shape_editing(tmp_path):
    run_part("shape_edit", _constraint_state(), {"PROJ": str(tmp_path / "p.om2c")})


def test_transitions_between_nests(tmp_path):
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.geodata import LineLayer
    from oceanmeshstudio.gui.server import State
    from test_transitions import COAST, INNER, OUTER
    st = State(None, None)
    for name, ring in (("outer", OUTER), ("inner", INNER)):
        st._register_layer(LineLayer(name, "", CRS.geographic(), [ring], [True]), role="domain")
    st._register_layer(COAST, role="shoreline")
    run_part("transitions", st, {"PROJ": str(tmp_path / "p.om2c")})


def test_part_j_walkthrough_on_a_large_mesh():
    import numpy as np
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(9000, seed=4, defects=False)
    rng = np.random.default_rng(1)
    v = rng.choice(np.flatnonzero(~m.locked_nodes()), 40, replace=False)
    size = np.sqrt(np.abs(m.signed_area()).mean()) / (111000 if m.geographic else 1)
    m.xy[v] += rng.uniform(-0.5, 0.5, (40, 2)) * size
    s = State(m, None, leaf=600)
    s.local_from = 0                                   # every edit takes the way of a large mesh
    s._hook()
    run_part("large_walk", s)
    assert s.undo and all(hasattr(u[0], "elem_moves") for u in s.undo)


def test_narrow_channels():
    from test_channels import bay, served
    run_part("channels", served(bay()))


def test_part_k_whole_globe_and_projections(monkeypatch, tmp_path):
    import numpy as np
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio import globe
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.gui.server import State
    from test_globe import world
    monkeypatch.setattr(globe, "PAUSE_H0", 300e3)              # a coarse mesh stands in for one below 4 km
    monkeypatch.setenv("OUT_DIR", str(tmp_path))
    s = State(None, None)
    s._register_layer(world(), role="shoreline")
    s._register_layer(G.LineLayer("box", "", CRS.geographic(), [np.array([[165, -5], [200, -5], [200, 20], [165, 20], [165, -5.0]])], [True]), role="domain")
    run_part("globe", s)


def test_domains_anywhere(monkeypatch, tmp_path):
    from oceanmeshstudio.gui.server import State
    from test_globe import world
    monkeypatch.setenv("OUT_DIR", str(tmp_path))
    s = State(None, None)
    s._register_layer(world(), role="shoreline")
    run_part("domains_anywhere", s)


def test_part_k_map_in_the_coordinate_system_of_the_mesh():
    import json
    import numpy as np
    from oceanmeshstudio.crs import CRS, lonlat_to_merc
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.mesh import Mesh
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(3000, seed=4, defects=False)
    xy = m.xy - m.xy.mean(axis=0)
    if m.geographic:
        xy = xy * 1e5
    crs = CRS.parse("utm 18N")                                    # well off its middle, where its north is turned on the web map
    s = State(Mesh(xy + [250e3, 4.5e6], m.tri, dict(m.node_attrs), dict(m.elem_attrs), m.boundaries, geographic=False), None, utm="utm 18N")
    X, Y = np.meshgrid([200e3, 250e3, 300e3], [4.45e6, 4.5e6, 4.55e6])
    ll = crs.to_lonlat(X.ravel(), Y.ravel())
    run_part("own_projection", s, {"PTS": json.dumps(lonlat_to_merc(ll[:, 0], ll[:, 1]).tolist())})


def test_processor_cores(monkeypatch, tmp_path):
    from oceanmeshstudio import parallel, speed
    from oceanmeshstudio.gui.server import State
    monkeypatch.setattr(parallel, "_file", lambda: tmp_path / "cores.json")
    monkeypatch.setattr(parallel, "_cores", None)
    was = speed.compare
    monkeypatch.setattr(speed, "compare", lambda **kw: asked.append(kw.pop("nodes", None)) or was(nodes=8000, iterations=4, **kw))
    asked = []
    monkeypatch.setattr(parallel, "available", lambda: 8)        # (a computer that suits the larger test)
    monkeypatch.setattr(parallel, "memory", lambda: 32e9)
    run_part("cores", State(None, None))
    assert asked[0] is None and len(asked) == 2 and asked[1] > 2e6


def test_evening_out_and_narrow_water(monkeypatch, tmp_path):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.gui.server import State
    from test_parallel import coast
    from test_regular import BOX
    import numpy as np
    monkeypatch.setenv("OUT_DIR", str(tmp_path))
    s = State(None, None)
    s._register_layer(coast(), role="shoreline")
    s._register_layer(G.LineLayer("box", "", CRS.geographic(), [np.vstack([BOX, BOX[:1]])], [True]), role="domain")
    run_part("even", s)


def test_fix_the_obvious_ones_together(tmp_path):
    import itertools
    import json
    from oceanmeshstudio import parallel as par
    from oceanmeshstudio.gui.batch import review_need
    from oceanmeshstudio.gui.server import State
    from test_fix_together import spoiled
    a, cases = {"n": 50, "worst": 0.4, "mean": 0.9, "angle": 25.0, "flagged": 5}, []
    for bnd, on, ring, fix, area, added, kind in itertools.product((False, True), (False, True), (1, 4, 9), (False, True), (0.0, 0.004, 0.123), (30, 1500), ("improve", "delete")):
        b = [{**a, "flagged": 0, "worst": 0.7}, {**a, "flagged": 8, "angle": 20.0}, {**a, "mean": 0.8, "worst": 0.38}, {"n": 0, "worst": None, "mean": None, "angle": None, "flagged": 0}][len(cases) % 4]
        f = {"bnd_changed": bnd, "on_boundary": on, "min_ring": ring, "fix_touched": fix, "area_change": area, "added": added}
        r = review_need(a, b, f, kind)
        cases.append([a, b, f, kind, [round(r["p"], 9), r["level"], [list(q) for q in r["reasons"]]]])
    (tmp_path / "cases.json").write_text(json.dumps(cases))
    with par.using(2):
        run_part("fix_together", State(spoiled(), "a.14", leaf=900), {"REVIEWS": str(tmp_path / "cases.json")})


def test_sample_harbor_and_tour(tmp_path):
    from oceanmeshstudio.gui.server import State
    run_part("sample_tour", State(None, None))


def test_autosave_and_restore(tmp_path, monkeypatch):
    from oceanmeshstudio import recovery as RC
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    nest = {"name": "a", "outline": "extent", "h0": 123, "source": "vector", "dems": [], "shorelines": [], "constraints": [], "enabled": True,
            "level": 0, "floodplain": "", "window": 0, "narrow": 0, "min_area": "",
            "size": {"use_dis": True, "dis": 0.15, "fs": 3, "wl": 30, "period": 12.42, "slp": 15, "fl": "none", "flarg": "", "ch": 0.5, "angle": 60, "min_el_ch": 100,
                     "max_el": "", "max_el_ns": "", "g": 0.2, "bounds": "", "dt": "", "cr_max": 0.5, "cr_min": ""}}
    for title in ("another", "before the crash"):                       # two viewers that ended with unsaved work
        st = State(coastal_mesh(1500, seed=2, defects=False), None)
        page = {"ui_layers": {}, "state": {"nests": [], "view": {"stage": 2}}}
        st.autosave({**page, "mark": "start"})
        st.set_title({"title": title})
        page["state"]["nests"] = [nest]
        assert st.autosave(page)["written"]
        RC._let_go(st._session._lock)
        RC._mine.discard(str(st._session.dir))
    run_part("autosave", State(None, None), {"PROJ": str(tmp_path / "p.om2c")})


def test_command_line_builds_the_viewers_mesh(tmp_path):
    from oceanmeshstudio import build_project, read_mesh
    from oceanmeshstudio.gui.server import State
    run_part("build_project", State(None, None), {"PROJ": str(tmp_path / "p.om2c"), "DIR": str(tmp_path)})
    r = build_project(tmp_path / "p.om2c", tmp_path / "line.14", depths=False, boundaries=False)
    a, b = read_mesh(tmp_path / "viewer.14"), read_mesh(tmp_path / "line.14")
    assert r["nodes"] == a.n_nodes and np.array_equal(a.xy, b.xy) and np.array_equal(a.tri, b.tri)


def test_transect(tmp_path):
    from oceanmeshstudio.gui.server import State
    run_part("transect", State(None, None), {"OUT": str(tmp_path / "section.csv")})
    assert len((tmp_path / "section.csv").read_text().splitlines()) > 100


def test_everyday_additions(tmp_path, monkeypatch):
    import json
    import struct
    from oceanmeshstudio import write_mesh
    from oceanmeshstudio.gui import files as F
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    m = coastal_mesh(3000, seed=4, defects=False)
    for n in ("old.14", "mesh.14"):
        write_mesh(tmp_path / n, m)
    F.remember(tmp_path / "old.14")
    lo, hi = m.xy.min(0), m.xy.max(0)
    ring = [[lo[0], hi[1]], [hi[0], hi[1]], [hi[0], hi[1] + 0.1], [lo[0], hi[1] + 0.1], [lo[0], hi[1]]]
    (tmp_path / "shore.geojson").write_text(json.dumps({"type": "Feature", "properties": {}, "geometry": {"type": "Polygon", "coordinates": [ring]}}))
    run_part("everyday", State(None, None), {"SHORE": str(tmp_path / "shore.geojson"), "MESH": str(tmp_path / "mesh.14"), "DIR": str(tmp_path), "PROJ": str(tmp_path / "p.om2c"), "PIC": str(tmp_path / "pic.png")})
    assert struct.unpack(">II", (tmp_path / "pic.png").read_bytes()[16:24]) == (1804, 1672)
    if os.environ.get("SHOTS"):
        shutil.copy(tmp_path / "pic.png", os.environ["SHOTS"])


def test_channels_time_step_and_report(tmp_path):
    from oceanmeshstudio.gui.server import State
    run_part("trust", State(None, None), {"CSV": str(tmp_path / "c.csv"), "REPORT": str(tmp_path / "r.html")})


def test_heights_from_points(tmp_path):
    from oceanmeshstudio.gui.server import State
    from tests.test_heights import survey
    survey(tmp_path / "crest.xyz", 5.1, 0.7)
    run_part("heights", State(None, None), {"XYZ": str(tmp_path / "crest.xyz")})


def test_over_land():
    from oceanmeshstudio.gui.server import State
    run_part("floodplain", State(None, None))


def test_matching_the_mesh_to_its_channels():
    from oceanmeshstudio.gui.server import State
    run_part("carry", State(None, None))


def test_making_the_mesh_allow_a_time_step():
    from oceanmeshstudio.gui.server import State
    run_part("stepfix", State(None, None))


def test_what_the_command_line_did(tmp_path):
    from test_changes import fixed_on_the_command_line
    run_part("done", fixed_on_the_command_line(tmp_path))


def test_improve_sections():
    """The sections of Improve mesh, and one place for the time step and the Courant number."""
    from oceanmeshstudio.gui.server import State
    run_part("improve_sections", State(None, None))


def test_the_mesh_as_it_forms():
    from oceanmeshstudio.gui.server import State
    run_part("forming", State(None, None))


def test_the_progress_box():
    from oceanmeshstudio.gui.server import State
    run_part("progress_box", State(None, None))


def test_generation_by_front(tmp_path, monkeypatch):
    import time

    from oceanmeshstudio import front
    from oceanmeshstudio.gui.server import State
    from test_generation_run import BOX, ISLAND, ROAD, layer
    st = State(None, None)
    st._register_layer(layer("outline", [BOX], True), role="domain")
    st._register_layer(layer("coast", [ISLAND], True), role="shoreline")
    t = np.linspace(0, 1, 40)
    near = np.array(ROAD, float)[0] + np.c_[0.2 * t, 0.0008 + 0.2 * t * 27 / 32 + 0.06 * np.maximum(0, t - 0.6)]      # beside the road, then off it
    st._register_layer(layer("roads", [ROAD, near], False), role="constraint")
    quick = front._round
    monkeypatch.setattr(front, "_round", lambda *b: (time.sleep(0.15), quick(*b))[1])      # slow enough for the page to ask while they are laid
    run_part("front", st, {"OUT": str(tmp_path)})


def test_too_coarse_for_schism(tmp_path, monkeypatch):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.io import read_mesh
    from test_coarse import fixed
    a, _, dem, dt = fixed(tmp_path)
    st = State(read_mesh(a), a, leaf=4000)
    st._register_layer(G.load_layer(dem))
    monkeypatch.setenv("COARSE_DT", str(dt))
    run_part("coarse", st)


def test_quit_and_the_menus(tmp_path, monkeypatch):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    run_part("quit", State(coastal_mesh(1500, seed=2, defects=False), str(tmp_path / "a.14")), {"PROJ": str(tmp_path / "p.om2c")})


def test_started_as_an_app_with_a_file(tmp_path, monkeypatch):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.io import write_mesh
    from oceanmeshstudio.synthetic import coastal_mesh
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    mesh = tmp_path / "a mesh & more.14"
    write_mesh(mesh, coastal_mesh(300, seed=1, defects=False))
    old = State(coastal_mesh(400, seed=2, defects=False), None)
    assert old.save_project({"path": str(tmp_path / "p.om2c"), "state": {"nests": [{"h0": 5, "name": "n", "outline": "extent", "size": {}}]}})["ok"]
    st = State(None, None)
    st.app = True
    run_part("app_start", st, {"MESH": str(mesh), "PROJ": str(tmp_path / "p.om2c")})
    import time
    for _ in range(60):
        if st.pages == 0:
            break
        time.sleep(0.5)
    assert st.pages == 0


def test_no_gaps_while_zooming():
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    run_part("zoom_gaps", State(coastal_mesh(4000, seed=2, defects=False), None))
