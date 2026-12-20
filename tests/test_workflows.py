"""Tests for the 1.5 workflows and viewer polish change (openspec/changes/add-workflows-and-viewer-polish)."""
import json

import numpy as np
import pytest

from oceanmeshstudio.synthetic import coastal_mesh


@pytest.fixture(scope="module")
def small():
    return coastal_mesh(3000, seed=5, defects=False)


# ----------------------------------------------------------------------------- A: version and commit, icons
def test_build_info_sources(tmp_path, monkeypatch):
    import oceanmeshstudio as O
    monkeypatch.setattr(O, "_BUILD", None)
    b = O.build_info()
    assert b["version"] == O.__version__ == "1.5.0"
    assert b["commit"] == "unknown" or len(b["commit"]) >= 7
    assert O.version_text().startswith("1.5.0 \u00b7 ")
    # a stamped _commit.txt (as git archive writes it) wins over git
    from pathlib import Path
    stamp = Path(O.__file__).with_name("_commit.txt")
    old = stamp.read_text()
    try:
        stamp.write_text("abc1234\n")
        monkeypatch.setattr(O, "_BUILD", None)
        assert O.build_info()["commit"] == "abc1234"
        assert O.version_text() == "1.5.0 \u00b7 abc1234"
    finally:
        stamp.write_text(old)
        monkeypatch.setattr(O, "_BUILD", None)
    assert old.startswith("$Format:")            # the checked-in file is the git archive template


def test_meta_and_project_carry_the_build(small, tmp_path):
    from oceanmeshstudio.gui.server import State
    st = State(small, None)
    b = st.meta()["build"]
    assert b["version"] == "1.5.0" and "text" in b
    r = st.save_project({"path": str(tmp_path / "p.om2c"), "state": {}})
    doc = json.loads((tmp_path / "p.om2c").read_text())
    assert doc["software"] == "OceanMeshStudio 1.5.0" and doc["commit"] == b["commit"]


def test_icon_files_exist():
    from oceanmeshstudio.gui.server import HERE, ICON_FILES
    for name in ICON_FILES:
        data = (HERE / "icons" / name).read_bytes()
        assert len(data) > 1000
    assert (HERE / "icons" / "favicon.ico").read_bytes()[:4] == b"\x00\x00\x01\x00"
    html = (HERE / "index.html").read_text()
    assert 'href="/favicon.ico"' in html and 'href="/apple-touch-icon.png"' in html


def test_version_flag(capsys):
    from oceanmeshstudio.cli import main
    with pytest.raises(SystemExit):
        main(["--version"])
    assert capsys.readouterr().out.startswith("OceanMeshStudio 1.5.0 \u00b7 ")


# ----------------------------------------------------------------------------- B: layer resolution, mesh name
def test_raster_and_line_resolution():
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    srtm = G.RasterLayer("srtm", "", CRS.geographic(), 2400, 2400, -80.0, 45.0, 1 / 240, -1 / 240, None)
    r = G.layer_resolution(srtm)
    assert r["units"] == "degrees" and abs(r["arcsec"] - 15.0) < 1e-9
    assert abs(r["dy_m"] - 460.7) < 1.0 and 300 < r["dx_m"] < 400           # cos(40 N) x 463 m
    assert G.resolution_text(r).startswith("15 arc-second cells (0.00417 degrees; about 461 m north-south")
    utm = CRS.parse("utm 18N")
    lid = G.RasterLayer("lidar", "", utm, 100, 100, 500000.0, 4400000.0, 3.0, -3.0, None)
    assert G.resolution_text(G.layer_resolution(lid)) == "3 m cells"
    # a line in UTM with points every 100 m, one repeated point and one 10 m step
    x = np.r_[np.arange(0, 10001, 100.0), 10000.0, 10010.0]
    ll = utm.to_lonlat(500000 + x, np.full(len(x), 4400000.0))
    r = G.layer_resolution(G.LineLayer("line", "", utm, [ll], [False]))
    assert r["units"] == "m" and abs(r["median"] - 100) < 1e-3 and r["smallest"] < 100
    gl = G.layer_resolution(G.LineLayer("geo", "", CRS.geographic(), [ll], [False]))
    assert gl["units"] == "degrees" and abs(gl["median_m"] - 100) < 1.0


def test_resolution_of_a_huge_layer_is_sampled():
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    t = np.linspace(0, 2 * np.pi, 2_000_001)[:-1]
    ring = np.c_[np.cos(t), np.sin(t)] * 10
    r = G.layer_resolution(G.LineLayer("big", "", CRS.geographic(), [ring], [True]), max_segments=50_000)
    step = 2 * np.pi * 10 / 2_000_000
    assert abs(r["median"] - step) / step < 1e-3


def test_state_layer_info_has_crs_and_resolution(small):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.gui.server import State
    st = State(small, None)
    z = np.zeros((50, 50), np.float32)
    R = G.RasterLayer("dem", "", CRS.geographic(), 50, 50, -76.0, 39.0, 0.01, -0.01, lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])
    info = st._register_layer(R)
    assert info["crs"].startswith("geographic") and "degree" in info["resolution_text"]
    L = G.LineLayer("line", "", CRS.geographic(), [np.array([[-75.5, 38.5], [-75.4, 38.5], [-75.3, 38.5]])], [False])
    info = st._register_layer(L)
    assert info["resolution"]["kind"] == "spacing" and abs(info["resolution"]["median"] - 0.1) < 1e-9


def test_rename_mesh_is_undoable_and_written(small, tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.io import read_mesh
    st = State(small.copy(), None)
    old = st.mesh.title
    r = st.set_title({"title": "  Delaware   Bay v3 "})
    assert r["ok"] and r["title"] == "Delaware Bay v3" and st.meta()["title"] == "Delaware Bay v3"
    assert np.shares_memory(st.mesh.xy, st.undo[-1][0].xy)  # the arrays are shared, not copied
    assert not st.set_title({"title": "   "})["ok"]
    st.save(str(tmp_path / "out.14"))
    assert (tmp_path / "out.14").read_text().splitlines()[0] == "Delaware Bay v3"
    assert read_mesh(tmp_path / "out.14").title == "Delaware Bay v3"
    st.undo_redo("undo")
    assert st.mesh.title == old


# ----------------------------------------------------------------------------- C: Manning's n table, inspect
def test_table_rows_round_trip_and_edits(tmp_path):
    from oceanmeshstudio import nodal as N
    T = N.read_table("nlcd")
    rows, default = N.table_rows(T)
    assert default == {"mannings": 0.02, "canopy": 1.0, "z0": 0.001}
    assert {"class": 41, "name": "Deciduous forest", "mannings": 0.1, "canopy": 0.0, "z0": 0.65} in rows
    for r in rows:
        if r["class"] == 90:
            r["mannings"] = 0.12
    T2 = N.table_from_rows(rows, default, name="nlcd (edited)")
    assert T2.lut("mannings")[90] == 0.12 and T2.lut("mannings")[41] == 0.1
    p = N.write_table(tmp_path / "mine.txt", T2, source="nlcd")
    T3 = N.read_table(str(p))
    assert np.allclose(T3.lut("mannings")[T3.classes], T2.lut("mannings")[T2.classes]) and T3.default == T2.default
    assert T3.labels[list(T3.classes).index(90)] == "Woody wetlands"
    with pytest.raises(ValueError, match="twice"):
        N.table_from_rows(rows + [rows[0]], default)
    with pytest.raises(FileExistsError):
        N.write_table(p, T2)


def test_state_landcover_with_an_edited_table(tmp_path):
    from test_oceanmeshstudio import _landcover_case
    from oceanmeshstudio import nodal as N
    from oceanmeshstudio.gui.server import State
    R, cls, m, ll, rc = _landcover_case()
    st = State(m, None, utm="18N")
    lid = st._register_layer(R)["id"]
    r = st.landcover_table({"table": "nlcd"})
    assert r["ok"] and r["builtin"] and len(r["rows"]) > 15
    rows = r["rows"]
    for row in rows:
        if row["class"] == 42:
            row["mannings"] = 0.5                               # evergreen forest made very rough
    base = st.f13_set({"name": "mannings_n_at_sea_floor", "mode": "landcover", "layer": lid, "table": "nlcd"})
    assert base["ok"], base
    n0 = N.get(st.mesh, "mannings_n_at_sea_floor")[:, 0].copy()
    ed = st.f13_set({"name": "mannings_n_at_sea_floor", "mode": "landcover", "layer": lid, "table": "nlcd",
                     "table_rows": rows, "table_default": r["default"]})
    assert ed["ok"] and "edited" in ed["message"]
    n1 = N.get(st.mesh, "mannings_n_at_sea_floor")[:, 0]
    forest = rc[1] < 420 // 3 - 5
    assert (n1[forest] > n0[forest] + 0.2).all() and np.allclose(n1[~forest & (rc[1] > 2 * 420 // 3 + 5)], n0[~forest & (rc[1] > 2 * 420 // 3 + 5)])
    s = st.landcover_save_table({"path": str(tmp_path / "t.txt"), "rows": rows, "default": r["default"], "source": "nlcd"})
    assert s["ok"] and N.read_table(str(tmp_path / "t.txt")).lut("mannings")[42] == 0.5


def test_attribute_default_is_shown_set_and_written(small, tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio import nodal as N
    st = State(small.copy(), None)
    info = {a["name"]: a for a in st.f13_info()["attributes"]}
    assert info["mannings_n_at_sea_floor"]["default"] == [0.02] and not info["mannings_n_at_sea_floor"]["default_set"]
    assert st.f13_default({"name": "mannings_n_at_sea_floor", "value": "0.025"})["ok"]
    info = {a["name"]: a for a in st.f13_info()["attributes"]}
    assert info["mannings_n_at_sea_floor"]["default"] == [0.025] and info["mannings_n_at_sea_floor"]["default_set"]
    st.f13_set({"name": "mannings_n_at_sea_floor", "mode": "default"})          # one value everywhere = the default
    assert np.allclose(N.get(st.mesh, "mannings_n_at_sea_floor"), 0.025)
    v = N.get(st.mesh, "mannings_n_at_sea_floor").copy(); v[:10] = 0.05
    N.set_values(st.mesh, "mannings_n_at_sea_floor", v)
    # the default is written even though 0.025 is also the most common value; force a less common one
    assert st.f13_default({"name": "mannings_n_at_sea_floor", "value": "0.05"})["ok"]
    st.f13_io({"op": "write", "path": str(tmp_path / "fort.13")})
    lines = (tmp_path / "fort.13").read_text().splitlines()
    assert lines[6].strip() == "0.05"                       # name, units, count, default
    assert st.f13_default({"name": "mannings_n_at_sea_floor", "reset": True})["default"] == [0.02]


def test_inspect_values(small):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio import nodal as N
    st = State(small.copy(), None)
    e = 250
    t = st.mesh.tri[e]
    c = st.merc[t].mean(axis=0)
    q = st.inspect({"x": c[0], "y": c[1], "field": "quality"})
    assert q["ok"] and q["kind"] == "element" and q["element"] == e + 1
    assert abs(q["value"] - float(st.field("quality")[e])) < 1e-6
    d = st.inspect({"x": c[0], "y": c[1], "field": "depth"})
    assert d["kind"] == "node" and np.allclose(d["node_values"], st.mesh.depth[t])
    assert abs(d["at_point"] - st.mesh.depth[t].mean()) < 1e-6                # centroid: the mean of the three
    z = st.inspect({"x": c[0], "y": c[1], "field": "elevation"})
    assert np.allclose(z["node_values"], -st.mesh.depth[t])
    near = st.merc[t[1]] * 0.9 + c * 0.1
    assert st.inspect({"x": near[0], "y": near[1], "field": "depth"})["nearest"]["node"] == t[1] + 1
    v = np.zeros((st.mesh.n_nodes, 12)); v[:, 3] = np.arange(st.mesh.n_nodes)
    N.set_values(st.mesh, "surface_directional_effective_roughness_length", v)
    w = st.inspect({"x": c[0], "y": c[1], "field": "f13:surface_directional_effective_roughness_length:max"})
    assert w["kind"] == "node" and np.allclose(w["node_values"], t) and len(w["all_values"][0]) == 12
    assert not st.inspect({"x": 99.0, "y": 99.0, "field": "quality"})["ok"]
