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
