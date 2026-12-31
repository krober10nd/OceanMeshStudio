"""Tests for the 1.5 workflows and viewer polish change (openspec/changes/add-workflows-and-viewer-polish)."""
import json
import re

import numpy as np
import pytest

from oceanmeshstudio import __version__ as VERSION
from oceanmeshstudio.synthetic import coastal_mesh


@pytest.fixture(scope="module")
def small():
    return coastal_mesh(3000, seed=5, defects=False)


# ----------------------------------------------------------------------------- A: version and commit, icons
def test_build_info_sources(tmp_path, monkeypatch):
    import oceanmeshstudio as O
    monkeypatch.setattr(O, "_BUILD", None)
    b = O.build_info()
    assert b["version"] == O.__version__ and re.fullmatch(r"\d+\.\d+\.\d+\S*", O.__version__)
    assert b["commit"] == "unknown" or len(b["commit"]) >= 7
    assert O.version_text().startswith(O.__version__ + " \u00b7 ")
    # a stamped _commit.txt (as git archive writes it) wins over git
    from pathlib import Path
    stamp = Path(O.__file__).with_name("_commit.txt")
    old = stamp.read_text()
    try:
        stamp.write_text("abc1234\n")
        monkeypatch.setattr(O, "_BUILD", None)
        assert O.build_info()["commit"] == "abc1234"
        assert O.version_text() == O.__version__ + " \u00b7 abc1234"
    finally:
        stamp.write_text(old)
        monkeypatch.setattr(O, "_BUILD", None)
    assert old.startswith("$Format:")            # the checked-in file is the git archive template


def test_meta_and_project_carry_the_build(small, tmp_path):
    from oceanmeshstudio.gui.server import State
    st = State(small, None)
    b = st.meta()["build"]
    assert b["version"] == VERSION and "text" in b
    r = st.save_project({"path": str(tmp_path / "p.om2c"), "state": {}})
    doc = json.loads((tmp_path / "p.om2c").read_text())
    assert doc["software"] == f"OceanMeshStudio {VERSION}" and doc["commit"] == b["commit"]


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
    assert capsys.readouterr().out.startswith(f"OceanMeshStudio {VERSION} \u00b7 ")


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


# ----------------------------------------------------------------------------- D: elevation model stacks
def _dem(name, x0, y0, nx, ny, d, value, holes=None, reads=None):
    """A geographic elevation model filled with `value` (NaN where holes is True); `reads` records every window read."""
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    z = np.full((ny, nx), value, np.float32)
    if holes is not None:
        z[holes(np.arange(ny)[:, None], np.arange(nx)[None, :])] = np.nan
    def reader(r0, r1, c0, c1, s):
        if reads is not None:
            reads.append((r1 - r0) * (c1 - c0) // max(s, 1) ** 2)
        return z[r0:r1:s, c0:c1:s]
    return G.RasterLayer(name, "", CRS.geographic(), nx, ny, x0, y0, d, -d, reader)


def test_stack_order_finest_wins_holes_filled_and_reorder(small):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    m = small
    lo, hi = m.xy.min(0), m.xy.max(0)
    coarse = _dem("coarse", lo[0] - 1, hi[1] + 1, 60, 60, 1 / 15, -100.0)           # 4 arc-minutes, covers all
    cx = 0.5 * (lo[0] + hi[0])
    fine = _dem("fine", cx, hi[1] + 0.01, 400, 400, 1 / 1200, -5.0,                  # 3 arc-seconds, east half
                holes=lambda r, c: (r < 120) & (c < 120))
    assert [L.name for L in G.coarse_to_fine([fine, coarse])] == ["coarse", "fine"]
    st = G.RasterStack.coarse_to_fine([fine, coarse])
    out, info = G.interp_depth(m, st, CRS.geographic(), method="linear")
    d = out.depth
    ll = m.xy
    on_fine = (ll[:, 0] > cx + 0.01) & (ll[:, 0] < cx + 400 / 1200 - 0.01) & (ll[:, 1] < hi[1] - 0.01 - 120 / 1200) & (ll[:, 1] > hi[1] + 0.01 - 400 / 1200 + 0.01)
    off_fine = ll[:, 0] < cx - 0.01
    assert on_fine.sum() > 20 and off_fine.sum() > 20
    assert np.allclose(d[on_fine], 5.0) and np.allclose(d[off_fine], 100.0)
    hole = (ll[:, 0] > cx + 0.01) & (ll[:, 0] < cx + 120 / 1200 - 0.01) & (ll[:, 1] > hi[1] + 0.01 - 120 / 1200 + 0.01)
    if hole.any():
        assert np.allclose(d[hole], 100.0)                       # the fine model's hole is filled by the coarse one
    rev, _ = G.interp_depth(m, G.RasterStack("rev", [fine, coarse]), CRS.geographic(), method="linear")
    assert np.allclose(rev.depth[on_fine], 100.0)                # reordered: the coarse model now wins everywhere
    # cell averaging works member by member too
    ca, info = G.interp_depth(m, st, CRS.geographic(), method="ca")
    assert np.allclose(ca.depth[on_fine], 5.0) and info["set"] == m.n_nodes


def test_elevation_on_grid_is_last_wins():
    from oceanmeshstudio.grid import Grid, elevation_on_grid
    from oceanmeshstudio.mesh import TransverseMercator
    from oceanmeshstudio import geodata as G
    coarse = _dem("coarse", -76.5, 39.0, 40, 40, 1 / 20, -100.0)
    fine = _dem("fine", -76.0, 38.6, 200, 200, 1 / 1000, -5.0)
    tm = TransverseMercator.centred_on(np.array([-76.2, -75.8]))
    x0, y0 = tm.forward(np.array([-76.1]), np.array([38.45]))[0]
    g = Grid(tm, x0, y0, 500.0, 60, 40)
    z1 = elevation_on_grid(g, [coarse, fine])
    z2 = elevation_on_grid(g, [fine, coarse])
    assert np.isclose(z1, -5.0).any() and np.isclose(z1, -100.0).any()   # the fine one wins on its footprint
    assert np.allclose(z2, -100.0)                               # listed first, it only fills; the coarse covers all
    z3 = elevation_on_grid(g, G.RasterStack("s", [coarse, fine]))
    assert np.array_equal(z1, z3, equal_nan=True)


def test_stack_reads_only_windows(small):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    reads = []
    lo, hi = small.xy.min(0), small.xy.max(0)
    big = _dem("global", -180.0, 90.0, 21600, 10800, 1 / 60, -50.0, reads=reads)   # 233 million cells, never read whole
    near = _dem("local", lo[0], hi[1], 100, 100, 0.001, -1.0)
    out, info = G.interp_depth(small, G.RasterStack("s", [big, near]), CRS.geographic(), method="ca")
    assert info["set"] == small.n_nodes and reads
    assert max(reads) < 0.01 * 21600 * 10800


def test_state_dem_stack(small):
    from oceanmeshstudio.gui.server import State
    st = State(small.copy(), None)
    lo, hi = st.mesh.xy.min(0), st.mesh.xy.max(0)
    a = st._register_layer(_dem("coarse", lo[0] - 1, hi[1] + 1, 60, 60, 1 / 15, -100.0))["id"]
    b = st._register_layer(_dem("fine", lo[0] - 0.01, hi[1] + 0.01, 1300, 1300, 1 / 1000, -5.0))["id"]
    # default: coarsest first, so the fine one wins
    assert [L.name for L in st._dem_stack()] == ["coarse", "fine"]
    r = st.interp({"layer": "stack", "method": "linear"})
    assert r["ok"] and "later ones taking precedence" in r["message"] and np.allclose(st.mesh.depth, 5.0)
    assert st.set_dem_order({"order": [b, a]})["ok"]
    assert [L.name for L in st._dem_stack()] == ["fine", "coarse"]
    st.interp({"layers": [b, a], "method": "linear"})
    assert np.allclose(st.mesh.depth, 100.0)
    assert not st.set_dem_order({"order": [999]})["ok"]
    # nodal values from the stack
    st.set_dem_order({"order": [a, b]})
    r = st.f13_set({"name": "sea_surface_height_above_geoid", "mode": "raster", "layer": "stack", "layers": [a, b]})
    from oceanmeshstudio import nodal as N
    assert r["ok"] and np.allclose(N.get(st.mesh, "sea_surface_height_above_geoid"), -5.0)
    # colouring without depths follows the stack: the fine model first
    assert [L.name for L in st._topobathy_layers()] == ["fine", "coarse"]


def test_nest_extent_from_all_its_elevation_models():
    from oceanmeshstudio.domain import Domain, Nest
    a = _dem("a", -76.0, 39.0, 10, 10, 0.1, -10.0)
    b = _dem("b", -75.5, 39.5, 10, 10, 0.1, -10.0)
    pts = Domain._extent_points(Nest("n", dems=[a, b], h0=1000))
    assert pts[0, 0] < -75.9 and pts[1, 0] > -74.7 and pts[1, 1] > 39.4 and pts[0, 1] < 38.2


# ----------------------------------------------------------------------------- E: wind forcing
def _track_file(tmp_path):
    """A made-up storm in the ATCF best-track layout (two rows at 12 UTC on the 25th: 34 and 50 knot radii)."""
    rows = []
    t0 = __import__("datetime").datetime(2026, 8, 24, 0)
    for k in range(13):                                         # every 6 hours, 24 Aug 00 UTC to 27 Aug 00 UTC
        t = t0 + __import__("datetime").timedelta(hours=6 * k)
        lat, lon = 250 + 5 * k, 900 + 4 * k                    # tenths of a degree: 25.0N 90.0W moving north-west
        v, p = 50 + 5 * k, 990 - 3 * k
        for rad in ((34, 50) if k == 6 else (34,)):
            rows.append(f"AL, 99, {t:%Y%m%d%H},   , BEST,   0, {lat:3d}N, {lon:4d}W, {v:3d}, {p:4d}, HU, {rad:3d}, NEQ,  100,  90,  60,  80, 1010,  200,  25,  65,   0,   L,   0,    ,   0,   0,     TESTSTORM, D,")
    p = tmp_path / "bal992026.dat"
    p.write_text("\n".join(rows) + "\n")
    return p


def test_read_best_track_and_fort22(tmp_path):
    import datetime as dt
    from oceanmeshstudio import wind as W
    tr = W.read_best_track(_track_file(tmp_path))
    assert len(tr.times) == 13 and tr.name == "TESTSTORM" and tr.basin == "AL" and tr.number == 99
    assert tr.lat[0] == 25.0 and tr.lon[0] == -90.0 and tr.vmax_kt[2] == 60 and tr.pc_mb[2] == 984 and tr.rmax_nm[0] == 25
    assert len(tr.lines[6]) == 2                                   # 34 and 50 knot rows of one time kept together
    s, e = dt.datetime(2026, 8, 25, 0), dt.datetime(2026, 8, 26, 0)
    assert W.track_cover(tr, s, e) == []
    p, n = W.write_fort22_track(tmp_path / "fort.22", tr, s, e)
    assert n == 7                                                  # 25 Aug 00..26 Aug 00 (5 times) plus one each side
    lines = p.read_text().splitlines()
    assert len(lines) == 8 and lines[0].split(",")[2].strip() == "2026082418"
    probs = W.track_cover(tr, dt.datetime(2026, 8, 23, 12), dt.datetime(2026, 8, 28, 0))
    assert "starts 12 hours after the run start" in probs[0] and "ends 24 hours before" in probs[1]
    with pytest.raises(ValueError, match="no best-track rows"):
        W.read_best_track(_bad(tmp_path))


def _bad(tmp_path):
    p = tmp_path / "bad.txt"
    p.write_text("not a track\n")
    return p


def test_owi_header_and_fort22(tmp_path):
    from oceanmeshstudio import wind as W
    p = tmp_path / "basin.win"
    p.write_text("Oceanweather WIN/PRE Format                            2026082400     2026082700\n"
                 "iLat=  81iLong= 121DX=0.2500DY=0.2500SWLat=15.00000SWLon=-100.0000DT=202608240000\n"
                 "  1.0000  2.0000\n"
                 "iLat=  81iLong= 121DX=0.2500DY=0.2500SWLat=15.00000SWLon=-100.0000DT=202608240015\n")
    h = W.read_owi_header(p)
    assert h["interval"] == 900 and f"{h['start']:%Y%m%d%H}" == "2026082400" and f"{h['end']:%Y%m%d%H}" == "2026082700"
    f = W.write_fort22_owi(tmp_path / "fort.22", multiplier=1.1)
    assert [ln.split()[0] for ln in f.read_text().splitlines()] == ["1", "0", "1.1"]


def test_make_f15_wind_lines(small, tmp_path):
    from oceanmeshstudio.fort15 import make_f15, write_fort15
    P = make_f15(small, "2026-08-25T00:00", "2026-08-27T00:00", 2.0, nws=8, wind={"storm": 1, "bladj": 0.9, "geofactor": 1}, ramp_days=0.5)
    assert P.nws == 8 and P.wtiminc == "2026 08 25 00 1 0.9 1" and P.nramp == 1 and P.dramp == 0.5
    text = write_fort15(tmp_path / "fort.15", P).read_text().splitlines()
    nws = next(i for i, l in enumerate(text) if "! NWS" in l)
    assert text[nws].split()[0] == "8"
    assert any(l.startswith("2026 08 25 00 1 0.9 1") and "WTIMINC" in l for l in text)
    assert any("NOUTM" in l for l in text) and any("NOUTGM" in l for l in text)
    P20 = make_f15(small, "2026-08-25T00:00", "2026-08-27T00:00", 2.0, nws=20, wind={"storm": 9, "bladj": 0.85, "geofactor": 0})
    assert P20.wtiminc == "2026 08 25 00 9 0.85 0"
    P12 = make_f15(small, "2026-08-25T00:00", "2026-08-27T00:00", 2.0, nws=12, wind={"interval": 900})
    assert P12.wtiminc == "900"
    with pytest.raises(ValueError, match="record interval"):
        make_f15(small, "2026-08-25", "2026-08-27", 2.0, nws=12)
    with pytest.raises(ValueError, match="not supported"):
        make_f15(small, "2026-08-25", "2026-08-27", 2.0, nws=19)
    planar = small.copy(); planar.geographic = False
    with pytest.raises(ValueError, match="wind forcing requires a geographic mesh"):
        make_f15(planar, "2026-08-25", "2026-08-27", 2.0, nws=8, wind={})


def test_state_writes_fort15_and_fort22(small, tmp_path):
    from oceanmeshstudio.gui.server import State
    st = State(small.copy(), None)
    trk = _track_file(tmp_path)
    info = st.wind_info({"path": str(trk), "start": "2026-08-25T00:00", "end": "2026-08-26T00:00"})
    assert info["ok"] and info["used"] == 7 and info["problems"] == [] and len(info["points"]) == 13
    late = st.wind_info({"path": str(trk), "start": "2026-08-23T12:00", "end": "2026-08-26T00:00"})
    assert "starts 12 hours after" in late["problems"][0]
    r = st.f15_write({"path": str(tmp_path / "fort.15"), "start": "2026-08-25T00:00", "end": "2026-08-26T00:00", "dt": 2,
                      "constituents": "", "wind": {"nws": 20, "track": str(trk), "storm": 99, "bladj": 0.9}})
    assert r["ok"] and "aswip" in r["message"], r
    assert (tmp_path / "fort.22").read_text().count("BEST") == 8
    assert "2026 08 25 00 99 0.9 1" in (tmp_path / "fort.15").read_text()


# ----------------------------------------------------------------------------- F: nested meshes, blend zones
@pytest.fixture(scope="module")
def parent_and_nests():
    from oceanmeshstudio.meshops import extract, remesh_patch
    from oceanmeshstudio import nodal as N
    base = coastal_mesh(4000, seed=7, defects=False)
    lo, hi = base.xy.min(0), base.xy.max(0)
    c = (lo + hi) / 2
    def nest(cx, cy, w, h, src=None):
        poly = np.array([[cx - w, cy - w], [cx + w, cy - w], [cx + w, cy + w], [cx - w, cy + w], [cx - w, cy - w]])
        e = extract(src if src is not None else base, poly).mesh
        m = remesh_patch(e, None, elements=np.arange(e.n_elems), h=h).mesh
        m.node_attrs["depth"] = np.full(m.n_nodes, 7.0)
        N.set_values(m, "mannings_n_at_sea_floor", np.full(m.n_nodes, 0.05))
        return m
    base.node_attrs["depth"] = np.full(base.n_nodes, 30.0)
    N.set_values(base, "mannings_n_at_sea_floor", np.full(base.n_nodes, 0.02))
    span = (hi - lo).min()
    n1 = nest(c[0], c[1] - 0.05 * span, 0.12 * span, 300.0)
    n2 = nest(c[0], c[1] - 0.05 * span, 0.05 * span, 150.0, src=n1)  # inside the first, finer
    return base, n1, n2


def test_merge_with_blend_zone_and_attributes(parent_and_nests):
    from oceanmeshstudio.meshops import merge, merge_zone
    from oceanmeshstudio.issues import find_issues
    from oceanmeshstudio.quality import element_quality
    from oceanmeshstudio import nodal as N
    base, n1, _ = parent_and_nests
    z3 = merge_zone(base, n1, gap=3)
    z6 = merge_zone(base, n1, gap=6)
    assert z3["zone"] and z3["lock"] and z3["footprint"] and z6["removed"] > z3["removed"]
    assert abs(z3["lock_m"] - 2 * merge_zone(base, n1, gap=3, lock=1)["lock_m"]) < 1e-6
    r = merge(base, n1, gap=3)
    m = r.mesh
    assert r.changed and r.info["zone_min_quality"] is not None
    assert not any(v.count for v in find_issues(m).issues.values() if v.severity == "error")
    worse = min(element_quality(base).min(), element_quality(n1).min())
    assert r.info["zone_min_quality"] >= min(worse, 0.5) - 1e-9, (r.info, worse)
    # attributes: every node has a value from the nearest input node; the nest's nodes keep theirs exactly
    nn = N.get(m, "mannings_n_at_sea_floor")[:, 0]
    assert np.isfinite(nn).all() and set(np.round(np.unique(nn), 6)) <= {0.02, 0.05}
    from scipy.spatial import cKDTree
    d, i = cKDTree(m.xy).query(n1.xy)
    interior = ~n1.boundary_nodes
    assert np.allclose(m.depth[i[(d < 1e-12) & interior]], 7.0)
    # lock distance 0: nothing outside the gap moves; a wider zone removes more
    still = merge(base, n1, gap=3, smooth=0)
    wide = merge(base, n1, gap=6)
    metres = merge(base, n1, width_m=3000.0)
    assert wide.info["removed"] > r.info["removed"] and still.info["smoothed"] == 0 and metres.info["zone"] == "3000 m"
    assert not merge(base, n1, width_m=1e7).changed                    # a zone over everything is refused


def test_merge_all_two_levels_and_undo(parent_and_nests):
    from oceanmeshstudio.meshops import merge_all
    from oceanmeshstudio.issues import find_issues
    base, n1, n2 = parent_and_nests
    out, steps = merge_all(base, [(n1, {"gap": 3}), (n2, {"gap": 3})])
    assert len(steps) == 2 and all(s["removed"] > 0 for s in steps)
    assert not any(v.count for v in find_issues(out).issues.values() if v.severity == "error")
    from oceanmeshstudio.quality import element_size
    assert element_size(out).min() < 0.6 * element_size(n1).min() * 2      # the finest nest is in


def test_state_nest_plan(parent_and_nests, tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.io import write_mesh
    base, n1, n2 = parent_and_nests
    p1, p2 = tmp_path / "n1.14", tmp_path / "n2.14"
    write_mesh(p1, n1); write_mesh(p2, n2)
    st = State(base.copy(), None)
    a = st.nest_add({"path": str(p1)})
    b = st.nest_add({"path": str(p2)})
    assert a["ok"] and b["ok"] and a["layer"]["kind"] == "lines"
    z = st.nest_zone({"step": a["step"], "settings": {"gap": 3}})
    assert z["ok"] and z["zone"] and z["lock"] and z["footprint"]
    z2 = st.nest_zone({"step": a["step"], "settings": {"gap": 3, "lock": 4}})
    assert z2["lock_m"] == pytest.approx(2 * z["lock_m"])
    pv = st.nest_preview({"step": a["step"], "settings": {"gap": 3}})
    assert pv["ok"] and pv["zone_min_quality"] is not None and len(pv["triangles"]) > 0
    n0 = st.mesh.n_nodes
    r = st.nest_merge_all({"steps": [{"step": a["step"], "settings": {"gap": 3}}, {"step": b["step"], "settings": {"gap": 3}}]})
    assert r["ok"] and len(r["steps"]) == 2 and st.mesh.n_nodes != n0
    st.undo_redo("undo")
    assert st.mesh.n_nodes == n0                                   # one undo step for the whole plan
    assert st.nest_remove({"step": b["step"]})["ok"]


def test_cli_merge_two_nests(parent_and_nests, tmp_path):
    from oceanmeshstudio.cli import main
    from oceanmeshstudio.io import read_mesh, write_mesh
    base, n1, n2 = parent_and_nests
    for nm, m in (("p.14", base), ("a.14", n1), ("b.14", n2)):
        write_mesh(tmp_path / nm, m)
    assert main(["merge", str(tmp_path / "p.14"), str(tmp_path / "a.14"), str(tmp_path / "b.14"), str(tmp_path / "out.14"),
                 "--zone", "3", "--smooth", "2"]) == 0
    out = read_mesh(tmp_path / "out.14")
    assert out.n_nodes > base.n_nodes
