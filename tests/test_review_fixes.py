"""Fixes from the review of pull request #1 (change fix-pr1-review).

Author: Keith Roberts.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
M = 111_195.0


# ----------------------------------------------------------------------------- vector checks and fixes
def test_open_bow_tie_is_a_self_crossing():
    from oceanmeshstudio.vectors import check_lines, fix_lines
    d = 1000 / M                                                  # 1 km in degrees
    bow = np.array([[-1, -1], [1, 1], [-1, 1], [1, -1]], float) * d + [-75.0, 0.0]
    rep = check_lines([bow], [False], h0=100)
    assert rep.counts().get("crossing_self") == 1
    parts, closed, done = fix_lines([bow], [False], h0=100, kinds={"crossing_self"})
    assert done.get("crossing_self") == 1
    assert check_lines(parts, closed, h0=100).counts().get("crossing_self") is None


def test_gap_measured_without_shear():
    """An 850 m northward gap at 75 W, 40 N is within a 1,000 m gap check (it read as 1,111 m before)."""
    from oceanmeshstudio.vectors import check_lines
    a = np.c_[np.linspace(-75.02, -75.0, 10), np.full(10, 40.0)]
    b = np.c_[np.full(10, -75.0), 40.0 + 850 / M + np.linspace(0, 0.02, 10)]
    rep = check_lines([a, b], [False, False], h0=1000)
    gaps = [i for i in rep.issues if i.kind == "gap"]
    assert gaps and abs(gaps[0].value - 850) < 5


def test_duplicates_keep_vertex_order_and_closure():
    from oceanmeshstudio.vectors import check_lines, geometry_key
    sq = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float) * 0.01 + [-75, 38]
    other_order = sq[[0, 2, 1, 3]]                                 # the same points, another path
    assert geometry_key(sq, True) == geometry_key(np.roll(sq, 2, axis=0), True) == geometry_key(sq[::-1], True)
    assert geometry_key(sq, True) != geometry_key(other_order, True)
    assert geometry_key(sq, True) != geometry_key(sq, False)
    assert geometry_key(sq, False) == geometry_key(sq[::-1], False)
    rep = check_lines([sq, other_order], [True, True], h0=10)
    assert "duplicate" not in rep.counts() and rep.counts().get("crossing_other")


def test_douglas_peucker_keeps_a_line_that_turns_back():
    from oceanmeshstudio.vectors import douglas_peucker
    q = np.array([[0, 0], [1000, 0], [100, 0]], float) / M + [-75.0, 0.0]
    assert len(douglas_peucker(q, False, 10.0)) == 3


# ----------------------------------------------------------------------------- coordinate systems and files
ALBERS = ('PROJCS["Custom_Albers",GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],'
          'PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Albers"],PARAMETER["False_Easting",0.0],'
          'PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",-96.0],PARAMETER["Standard_Parallel_1",29.5],'
          'PARAMETER["Standard_Parallel_2",45.5],PARAMETER["Latitude_Of_Origin",23.0],UNIT["Meter",1.0]]')


def test_wkt_without_epsg_can_be_written_and_read_back():
    from oceanmeshstudio.crs import CRS
    c = CRS.from_wkt(ALBERS)
    c2 = CRS.parse(c.spec())
    lon, lat = np.array([-80.0, -70.0]), np.array([35.0, 42.0])
    assert c2.kind == "aea" and np.allclose(c.from_lonlat(lon, lat), c2.from_lonlat(lon, lat))


def test_project_mesh_to_a_custom_albers_prj(tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    (tmp_path / "albers.prj").write_text(ALBERS)
    st = State(coastal_mesh(800, seed=2, defects=False), None)
    r = st.project({"to": str(tmp_path / "albers.prj")})
    assert r["ok"], r
    assert not st.mesh.geographic


def test_ww3_refuses_projected_nodes_and_schism_checks_both_files(tmp_path):
    from oceanmeshstudio.io import write_schism, write_ww3
    from oceanmeshstudio.mesh import Mesh
    m = Mesh(np.array([[0, 0], [1000, 0], [0, 1000.0]]), np.array([[0, 1, 2]]), {}, {}, [], None, None, False)
    with pytest.raises(ValueError):
        write_ww3(tmp_path / "g.msh", m)
    ll = np.array([[-75, 38], [-74.99, 38], [-75, 38.01]])
    (tmp_path / "hgrid.ll").write_text("keep me")
    with pytest.raises(FileExistsError):
        write_schism(tmp_path / "hgrid.gr3", m, lonlat=ll)
    assert (tmp_path / "hgrid.ll").read_text() == "keep me" and not (tmp_path / "hgrid.gr3").exists()


def test_corrupt_lzw_is_refused():
    from oceanmeshstudio.tiff import _lzw_segment
    with pytest.raises(ValueError):
        _lzw_segment(np.array([65, 259]))
    assert bytes(_lzw_segment(np.array([65, 258]))) == b"AAA"           # KwKwK: a code that names the entry it makes


# ----------------------------------------------------------------------------- tides
def test_time_zone_aware_dates():
    import datetime as dt
    from oceanmeshstudio.tides import _datenum
    naive = _datenum(dt.datetime(2026, 9, 1, 12))
    assert _datenum("2026-09-01T12:00:00+00:00") == naive == _datenum("2026-09-01T12:00:00Z")
    assert abs(_datenum(dt.datetime(2026, 9, 1, 8, tzinfo=dt.timezone(dt.timedelta(hours=-4)))) - naive) < 1e-9


def test_tpxo_point_with_zero_real_part_is_wet(tmp_path):
    from scipy.io import netcdf_file
    from oceanmeshstudio.tides import boundary_tides
    lon = np.linspace(-77, -73, 9); lat = np.linspace(36, 40, 9)
    f = netcdf_file(str(tmp_path / "h.nc"), "w")
    f.createDimension("nc", 1); f.createDimension("nx", 9); f.createDimension("ny", 9); f.createDimension("nct", 4)
    f.createVariable("lon_z", "d", ("nx",))[:] = lon
    f.createVariable("lat_z", "d", ("ny",))[:] = lat
    c = f.createVariable("con", "c", ("nc", "nct")); c[:] = np.array([list("m2  ")], "S1")
    re = f.createVariable("hRe", "d", ("nc", "nx", "ny")); im = f.createVariable("hIm", "d", ("nc", "nx", "ny"))
    re[:] = 0.0                                                    # a 90 degree phase everywhere: real part zero
    im[:] = -0.5
    f.close()
    out = boundary_tides(np.array([-75.0]), np.array([38.0]), ["M2"], str(tmp_path / "h.nc"))
    amp, ph = out["M2"]
    assert np.allclose(amp, 0.5) and np.allclose(ph, 90.0)


# ----------------------------------------------------------------------------- nodal attributes
def _attr_state():
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(800, seed=2, defects=False)
    return State(m, None)


def test_project_keeps_nodal_attributes_and_their_defaults(tmp_path):
    st = _attr_state()
    assert st.f13_set({"name": "mannings_n_at_sea_floor", "mode": "default", "value": "0.031"})["ok"]
    assert st.f13_default({"name": "advection_state", "value": "-3"})["ok"]
    assert st.f13_set({"name": "advection_state", "mode": "default", "value": "-3"})["ok"]
    assert st.save_project({"path": str(tmp_path / "p.om2c"), "state": {}})["ok"]
    assert (tmp_path / "p_mesh.13").exists()
    st2 = type(st)(None, None)
    assert st2.load_project({"path": str(tmp_path / "p.om2c")})["ok"]
    from oceanmeshstudio import nodal as N
    assert np.allclose(N.get(st2.mesh, "mannings_n_at_sea_floor", st2.f13_meta), 0.031)
    assert "advection_state" in st2.f13_default_set and st2.f13_meta["advection_state"].default == (-3.0,)


def test_undo_restores_attribute_metadata_and_a_read_refreshes_the_shown_field(tmp_path):
    from oceanmeshstudio import nodal as N
    st = _attr_state()
    n = st.mesh.n_nodes
    def f13(path, ncomp, val):
        path.write_text(f"t\n{n}\n1\ncustom_thing\nm\n{ncomp}\n" + " ".join(["0"] * ncomp) + "\ncustom_thing\n1\n1 " + " ".join([str(val)] * ncomp) + "\n")
    f13(tmp_path / "a.13", 1, 5)
    assert st.f13_io({"op": "read", "path": str(tmp_path / "a.13")})["ok"]
    st.field("f13:custom_thing")                                  # shown, so cached
    f13(tmp_path / "b.13", 2, 7)
    assert st.f13_io({"op": "read", "path": str(tmp_path / "b.13")})["ok"]
    assert st.f13_meta["custom_thing"].n == 2
    assert not any(k.startswith("f13") for k in st.fields)        # the cached values were dropped with the read
    st.undo_redo("undo")
    assert st.f13_meta["custom_thing"].n == 1 and N.get(st.mesh, "custom_thing", st.f13_meta) is not None


def test_attribute_polygons_come_from_closed_rings_only():
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    st = _attr_state()
    lo, hi = st.mesh.xy.min(0), st.mesh.xy.max(0)
    line = G.LineLayer("road", "", CRS.geographic(), [np.array([lo, [hi[0], lo[1]], hi])], [False])
    lid = st._register_layer(line)["id"]
    r = st.f13_set({"name": "advection_state", "mode": "polygon", "layer": lid, "value": "-2"})
    assert not r["ok"] and "closed rings" in r["message"]


def test_landcover_unlisted_class_takes_the_default_and_edges_see_outside_pixels():
    from oceanmeshstudio import geodata as G, nodal as N
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.mesh import Mesh
    T = N.read_table("nlcd")
    # half the pixels forest (41: 0.1), half a class the table does not list (default Manning's n)
    cls = np.where(np.arange(40)[None, :] % 2 == 0, 41, 250).astype(np.float32) * np.ones((40, 1), np.float32)
    R = G.RasterLayer("lc", "", CRS.geographic(), 40, 40, -75.002, 38.002, 1e-4, -1e-4, lambda r0, r1, c0, c1, s: cls[r0:r1:s, c0:c1:s])
    xy = np.array([[-75.0, 38.0], [-74.9995, 38.0], [-75.0, 37.9995]])
    m = Mesh(xy, np.array([[0, 1, 2]]), {}, {}, [], None, None, True)
    v, k = N.landcover_values(m, xy, R, T, "mannings")
    want = 0.5 * (T.lut("mannings")[41] + T.default[0])
    assert k == 3 and np.allclose(v, want, atol=0.01)


# ----------------------------------------------------------------------------- meshes, constraints, nests
def test_constraint_nodes_are_fixed():
    from oceanmeshstudio.mesh import Mesh
    m = Mesh(np.array([[0, 0], [1, 0], [0, 1.0], [1, 1]]), np.array([[0, 1, 2], [1, 3, 2]]), {}, {}, [], None, None, False,
             constraints=np.array([[1, 2]]))
    assert m.fixed[[1, 2]].all() and not m.fixed[[0, 3]].any()


def test_sparse_line_is_cut_at_the_box_and_transition_segments_kept():
    from oceanmeshstudio.constraints import _clip_to_box, make_set, split_by_nest
    q = np.array([[-1e6, 0.0], [1e6, 0.0]])                        # two points far outside a 1 km box
    (piece,) = _clip_to_box(q, (-500, -500, 500, 500))
    assert np.allclose(piece, [[-500, 0], [500, 0]])

    class TwoNests:
        def nest_of(self, P):
            return (np.asarray(P)[:, 0] > 0).astype(int)
    pts = np.c_[np.linspace(-3, 3, 7), np.zeros(7)]
    cs = make_set(pts, np.c_[np.arange(6), np.arange(1, 7)], np.ones(7), 0.5)
    parts = dict(split_by_nest(cs, TwoNests()))
    assert len(parts[0].segs) + len(parts[1].segs) == 7            # the segment across the nest edge is in both
    assert (parts[0].points == [1.0, 0.0]).all(axis=1).any() and (parts[1].points == [0.0, 0.0]).all(axis=1).any()


def test_ring_keeps_three_points():
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    lid = st._register_layer(G.LineLayer("tri", "", CRS.geographic(), [np.array([[-75, 38], [-74.9, 38], [-75, 38.1]])], [True]))["id"]
    r = st.vector_edit({"id": lid, "op": "delete", "part": 0, "index": 1})
    assert not r["ok"] and len(st.layers[lid].parts[0]) == 3


def test_extent_outline_in_size_checks_and_empty_constraint_choice():
    from test_constraint_sets import _gen
    from test_nest_shorelines import COARSE
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    st = State(None, None)
    sh = st._register_layer(COARSE, role="shoreline")["id"]
    t = np.linspace(0, 1, 40)
    con = st._register_layer(G.LineLayer("levee", "", CRS.geographic(), [np.c_[-75.29 - 0.2 * t, 38.3 + 0.4 * t]], [False]),
                             role="constraint")["id"]
    req = {"nests": [{"name": "n", "outline": "extent", "h0": 2000, "shorelines": [sh], "constraints": [con],
                      "size": {"dis": 0.2, "max_el": 5000}}], "constraints": [con]}
    assert st.size_check(req)["ok"]                               # the data's extent as the outline: no layer to look up
    from test_nest_shorelines import OUTER, lines
    req["nests"][0]["outline"] = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    assert st.build_domain(req)["ok"] and st.build_edgefx(req)["ok"] and st.constraints_build({})["ok"]
    _gen(st, sets=[])
    assert len(st.mesh.constraints) == 0 and any("none chosen" in x for x in st.job["log"])


def test_command_line_project_keeps_constraints(tmp_path):
    import subprocess
    from oceanmeshstudio.io import read_mesh, write_mesh
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(600, seed=2, defects=False)
    e = m.tri[0]
    from oceanmeshstudio.mesh import Mesh
    mc = Mesh(m.xy, m.tri, dict(m.node_attrs), {}, [], None, None, True, constraints=np.array([[e[0], e[1]]]))
    write_mesh(tmp_path / "a.14", mc, constraints=True)
    r = subprocess.run([sys.executable, "-m", "oceanmeshstudio", "project", str(tmp_path / "a.14"), str(tmp_path / "b.14"),
                        "--to", "utm 18N"], capture_output=True, text=True, cwd=Path(__file__).resolve().parents[1], timeout=300)
    assert r.returncode == 0, r.stdout + r.stderr
    assert len(read_mesh(tmp_path / "b.14").constraints) == 1
