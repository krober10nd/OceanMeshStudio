"""Transects: exact where the depths are linear, areas by hand, a channel finer than the elements, the table, the viewer's route and the command line."""
import csv

import numpy as np
import pytest

from oceanmeshstudio import geodata as G
from oceanmeshstudio import read_mesh, write_mesh
from oceanmeshstudio.crs import CRS, lonlat_to_merc
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.mesh import BoundaryString, Mesh, haversine
from oceanmeshstudio.synthetic import coastal_mesh
from oceanmeshstudio.transect import area_below, crossed, transect


def grid_mesh(n=9, L=800.0, depth=None):
    x = np.linspace(0, L, n)
    X, Y = np.meshgrid(x, x)
    xy = np.c_[X.ravel(), Y.ravel()]
    a = (np.arange(n - 1)[:, None] * n + np.arange(n - 1)).ravel()
    tri = np.vstack([np.c_[a, a + 1, a + n + 1], np.c_[a, a + n + 1, a + n]])
    return Mesh(xy, tri, {"depth": depth(xy) if depth else np.zeros(len(xy))}, {}, [], geographic=False)


def raster(fn, lon0, lat0, d=1e-4, n=400):
    lon, lat = lon0 + (np.arange(n) + 0.5) * d, lat0 - (np.arange(n) + 0.5) * d
    z = fn(*np.meshgrid(lon, lat)).astype(np.float32)
    return G.RasterLayer("dem", "", CRS.geographic(), n, n, lon[0], lat[0], d, -d, lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])


def test_area_by_hand():
    assert area_below([0, 10, 20], [2, -4, -4]) == pytest.approx(40 + 0.5 * 4 * 10 * 4 / 6)
    assert area_below([0, 10], [1, 3]) == 0 and area_below([0, 10], [1, 3], level=3) == pytest.approx(10)
    assert area_below([0, 10, 20], [-1, np.nan, -1]) == 0


def test_linear_depths_are_exact_and_cover_the_line():
    m = grid_mesh(depth=lambda p: 5 + 0.01 * p[:, 0] - 0.02 * p[:, 1])
    a, b = np.array([13.0, 27.0]), np.array([791.0, 688.0])
    T = transect(m, [a, b])
    L = np.hypot(*(b - a))
    f = lambda s: -(5 + 0.01 * (a[0] + s / L * (b[0] - a[0])) - 0.02 * (a[1] + s / L * (b[1] - a[1])))
    assert np.allclose(T.z0, f(T.s0), atol=1e-9) and np.allclose(T.z1, f(T.s1), atol=1e-9)
    assert T.s0[0] == 0 and T.s1[-1] == pytest.approx(L) and np.allclose(T.s1[:-1], T.s0[1:]) and len(np.unique(T.element)) == len(T.element)
    assert T.h == pytest.approx(np.full(len(T.h), np.sqrt(4 / np.sqrt(3) * 5000)))


def test_along_edges_through_nodes_and_off_the_mesh():
    m = grid_mesh(depth=lambda p: np.full(len(p), 2.0))
    for line in ([[0, 300], [800, 300]], [[0, 0], [800, 800]], [[-200, 300], [1000, 300]], [[800, 300], [0, 300]]):
        T = transect(m, line)
        assert T.s1.max() - T.s0.min() == pytest.approx(800 * (np.sqrt(2) if line[1] == [800, 800] else 1))
        assert np.allclose(T.s1[:-1], T.s0[1:]) and T.area_mesh == pytest.approx(2 * (T.s1.max() - T.s0.min()))
    assert len(transect(m, [[900, 900], [1000, 950]]).element) == 0
    T = transect(m, [[50, 50], [700, 50], [700, 700]])
    assert T.corners.tolist() == [0, 650, 1300] and T.area_mesh == pytest.approx(2600)
    for bad in ([[0, 0]], [[1, 1], [1, 1]]):
        with pytest.raises(ValueError):
            transect(m, bad)


def test_a_channel_narrower_than_the_elements():
    m = coastal_mesh(3000, seed=4, defects=False)
    lon, lat = -75.5, 38.3
    chan = lambda x, y: np.where(np.abs(x - lon - 0.002) < 0.001, -20.0, -5.0)               # about 175 m wide, 15 m deeper than round it
    dem = raster(chan, lon - 0.08, lat + 0.08, n=1600)
    m.node_attrs["depth"] = np.full(m.n_nodes, 5.0)
    T = transect(m, [[lon - 0.018, lat], [lon + 0.018, lat]], [dem])
    W = haversine(lon - 0.018, lat, lon + 0.018, lat)
    assert T.corners[-1] == pytest.approx(W, rel=1e-6) and T.area_mesh == pytest.approx(5 * W, rel=1e-6)
    assert T.area_model == pytest.approx(5 * W + 15 * W * 0.002 / 0.036, rel=0.06) and -20 < T.change < -10 and T.area_outside == 0
    # no depths: the mesh shows what its nodes would take from the elevation model
    m.node_attrs["depth"][:] = 0
    T = transect(m, [[lon - 0.018, lat], [lon + 0.018, lat]], [dem])
    assert "elevation models" in T.source and np.isfinite(T.z0).any() and np.nanmax(T.z0) <= -5 + 1e-6


def test_a_weir_stands_in_the_section(tmp_path):
    """Two sheets of elements 30 m apart, joined by a weir with a crest that rises from 4 to 6 m along it."""
    x, y = np.meshgrid([0.0, 100, 200, 230, 330, 430], np.arange(0.0, 501, 100), indexing="ij")
    k = np.arange(36).reshape(6, 6)
    q = np.array([[k[i, j], k[i + 1, j], k[i + 1, j + 1], k[i, j + 1]] for i in (0, 1, 3, 4) for j in range(5)])
    m = Mesh(np.c_[x.ravel(), y.ravel()], np.vstack([q[:, [0, 1, 2]], q[:, [0, 2, 3]]]), {"depth": np.full(36, 1.0)}, geographic=False)
    m.boundaries = [BoundaryString("land", k[2], 24, [f"{b + 1} {4 + 0.4 * i:g} 1 1" for i, b in enumerate(k[3])], back=k[3])]
    T = transect(m, [[0, 250], [430, 250]])
    assert np.allclose(T.weirs, [(200, 230, 5.0)]) and len(T.element) == 8
    assert np.allclose(transect(m, [[430, 250], [0, 250]]).weirs, [(200, 230, 5.0)])             # from the other side
    assert np.allclose(transect(m, [[10, 50], [420, 50], [420, 450], [10, 450]]).weirs, [(190, 220, 4.2), (1000, 1030, 5.8)])
    assert transect(m, [[0, 250], [190, 250]]).weirs == []
    T.write(tmp_path / "w.csv")
    R = list(csv.DictReader(open(tmp_path / "w.csv")))
    assert {r["weir_crest_m"] for r in R if 200 <= float(r["distance_m"]) <= 230} == {"5.000"} and R[0]["weir_crest_m"] == ""
    r = State(m, None).transect({"line": State(m, None).view.to_merc(np.array([[0.0, 250], [430, 250]])).tolist()})
    assert r["ok"] and np.allclose(r["weirs"], [(200, 230, 5.0)], atol=0.01)


def test_table(tmp_path):
    m = grid_mesh(depth=lambda p: 1 + p[:, 0] / 100)
    T = transect(m, [[0, 310], [800, 310]])
    T.write(tmp_path / "t.csv")
    R = list(csv.DictReader(open(tmp_path / "t.csv")))
    s, z = np.array([float(r["distance_m"]) for r in R]), np.array([float(r["mesh_m"]) for r in R])
    assert np.allclose(z, -1 - s / 100, atol=2e-3) and set(np.round(T.s0, 3)) <= set(s) and R[0]["elevation_model_m"] == ""
    with pytest.raises(FileExistsError):
        T.write(tmp_path / "t.csv")


def viewer():
    st = State(coastal_mesh(3000, seed=4, defects=False), None, leaf=200)
    m = st.mesh
    m.node_attrs["depth"] = 4 + 10 * (m.xy[:, 0] + 75.5)
    st._register_layer(raster(lambda x, y: -4 - 10 * (x + 75.5), -75.52, 38.32))
    return st


def test_route_agrees_with_the_library(tmp_path):
    st = viewer()
    a, b = [-75.515, 38.29], [-75.485, 38.31]
    M = lonlat_to_merc(np.array([a[0], b[0]]), np.array([a[1], b[1]]))
    r = st.transect({"line": M.tolist()})
    T = transect(st.mesh, [a, b], [L for L in st.layers.values()])
    assert r["ok"] and r["source"] == "the mesh's depths" and r["size"] is None
    assert np.allclose(r["length"], T.corners[-1], rtol=1e-6) and len(r["element"]) == len(T.element)
    assert np.allclose(r["area_mesh"], T.area_mesh, rtol=1e-4) and np.allclose(r["area_model"], T.area_model, rtol=1e-4) and abs(r["change"]) < 0.1
    up = st.transect({"line": M.tolist(), "level": 2})
    assert up["area_mesh"] > r["area_mesh"]
    w = st.transect({"line": M.tolist(), "path": str(tmp_path / "s.csv")})
    assert w["ok"] and (tmp_path / "s.csv").exists() and not st.transect({"line": M.tolist(), "path": str(tmp_path / "s.csv")})["ok"]
    assert not st.transect({"line": M.tolist()[:1]})["ok"]


def test_route_without_a_mesh_or_without_a_model():
    st = State(None, None)
    line = lonlat_to_merc(np.array([-75.515, -75.485]), np.array([38.29, 38.31])).tolist()
    assert "Add an elevation model" in st.transect({"line": line})["message"]
    st._register_layer(raster(lambda x, y: x * 0 - 3, -75.52, 38.32))
    r = st.transect({"line": line})
    assert r["ok"] and r["element"] == [] and r["area_outside"] == pytest.approx(3 * r["length"], rel=1e-6) and r["change"] is None
    st = State(coastal_mesh(3000, seed=4, defects=False), None)
    r = st.transect({"line": line})
    assert r["ok"] and all(v is None for v in r["model"]) and len(r["element"]) >= 2


def test_a_planar_mesh_without_a_coordinate_system():
    st = State(grid_mesh(depth=lambda p: np.full(len(p), 2.0)), None)
    r = st.transect({"line": st.view.to_merc(np.array([[0.0, 310.0], [800.0, 310.0]])).tolist()})
    assert r["ok"] and r["length"] == pytest.approx(800, rel=1e-6) and r["area_mesh"] == pytest.approx(1600, rel=1e-6)


def test_command_line(tmp_path, capsys):
    from oceanmeshstudio.cli import main
    m = coastal_mesh(3000, seed=4, defects=False)
    write_mesh(tmp_path / "m.14", m)
    assert main(["transect", str(tmp_path / "m.14"), str(tmp_path / "o.csv"), "--line", "-75.515,38.29 -75.485,38.31"]) == 0
    assert (tmp_path / "o.csv").exists() and "flow area" in capsys.readouterr().out
    assert np.isfinite(transect(read_mesh(tmp_path / "m.14"), [(-75.515, 38.29), (-75.485, 38.31)]).z0).all()
