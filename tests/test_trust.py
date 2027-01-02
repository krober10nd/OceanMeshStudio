"""What tells whether a mesh can be relied on: channels against numbers worked out by hand, the time step, the report, their routes and commands."""
import json
import re

import numpy as np
import pytest

import oceanmeshstudio as oms
from oceanmeshstudio import conveyance as CV
from oceanmeshstudio import geodata as G
from oceanmeshstudio import quality_report as QR
from oceanmeshstudio import sample, timestep
from oceanmeshstudio.cli import main
from oceanmeshstudio.crs import CRS, lonlat_to_merc
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.mesh import Mesh

M = np.pi * 6371000.0 / 180                      # metres in a degree along the equator, where these tests are


def channel(x):
    """A channel along the y axis, 400 m from bank to bank: 6 m deep over the middle 200 m, sloping up to 0 at the banks, land beyond."""
    return np.where(np.abs(x) < 100, -6.0, -6.0 + (np.abs(x) - 100) * 0.06)


def dem(fn, half=1500.0, cell=10.0):
    n = int(2 * half / cell)
    p = -half + (np.arange(n) + 0.5) * cell
    X, Y = np.meshgrid(p, -p)
    z = np.asarray(fn(X, Y), np.float32)
    return G.RasterLayer("dem", "", CRS.geographic(), n, n, p[0] / M, -p[0] / M, cell / M, -cell / M, lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])


def strip(xs, fn, half=1000.0, step=100.0, slant=0.0):
    """A mesh with columns of nodes at xs (metres), its depths from fn."""
    xs, ys = np.asarray(xs, float), np.arange(-half, half + 1, step)
    X, Y = np.meshgrid(xs, ys)
    a = (np.arange(len(ys) - 1)[:, None] * len(xs) + np.arange(len(xs) - 1)).ravel()
    n = len(xs)
    xy = np.c_[X.ravel(), Y.ravel()]
    return Mesh(xy / M, np.vstack([np.c_[a, a + 1, a + n + 1], np.c_[a, a + n + 1, a + n]]), {"depth": -np.asarray(fn(xy[:, 0]), float)}, geographic=True)


FINE = [-400, -300, -200, -100, 0, 100, 200, 300, 400]


def test_a_channel_the_mesh_carries_exactly():
    C = CV.check(strip(FINE, channel), [dem(lambda x, y: channel(x))])
    assert len(C) >= 4
    assert np.allclose(C.width, 400, atol=8) and np.allclose(C.area_model, 1800, rtol=0.01) and np.allclose(C.deep_model, 6)
    # 200 m at 6 m, and two slopes: the sum of (0.06 s)^(5/3) over 100 m
    assert np.allclose(C.conv_model, 200 * 6 ** (5 / 3) + 2 * 6 ** (5 / 3) * 100 * 3 / 8, rtol=0.01)
    assert np.abs(C.change).max() < 1 and np.allclose(C.across, 400 / np.sqrt(4 * 5000 / np.sqrt(3)), rtol=0.03) and C.outside.max() == 0
    assert len(C.worst(5)) == 0 and "None loses" in CV.summary(C)
    assert np.abs((C.a + C.b) / 2)[:, 0].max() * M < 15 and np.allclose(C.a[:, 1], C.b[:, 1], atol=1e-3)      # square across, in the middle


def test_elements_too_coarse_for_it():
    """Nodes on the banks and in the middle only: a triangle 6 m deep, 1200 m2 instead of 1800."""
    C = CV.check(strip([-400, -200, 0, 200, 400], channel), [dem(lambda x, y: channel(x))])
    assert np.allclose(C.area_change, -100 / 3, atol=0.7) and np.allclose(C.change, 100 * ((400 * 3 / 8) / (200 + 75) - 1), atol=1)
    assert len(C.worst(20)) == len(C) and (np.diff(C.change[C.worst(20)]) >= 0).all()
    # the mesh ends in the channel: what lies outside carries nothing
    C = CV.check(strip([-400, -300, -200, -100, 0, 100], channel), [dem(lambda x, y: channel(x))])
    assert np.allclose(C.outside, 100 * 300 / 1800, atol=0.7) and np.allclose(C.area_change, -100 / 6, atol=0.7)


def test_where_channels_are_looked_for():
    two = lambda x, y: np.minimum(channel(x + 700), channel(x - 700))
    m, d = strip(np.arange(-1200, 1201, 100), lambda x: two(x, 0)), [dem(two)]
    mid = lambda C: (C.a + C.b)[:, 0] / 2 * M
    C = CV.check(m, d)
    assert set(np.sign(mid(C))) == {-1, 1} and np.allclose(np.abs(mid(C)), 700, atol=15)
    assert (mid(CV.check(m, d, box=[0, -0.005, 0.02, 0.005])) > 0).all()
    assert (mid(CV.check(m, d, wanted=lambda p: p[:, 0] < 0)) < 0).all()
    assert len(CV.check(m, d, widest=300)) == 0 and "No channels" in CV.summary(CV.check(m, d, widest=300))
    # another level: 1 m higher the slopes go on, 100 / 6 m on each side
    assert np.allclose(CV.check(m, d, level=1.0).width, 400 + 2 * 100 / 6, atol=12)
    # square across a given line, slanted in the channel or not
    C = CV.check(m, d, lines=[np.array([[700, -800], [700, 800]]) / M])
    assert len(C) >= 3 and np.allclose(mid(C), 700, atol=8) and np.allclose(C.area_model, 1800, rtol=0.02) and np.abs(C.change).max() < 1


def test_gaps_in_the_elevation_model_make_no_banks():
    def holed(x, y):
        z = np.where(np.abs(x) < 1400, -5.0, 3.0)
        z[(np.abs(x - 300) < 200)] = np.nan
        return z
    assert len(CV.check(strip(FINE, lambda x: 0 * x - 5), [dem(holed)], widest=5000)) == 0


def test_what_the_channel_check_asks_for(tmp_path):
    m, d = strip(FINE, channel), dem(lambda x, y: channel(x))
    with pytest.raises(ValueError, match="elevation model"):
        CV.check(m, [])
    with pytest.raises(ValueError, match="outside the mesh"):
        CV.check(m, [d], box=[5, 5, 6, 6])
    with pytest.raises(ValueError, match="project it first"):
        CV.check(Mesh(m.xy * M, m.tri, dict(m.node_attrs), geographic=False), [d])
    assert np.abs(CV.check(Mesh(m.xy * M, m.tri, dict(m.node_attrs), geographic=False), [d], lonlat=m.xy).change).max() < 1
    m.node_attrs["depth"] = np.zeros(m.n_nodes)                  # no depths yet: those the nodes would take
    C = CV.check(m, [d])
    assert np.abs(C.change).max() < 3 and "at its nodes" in C.source
    C.write(tmp_path / "c.csv")
    assert len((tmp_path / "c.csv").read_text().splitlines()) == len(C) + 1
    with pytest.raises(FileExistsError):
        C.write(tmp_path / "c.csv")
    C.write(tmp_path / "c.geojson")
    assert len(G.load_layer(tmp_path / "c.geojson").parts) == len(C)


def test_time_step_by_hand():
    """Edges of 100 m in 10 m of water, but for one node moved to 40 m from its neighbour."""
    m = strip(FINE, lambda x: 0 * x - 10)
    v = 4 + 9 * 10
    m.xy[v, 0] += 60 / M
    m = Mesh(m.xy, m.tri, m.node_attrs, geographic=True)
    U = np.sqrt(9.81 * 10) + np.sqrt(9.81 / 10)
    S = timestep.steps(m, cr=0.5)
    assert np.isclose(S.now, 0.5 * 40 / U, rtol=3e-3) and np.isclose(S.without(2), 0.5 * 100 / U, rtol=1e-2)
    P, n, nodes = S.places(4.0)
    assert (n, nodes) == (1, 2) and set([P[0]["node"]]) <= {v, v + 1} and np.isclose(P[0]["needs"], 4 * U / 0.5, rtol=3e-3) and P[0]["nodes"] == 2
    assert S.places(S.now) == ([], 0, 0) and S.ladder()[0] == (0, S.now)
    T = S.table(1.5 * S.now)
    assert T[0] == (S.now, 0) and T[1] == (1.5 * S.now, S.places(1.5 * S.now)[2]) and all(n == S.places(t)[2] for t, n in T)
    assert [t for t, _ in T] == sorted({t for t, _ in T}) and S.table()[0] == (S.now, 0) and len(S.table()) > 1
    f = oms.quality.element_field(m, "timestep", cr=0.5)
    assert np.isclose(f.min(), S.now) and np.isclose(oms.quality.element_field(m, "courant", dt=S.now).max(), 0.5)
    with pytest.raises(ValueError, match="depths first"):
        timestep.steps(Mesh(m.xy, m.tri, {"depth": np.zeros(m.n_nodes)}, geographic=True))


def test_mending_the_time_step():
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(4000, seed=4, defects=False)
    m.node_attrs["depth"] = np.full(m.n_nodes, 20.0)
    was = timestep.steps(m)
    t = was.suggest()
    r = timestep.mend(m, t)
    s = timestep.steps(r.mesh)
    assert r.changed and s.now > was.now and r.info["after"] == s.now and s.places(t, 0)[2] == r.info["nodes"] < was.places(t, 0)[2] and "removed" in r.info["message"]
    assert oms.find_issues(r.mesh).total("error") == 0 and r.mesh.n_nodes > 0.95 * m.n_nodes
    assert timestep.mend(m, was.now).changed == 0


def viewer(tmp_path):
    f = sample.write(tmp_path / "s")
    m = oms.Domain(sample.nests(f))
    m = oms.generate(m, oms.build_size(m), itmax=15)
    m = getattr(m, "mesh", m)
    L = G.load_layer(f["elevation"])
    m, _ = oms.interp_depth(m, L, L.crs)
    st = State(m, None, leaf=4000)
    st._register_layer(L)
    return st, f


def test_routes(tmp_path):
    st, f = viewer(tmp_path)
    r = st.check_channels({"limit": 15})
    assert r["ok"] and len(r["a"]) == len(r["change"]) > 10 and r["change"] == sorted(r["change"]) and r["change"][0] < -30         # the creek is too narrow for the elements
    box = lonlat_to_merc(np.array([-60.01, -59.99]), np.array([35.06, 35.09])).tolist()
    some = st.check_channels({"region": {"type": "bbox", "coords": box}})
    assert 0 < len(some["a"]) < len(r["a"])
    tri = lonlat_to_merc(np.array([-60.02, -59.98, -60.0]), np.array([35.06, 35.06, 35.1])).tolist()
    assert len(st.check_channels({"region": {"type": "polygon", "coords": tri}})["a"]) > 0
    assert st.check_channels({"path": str(tmp_path / "c.csv")})["ok"] and not st.check_channels({"path": str(tmp_path / "c.csv")})["ok"]
    t = st.time_steps({})
    assert t["ok"] and t["suggested"] and t["target"] > t["now"] and t["n_places"] >= 1 and len(t["places"][0]["merc"]) == 2
    a = st.field("timestep").min()
    assert np.isclose(a, t["now"], rtol=1e-4)
    t2 = st.time_steps({"cr": 1.0, "target": 3})
    assert np.isclose(t2["now"], 2 * t["now"]) and t2["target"] == 3 and np.isclose(st.field("timestep").min(), 2 * a)
    assert State(None, None).check_channels({})["ok"] is False and State(None, None).time_steps({})["ok"] is False


def test_report(tmp_path):
    st, f = viewer(tmp_path)
    p = tmp_path / "r"
    r = st.report_file({"path": str(p), "title": "A <b>harbor</b>", "by": "Someone & co", "note": "first\nsecond", "channels": True, "pictures": [["the inlet", "data:image/png;base64,AAAA"], ["bad", "javascript:x"]]})
    assert r["ok"] and r["path"].endswith("r.html")
    t = (tmp_path / "r.html").read_text(encoding="utf-8")
    assert "A &lt;b&gt;harbor&lt;/b&gt;" in t and "Someone &amp; co" in t and "<b>harbor" not in t and "javascript" not in t and "the inlet" in t
    assert f"{st.mesh.n_nodes:,}" in t and "cross-sections" in t and "largest time step" in t and "not recorded" in t and ">DRAFT<" not in t
    assert not re.search(r'(src|href)="(?!data:)', t) and t.count("data:image/png") == 4                       # nothing from elsewhere
    assert st.report_page == t and not st.report_file({"path": str(p)})["ok"]
    assert ">DRAFT<" in QR.page(st.mesh, draft=True)
    # a planar mesh without depths, and one without elements
    m = Mesh(np.array([[0.0, 0], [100, 0], [0, 100], [100, 100]]), np.array([[0, 1, 2], [1, 3, 2]]), {}, geographic=False)
    t = QR.page(m)
    assert "Not known: the mesh has no depths yet" in t and "no elevation model was given" in t
    with pytest.raises(ValueError):
        QR.page(Mesh(m.xy, np.zeros((0, 3), int), {}, geographic=False))


def test_a_generated_mesh_remembers_its_settings(tmp_path):
    f = sample.write(tmp_path / "s")
    st = State(None, None)
    ids = {}
    for k in ("shoreline", "waterline", "levee", "elevation"):
        L = G.load_layer(f[k])
        ids[k] = st._register_layer(L)["id"]
    out = G.LineLayer("harbor outline", "", CRS.geographic(), [np.array(sample.plan()[1]["outline"])], [True])
    o = st._register_layer(out)["id"]
    req = {"nests": [{"name": "harbor", "h0": 80, "floodplain": 5, "outline": o, "shorelines": [ids["shoreline"]], "dems": [ids["elevation"]], "constraints": [ids["waterline"]],
                      "size": {"use_fs": True, "fs": 3, "use_dis": False, "g": 0.2, "max_el": 400}}], "weirs": [{"id": ids["levee"], "crest": 4.5}]}
    assert st.build_domain(req)["ok"] and st.build_edgefx(req)["ok"]
    assert st.build_generate({"itmax": 5, "bc": "none"})["ok"]
    import time
    while st.job["running"]:
        time.sleep(0.05)
    made = st.mesh_history[0]["settings"]
    json.dumps(made)
    assert made["nests"][0]["h0"] == 80 and made["layers"][str(ids["levee"])]["role"] == "weir"
    t = QR.page(st.mesh, made=made, history=st.mesh_history)
    assert "3 elements across a feature" in t and "harbor_elevation.tif" in t and "4.5 m" in t and "generated:" in t and "not recorded" not in t


def test_commands(tmp_path, capsys):
    st, f = viewer(tmp_path)
    oms.write_mesh(tmp_path / "m.14", st.mesh)
    a, d = str(tmp_path / "m.14"), str(f["elevation"])
    assert main(["conveyance", a, str(tmp_path / "c.csv"), "--dem", d]) == 0 and "elements across" in capsys.readouterr().out and (tmp_path / "c.csv").exists()
    assert main(["timestep", a, "--target", "3"]) == 0 and "stand in the way of 3 s" in capsys.readouterr().out
    assert main(["timestep", a, "--mend", str(tmp_path / "n.14")]) == 0 and "removed" in capsys.readouterr().out and (tmp_path / "n.14").exists()
    assert main(["quality", a, str(tmp_path / "r.html"), "--dem", d, "--title", "Harbor"]) == 0 and "<title>Harbor" in (tmp_path / "r.html").read_text(encoding="utf-8")
    assert main(["quality", a, str(tmp_path / "r.html")]) == 1
