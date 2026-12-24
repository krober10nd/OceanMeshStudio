"""Crests and node elevations from surveyed points."""
import json

import numpy as np
import pytest

import oceanmeshstudio as oms
from oceanmeshstudio import heights as HT
from oceanmeshstudio.cli import main
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.mesh import BoundaryString, Mesh

M = np.pi * 6371000.0 / 180
flat = lambda q: np.c_[np.asarray(q, float), np.zeros(len(q))]


def levee(geographic=True, ground=1.0, n=11):
    """Two sheets of elements on both sides of a weir along the x axis: node pairs every 50 m, 30 m apart, crest 4.5 m."""
    xs = np.arange(n) * 50.0
    X, Y = np.meshgrid(xs, [-115.0, -65, -15, 15, 65, 115])
    k = np.arange(6 * n).reshape(6, n)
    q = np.array([[k[i, j], k[i, j + 1], k[i + 1, j + 1], k[i + 1, j]] for i in (0, 1, 3, 4) for j in range(n - 1)])
    xy = np.c_[X.ravel(), Y.ravel()]
    m = Mesh(xy / M if geographic else xy, np.vstack([q[:, [0, 1, 2]], q[:, [0, 2, 3]]]), {"depth": np.full(6 * n, -ground)}, geographic=geographic)
    m.boundaries = [BoundaryString("land", k[2], 24, [f"{b + 1} 4.5 1 0.9" for b in k[3]], back=k[3])]
    return m, xs


def crests(m):
    return np.array([float(e.split()[1]) for e in m.boundaries[0].extra])


def test_reading(tmp_path):
    p = tmp_path / "a.xyz"
    p.write_text("x,y,z,name\n1.5,2,3.25,A\n# remark\n4;5;6\n\n7\t8\t-9999\n10 11 12 13 14\n")
    assert HT.read_xyz(p).tolist() == [[1.5, 2, 3.25], [4, 5, 6], [10, 11, 12]]
    p.write_text("1 2 3\n4 5 6\n")
    assert HT.read_xyz(p).shape == (2, 3)
    p.write_text("nothing here\n")
    with pytest.raises(ValueError, match="three numbers"):
        HT.read_xyz(p)
    with pytest.raises(FileNotFoundError):
        HT.read_xyz(tmp_path / "none.xyz")


def test_heights_along_a_line_in_any_order():
    """Points 40 m apart whose height rises 1 m in 100 m: each place takes the height beside it, whatever the order of the file."""
    x = np.arange(0, 1001, 40.0)
    P, z = flat(np.c_[x, 3 * np.sin(x / 90)]), x / 100
    Q = flat([[0, 0], [130, 5], [555, -8], [1000, 0], [500, 200], [1100, 0]])
    a = HT.heights_at(P, z, Q, within=30)
    assert np.allclose(a[:4], Q[:4, 0] / 100, atol=0.02) and np.isnan(a[4:]).all()
    o = np.random.default_rng(1).permutation(len(x))
    assert np.allclose(HT.heights_at(P[o], z[o], Q, within=30), a, equal_nan=True)
    assert np.allclose(HT.heights_at(np.vstack([P, P]), np.r_[z, z + 0.2], Q, within=30)[:4], a[:4] + 0.1)     # twice at one place: the mean
    assert np.isclose(HT.heights_at(P[:1], z[:1] + 7, Q, within=30)[0], 7)                                    # a single point


def test_a_gap_is_not_bridged():
    x = np.r_[np.arange(0, 301, 10.0), np.arange(700, 1001, 10.0)]
    Q = flat([[150, 0], [500, 0], [850, 0]])
    assert np.isnan(HT.heights_at(flat(np.c_[x, 0 * x]), 0 * x + 2, Q, within=20)).tolist() == [False, True, False]
    assert np.allclose(HT.heights_at(flat(np.c_[x, 0 * x]), 0 * x + 2, Q, within=20, gap=500), 2)


def test_what_a_stretch_takes():
    """A low spot 6 m long between two nodes 50 m apart: only the lowest sees it whole, and only at the node it belongs to."""
    x = np.arange(0, 501, 2.0)
    z = np.where((x > 208) & (x < 216), 3.0, 5.0)
    P, Q = flat(np.c_[x, 0 * x]), flat(np.c_[np.arange(11) * 50.0, np.zeros(11)])
    assert np.allclose(HT.heights_at(P, z, Q), 5)
    low = HT.heights_at(P, z, Q, take="lowest")
    assert low[4] == 3 and np.allclose(np.delete(low, 4), 5) and np.allclose(HT.heights_at(P, z, Q, take="highest"), 5)
    mean = HT.heights_at(P, z, Q, take="mean")
    assert 4.6 < mean[4] < 4.8 and np.allclose(np.delete(mean, 4), 5)
    # points off to the side are not part of it
    far = HT.heights_at(np.vstack([P, [[200, 45, 0]]]), np.r_[z, 1.0], Q, take="lowest", within=30)
    assert far[4] == 3
    # few points: what is not in any stretch comes from the line
    assert np.allclose(HT.heights_at(flat([[0, 0], [500, 0]]), np.array([4.0, 6.0]), Q, take="lowest", gap=600), 4 + Q[:, 0] / 250)


def test_crests():
    m, xs = levee()
    p = np.c_[xs[:8] / M, np.full(8, 2 / M), 4 + xs[:8] / 1000]                           # the last three pairs have no points
    r = HT.set_heights(m, p)
    assert np.allclose(crests(r.mesh)[:8], 4 + xs[:8] / 1000, atol=1e-3) and (crests(r.mesh)[8:] == 4.5).all()
    assert r.changed == 8 and r.info["missing"] == 3 and "keep their crest" in r.info["message"] and (crests(m) == 4.5).all()
    assert [e.split()[2:] for e in r.mesh.boundaries[0].extra] == [["1", "0.9"]] * 11 and r.mesh.boundaries[0].extra[0].split()[0] == m.boundaries[0].extra[0].split()[0]
    assert np.array_equal(r.mesh.depth, m.depth)
    # feet, depths, a datum; a dry run changes nothing
    q = p.copy()
    q[:, 2] = -(p[:, 2] - 0.25) / 0.3048
    assert np.allclose(crests(HT.set_heights(m, q, units="ft", down=True, add=0.25).mesh)[:8], crests(r.mesh)[:8], atol=2e-3)
    d = HT.set_heights(m, p, dry=True)
    assert d.mesh is m and d.changed == 0 and d.info["set"] == 8
    # below the ground: counted, and held above it if asked
    q[:, 2] = 0.5
    assert HT.set_heights(m, q).info["low"] == 8
    c = HT.set_heights(m, q, clear=0.1)
    assert c.info["low"] == 0 and c.info["raised"] == 8 and np.allclose(crests(c.mesh)[:8], 1.1)


def test_other_coordinates():
    m, xs = levee(geographic=False)
    p = np.c_[xs, 0 * xs, 5 + 0 * xs]
    assert np.allclose(crests(HT.set_heights(m, p).mesh), 5)                              # a plane without a name: the points are in it
    c = CRS.parse("utm 18N")
    ll = np.c_[-75 + xs / M / np.cos(np.radians(35)), np.full(len(xs), 35.0)]
    g, _ = levee()
    g.xy[:, 0] = -75 + g.xy[:, 0] / np.cos(np.radians(35))
    g.xy[:, 1] += 35
    g = Mesh(g.xy, g.tri, g.node_attrs, boundaries=g.boundaries, geographic=True)
    u = np.asarray(c.from_lonlat(ll[:, 0], ll[:, 1]), float).reshape(-1, 2)
    assert np.allclose(crests(HT.set_heights(g, np.c_[u, 5 + 0 * xs], crs="utm 18N").mesh), 5)
    with pytest.raises(ValueError, match="not in longitude and latitude"):
        HT.set_heights(g, np.c_[u, 5 + 0 * xs])
    with pytest.raises(ValueError, match="latitude comes first"):
        HT.set_heights(g, np.c_[ll[:, ::-1], 5 + 0 * xs])
    with pytest.raises(ValueError, match="nearest point is"):
        HT.set_heights(g, np.c_[ll + [0, 0.1], 5 + 0 * xs])


def test_nodes():
    m, xs = levee()
    p = np.c_[xs / M, np.full(len(xs), 66 / M), 3 + 0 * xs]                               # along the row at y = 65
    r = HT.set_heights(m, p, "nodes", within=10)
    row = np.isclose(m.xy[:, 1] * M, 65)
    assert np.allclose(r.mesh.depth[row], -3) and np.allclose(r.mesh.depth[~row], -1) and r.changed == 11
    with pytest.raises(ValueError, match="no nodes near the points"):                    # the faces of the weir keep the ground's height
        HT.set_heights(m, np.c_[xs / M, 0 * xs, 3 + 0 * xs], "nodes", within=40)
    with pytest.raises(ValueError, match="no kept lines"):
        HT.set_heights(m, p, "lines")
    v = np.flatnonzero(row)
    m.constraints = np.c_[v[:-1], v[1:]]
    assert HT.set_heights(m, p, "lines", within=60).changed == 11
    m.node_attrs["depth"] = np.zeros(m.n_nodes)
    with pytest.raises(ValueError, match="no depths yet"):
        HT.set_heights(m, p, "nodes")
    m.boundaries = []
    with pytest.raises(ValueError, match="no weirs"):
        HT.set_heights(m, p)


def test_the_tips_of_a_weir_stay_ground():
    m, xs = levee()
    tip = m.n_nodes                                                                       # one node closing the weir's west end
    m = Mesh(np.vstack([m.xy, [[-30 / M, 0]]]), np.vstack([m.tri, [[tip, 11, 22], [tip, 33, 44]]]), {"depth": np.r_[m.depth, -1.0]}, boundaries=m.boundaries, geographic=True,
             constraints=np.array([[tip, 22], [tip, 33]]))
    with pytest.raises(ValueError, match="kept lines"):
        HT.set_heights(m, np.c_[xs / M, 0 * xs, 5 + 0 * xs], "lines", within=60)


def test_a_wall_along_the_edge(tmp_path):
    """ADCIRC's external barriers have a crest at every node, first in the row."""
    m, xs = levee()
    m.boundaries = [BoundaryString("land", np.arange(11), 23, ["2.5 1"] * 11)]
    r = HT.set_heights(m, np.c_[xs / M, np.full(11, -115 / M), 6 + 0 * xs])
    assert r.mesh.boundaries[0].extra == ["6 1"] * 11
    oms.write_mesh(tmp_path / "w.14", r.mesh)
    assert [float(e.split()[0]) for e in oms.read_mesh(tmp_path / "w.14").boundaries[0].extra] == [6.0] * 11


def survey(path, z=4.8, fall=0.0):
    """The sample harbor's levee as surveyed points every 10 m or so, in no order."""
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio import sample
    f = sample.write(path.parent / "s")
    q = G.load_layer(f["levee"]).parts[0]
    t = np.linspace(0, 1, 4 * len(q))
    p = np.c_[np.interp(t, np.linspace(0, 1, len(q)), q[:, 0]), np.interp(t, np.linspace(0, 1, len(q)), q[:, 1]), z - fall * t]
    np.savetxt(path, p[np.random.default_rng(3).permutation(len(p))], fmt="%.7f %.7f %.3f")
    return f


def test_viewer(tmp_path):
    m, xs = levee(ground=1.0)
    p = tmp_path / "levee.xyz"
    np.savetxt(p, np.c_[xs / M, 0 * xs, 5 + xs / 1000], fmt="%.8f")
    st = State(m, None)
    v = st.version
    r = st.heights({"path": str(p), "dry": True})
    assert r["ok"] and r["changed"] == 0 and st.version == v and len(r["points"]) == 11 and len(r["places"]) == 11 and r["values"][0] == 5
    r = st.heights({"path": str(p), "keep": True})
    assert r["ok"] and r["changed"] == 11 and np.allclose(crests(st.mesh), 5 + xs / 1000, atol=1e-3) and r["kept"][0]["name"] == "levee.xyz"
    assert st.meta()["heights_kept"]
    r = st.heights({"path": str(p), "to": "nodes", "within": 70, "add": 0.5})
    assert r["ok"] and r["values_changed"] and np.isclose(-st.mesh.depth.min(), 6.0, atol=0.01) and len(r["kept"]) == 1
    half = st.view.to_merc(np.array([[-10 / M, -200 / M], [260 / M, 200 / M]])).ravel().tolist()
    r = st.heights({"path": str(p), "add": 1, "region": {"type": "bbox", "coords": half}})
    assert r["ok"] and 5 <= r["changed"] <= 8
    for bad, say in (({"path": ""}, "Choose the file"), ({"path": str(tmp_path / "no.xyz")}, "does not exist"), ({"path": str(p), "crs": "EPSG:26918"}, "No weir crests"), ({"path": str(p), "crs": "nowhere"}, "coordinate system")):
        q = st.heights(bad)
        assert not q["ok"] and say in q["message"], q
    assert not State(None, None).heights({"path": str(p)})["ok"]
    assert st.heights_forget({})["kept"] == []


def test_set_again_and_kept_in_the_project(tmp_path):
    """A generated mesh has the survey's crest, not the one number, also when it is generated again, by a project opened elsewhere, and from the command line."""
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio import sample
    from oceanmeshstudio.headless import build_project
    f = survey(tmp_path / "crest.xyz", 5.0, 0.6)
    st = State(None, None)
    ids = {k: st._register_layer(G.load_layer(f[k]))["id"] for k in ("shoreline", "levee", "elevation")}
    o = st._register_layer(G.LineLayer("harbor outline", "", CRS.geographic(), [np.array(sample.plan()[1]["outline"])], [True]))["id"]
    req = {"nests": [{"name": "harbor", "h0": 80, "floodplain": 5, "outline": o, "shorelines": [ids["shoreline"]], "dems": [ids["elevation"]], "constraints": [],
                      "size": {"use_fs": True, "fs": 3, "use_dis": False, "g": 0.2, "max_el": 400}}], "weirs": [{"id": ids["levee"], "crest": 4.5}]}

    def make(st):
        import time
        assert st.build_domain(req)["ok"] and st.build_edgefx(req)["ok"] and st.build_generate({"itmax": 5, "bc": "domain"})["ok"]
        while st.job["running"]:
            time.sleep(0.05)
        assert not st.job["error"], st.job["error"]
        return next(b for b in st.mesh.boundaries if b.back is not None and b.extra)

    crest = lambda b: np.array([float(e.split()[1]) for e in b.extra])
    assert (crest(make(st)) == 4.5).all()
    r = st.heights({"path": str(tmp_path / "crest.xyz"), "keep": True, "clear": 0.1})
    assert r["ok"] and r["missing"] == 0
    c = crest(make(st))
    assert np.isclose(c.max(), 5.0, atol=0.03) and np.isclose(c.min(), 4.4, atol=0.03) and any("crest.xyz" in m["text"] for m in st.job["messages"])
    # the ground is known after the depths: the crest is held above it, and nodes take theirs again
    i = st.interp({"layer": "stack"})
    assert i["ok"] and "Then crest.xyz: crest of" in i["message"]
    b = next(b for b in st.mesh.boundaries if b.back is not None and b.extra)
    assert (crest(b) > np.maximum(-st.mesh.depth[b.nodes], -st.mesh.depth[b.back])).all()
    r = st.save_project({"path": str(tmp_path / "p.om2c"), "include_mesh": False, "state": {"nests": req["nests"], "build_request": {**req, "generate": {"itmax": 5, "bc": "domain"}}}})
    assert r["ok"] and json.loads((tmp_path / "p.om2c").read_text())["heights"][0]["path_rel"] == "crest.xyz"
    said = []
    out = build_project(tmp_path / "p.om2c", tmp_path / "q.14", say=said.append)
    q = next(b for b in out["mesh"].boundaries if b.back is not None and b.extra)
    assert np.isclose(crest(q).max(), 5.0, atol=0.03) and any("crest.xyz" in s for s in said)
    (tmp_path / "crest.xyz").unlink()
    st2 = State(None, None)
    r = st2.load_project({"path": str(tmp_path / "p.om2c"), "without_mesh": True})
    assert "crest.xyz" in r["missing"] and st2.heights_kept
    m, said = st2.heights_again(st.mesh)
    assert m is st.mesh and not said[0][1]


def test_command(tmp_path, capsys):
    m, xs = levee()
    oms.write_mesh(tmp_path / "a.14", m)
    np.savetxt(tmp_path / "l.csv", np.c_[xs / M, 0 * xs, (5 + 0 * xs) / 0.3048], delimiter=",", header="lon,lat,feet", comments="", fmt="%.8f")
    a = ["heights", str(tmp_path / "a.14"), str(tmp_path / "l.csv"), str(tmp_path / "b.14"), "--units", "ft"]
    assert main(a + ["--dry"]) == 0 and not (tmp_path / "b.14").exists() and "crest of 11 node pairs" in capsys.readouterr().out
    assert main(a) == 0 and np.allclose(crests(oms.read_mesh(tmp_path / "b.14")), 5)
    assert main(["heights", str(tmp_path / "a.14"), str(tmp_path / "none.xyz"), str(tmp_path / "c.14")]) == 1
