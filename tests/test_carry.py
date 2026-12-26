"""Matching the mesh to its channels, and places where the elevation model closes one: numbers worked out by hand, a winding river measured with sections of its own, routes, projects, commands."""
import json

import numpy as np
import pytest
from scipy.spatial import Delaunay

import oceanmeshstudio as oms
from oceanmeshstudio import carry as CA
from oceanmeshstudio import channels as CH
from oceanmeshstudio import conveyance as CV
from oceanmeshstudio import timestep
from oceanmeshstudio.cli import main
from oceanmeshstudio.crs import lonlat_to_merc
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.mesh import BoundaryString, Mesh
from oceanmeshstudio.quality import element_area, element_quality
from tests.test_trust import M, channel, dem, strip


def river(width=120.0, deep=5.0, box=False, wind=500.0):
    """A winding river on land 2 m high, its bottom flat or a parabola."""
    def f(x, y):
        u = np.abs(x - wind * np.sin(y / 700)) / np.hypot(1, wind / 700 * np.cos(y / 700)) / (width / 2)
        return np.where(u < 1, -deep * (np.clip(4 * (1 - u), None, 1) if box else 1 - u ** 2), np.minimum(2.0, (u - 1) * width / 2 * 0.05))
    return f


def bridge(f, y0=300, length=40):
    return lambda x, y: np.where(np.abs(y - y0) < length / 2, np.maximum(f(x, y), 1.5), f(x, y))


def shoal(f, y0=-600, length=60):
    return lambda x, y: np.where((np.abs(y - y0) < length / 2) & (f(x, y) < 0), 0.15 * f(x, y), f(x, y))


def rough(size, L, half=1700.0):
    """A mesh that knows nothing of the river, with the depths of the elevation model at its nodes."""
    r, h = np.random.default_rng(1), size
    q = np.vstack([np.c_[x, np.full(len(x), y)] for i, y in enumerate(np.arange(-half, half + 1, h * 0.866)) for x in [np.arange(-half + (i % 2) * h / 2, half + 1, h)]])
    q = q + r.uniform(-0.2, 0.2, q.shape) * h
    m = Mesh(q / M, Delaunay(q).simplices, {}, geographic=True).oriented()
    m = Mesh(m.xy, m.tri[element_quality(m) > 0.3], {}, geographic=True)
    return oms.interp_depth(m, L, L.crs)[0]


def along(L, m, wind=500.0, lo=-1500, hi=1500):
    """Change of the conveyance on sections square across the known middle of the river, 40 m apart: not those that were matched."""
    y = np.arange(lo, hi + 1, 40.0)
    return CV.check(m, [L], lines=[np.c_[wind * np.sin(y / 700), y] / M], widest=600, closer=0.6).change


def rms(c):
    return float(np.sqrt((c ** 2).mean()))


def one(m, L, **k):
    """The fit of the only region there is."""
    R = CA.regions(CV.check(m, [L]), [L])
    assert len(R) == 1
    return CA.fit(m, [L], R[0], **{"step": 0, **k})


def test_depths_by_hand():
    """A node in the middle and one on each bank: a triangle where the channel is a trapezium.  Conveyance 150 against 275 times 6^(5/3)."""
    d, m = dem(lambda x, y: channel(x)), strip([-400, -200, 0, 200, 400], channel)
    f = (275 / 150) ** 0.6
    F = one(m, d, flow=1, deepest=1.5, add=False)
    n = F.put(m)
    mid = np.abs(m.xy[:, 0]) < 1e-9
    assert np.allclose(n.depth[mid], 6 * f, rtol=0.03) and np.array_equal(n.depth[~mid], m.depth[~mid]) and np.array_equal(n.xy, m.xy) and np.array_equal(n.tri, m.tri)
    assert np.abs(F.after.change).max() < 5 and F.changed == mid.sum() and np.allclose(F.by[:F.n_old], (n.depth - m.depth)[F.area.nodes])
    # following the elevation model instead: least squares of the triangle against the trapezium, by hand 6 * (integral of trapezium times hat) / (integral of hat squared)
    x = np.linspace(-200, 200, 4001)
    hat = 1 - np.abs(x) / 200
    want = (-channel(x) * hat).sum() / (hat ** 2).sum()
    F = one(m, d, flow=0, deepest=2, add=False)
    assert np.allclose(F.put(m).depth[mid], want, rtol=0.05) and want < 6 * f
    # as deep as allowed, and no deeper; what is left is said
    r = CA.carry(m, [d], deepest=1.25, add=False, step=0)
    assert np.allclose(r.mesh.depth[mid], 7.5) and len(r.info["left"]) == len(r.info["after"]) and "more nodes across" in r.info["left"][0]["why"]
    # with nodes, next to nothing is left; those that were there stay where they are
    r = CA.carry(m, [d], step=0)
    assert r.info["after"].change.min() > -22 and len(r.info["added"]) and np.array_equal(r.mesh.xy[:m.n_nodes], m.xy) and r.mesh.n_nodes == m.n_nodes + len(r.info["added"])
    assert np.isclose(element_area(r.mesh).sum(), element_area(m).sum()) and oms.find_issues(r.mesh).total("error") <= oms.find_issues(m).total("error")


def test_a_depth_set_by_hand():
    d, m = dem(lambda x, y: channel(x)), strip([-400, -200, 0, 200, 400], channel)
    F = one(m, d, add=False, pins=[(0.0, 0.0, 12.0)])
    n = F.put(m)
    y = n.xy[:, 1] * M
    mid = np.abs(m.xy[:, 0]) < 1e-9
    assert np.allclose(n.depth[mid & (np.abs(y) < 1)], 12, atol=0.2)
    away = n.depth[mid & (np.abs(y) > 450)]
    assert (away < 9).all() and (np.diff(n.depth[mid & (y >= 0)]) <= 0.35).all()                          # deeper than otherwise allowed there, and gently back


def test_the_region_of_a_channel():
    """From bank to bank, two widths on along the water from the flagged part; nothing beyond it changes, and the change fades out towards its ends."""
    from oceanmeshstudio.domain import inpoly, ring_edges
    f = river(120, 5)
    L = dem(f, half=3000.0)
    fine = lambda x, y: np.where(np.abs(y) < 200, 1.0, 0.0)
    m = rough(40, L)
    x, y = m.xy.T * M
    m.node_attrs["depth"] = np.where((np.abs(y) < 200) & (m.depth > 0), 0.6 * m.depth, m.depth)             # carries too little over 400 m only
    C = CV.check(m, [L])
    R = CA.regions(C, [L])
    assert len(R) == 1 and len(R[0].outline) <= CA.CORNERS and 100 < R[0].width < 150
    p = R[0].axis * M
    assert np.abs(p[:, 0] - 500 * np.sin(p[:, 1] / 700)).max() < 45                                        # along the middle
    lo, hi = np.sort(p[[0, -1], 1])
    b = ((C.a + C.b) / 2 * M)[CA.flagged(C)]
    assert 100 < b[:, 1].min() - lo < 330 and 100 < hi - b[:, 1].max() < 330
    F = CA.fit(m, [L], R[0], step=0)
    n = F.put(m)
    k = np.flatnonzero(np.abs(n.depth[:m.n_nodes] - m.depth) > 1e-3)
    assert len(k) > 10 and inpoly(m.xy[k], ring_edges([R[0].outline])).all() and np.abs(F.after.change).max() < 20 < np.abs(F.before.change).max()
    by, end = np.abs(n.depth[k] - m.depth[k]), np.minimum(y[k] - lo, hi - y[k])
    assert by[end < 50].max(initial=0) < 0.25 * by.max()
    # an outline drawn by hand
    q = np.array([[-300, -100], [300, -100], [300, 100], [-300, 100]]) / M
    H = CA.region_in(q, [L])
    n = CA.fit(m, [L], H, step=0).put(m)
    k = np.flatnonzero(np.abs(n.depth[:m.n_nodes] - m.depth) > 1e-3)
    assert len(k) and np.abs(y[k]).max() <= 100 and CA.region_in(q + [2000 / M, 0], [L]) is None
    assert CA.fit(m, [L], CA.Region(q + 1, q + 1, 100.0), step=0) is None                                # no mesh there


def test_the_head_of_a_creek_is_not_counted():
    """A creek that narrows and shoals to nothing: its last metres carry next to nothing on to anywhere, so they are no failure and get no node."""
    def creek(x, y):
        s = np.clip((900 - y) / 500, 0, 1)              # full until y = 400, gone at 900
        u = np.abs(x) / np.maximum(70 * s, 1e-6)
        return np.where((u < 1) & (s > 0), -4 * s * (1 - u ** 2), 2.0)
    L = dem(creek, half=2000.0)
    m = rough(110, L)
    C = CV.check(m, [L], closer=0.5)
    R = max(CA.regions(CV.check(m, [L]), [L]), key=lambda r: r.axis[:, 1].max())
    F = CA.fit(m, [L], R, step=0)
    usual = np.median(F.before.conv_model)
    assert len(F.before) == len(F.after) and F.before.conv_model.min() >= 0.05 * usual > C.conv_model.min() and len(F.before.doubt) == len(F.before)
    assert len(CA.flagged(F.after)) < len(CA.flagged(F.before))


def test_the_surface_follows_the_elevation_model():
    L = dem(river(200, 6, True), half=2000.0)
    m = rough(100, L)
    y = np.arange(-1300, 1301, 15.0)
    P = np.c_[((500 * np.sin(y / 700))[:, None] + np.linspace(-80, 80, 15)).ravel(), np.repeat(y, 15)] / M
    off = lambda q: float(np.sqrt(np.nanmean((CV.elevations([L], P) - CA._read(q, lonlat_to_merc(*P.T), lambda v: v)) ** 2)))
    a, b = (CA.carry(m, [L], step=0, flow=f, add=False).mesh for f in (0, 1))
    assert off(a) < 0.9 * off(m) and off(a) < off(b) and rms(along(L, b)) < 0.7 * rms(along(L, m))


def test_regions_side_by_side_and_strings():
    """Several regions are put into one mesh, boundary strings and kept lines with their new nodes."""
    two = lambda x, y: np.minimum(river(80, 4)(x + 900, y), river(80, 4)(x - 900, y))
    L = dem(two, half=2000.0)
    m = rough(150, L)
    r = CA.carry(m, [L], step=0)
    assert r.info["regions"] >= 2 and np.isclose(element_area(r.mesh).sum(), element_area(m).sum()) and r.mesh.n_nodes == m.n_nodes + len(r.info["added"])
    e = np.sort(r.mesh.edges, axis=1)
    # the outer edge as a boundary string, and kept lines across both rivers
    from oceanmeshstudio.boundary import make_bc
    s = m.edges[(np.sign(m.xy[m.edges[:, 0], 1]) != np.sign(m.xy[m.edges[:, 1], 1]))][:40]
    q = Mesh(m.xy, m.tri, dict(m.node_attrs), constraints=s, geographic=True)
    q, _ = make_bc(q, method="depth", depth=3.0)
    r = CA.carry(q, [L], step=0)
    edges = set(map(tuple, np.sort(r.mesh.edges, axis=1).tolist()))
    rim = set(map(tuple, np.sort(r.mesh.boundary_edges, axis=1).tolist()))
    for b in r.mesh.boundaries:
        assert all(tuple(sorted(v)) in rim for v in zip(b.nodes[:-1].tolist(), b.nodes[1:].tolist()))
    assert all(tuple(v) in edges for v in r.mesh.constraints.tolist()) and len(r.mesh.constraints) >= len(q.constraints)
    assert len(r.mesh.boundaries) == len(q.boundaries) and len(e)


def test_a_mesh_that_carries_too_much_is_made_shallower():
    d, m = dem(lambda x, y: channel(x)), strip(np.arange(-1000, 1001, 50), channel)
    m.node_attrs["depth"] = np.where(m.depth > 0, 1.6 * m.depth, m.depth)
    r = CA.carry(m, [d], step=0)
    assert np.allclose(r.info["before"].change, 100 * (1.6 ** (5 / 3) - 1), atol=2) and np.abs(r.info["after"].change).max() < 6 and (r.mesh.depth <= m.depth + 0.05).all()


def test_nothing_to_do_and_what_it_asks_for():
    d, m = dem(lambda x, y: channel(x)), strip(np.arange(-1000, 1001, 50), channel)
    r = CA.carry(m, [d])
    assert r.changed == 0 and r.mesh is m and "nothing to change" in r.info["message"]
    with pytest.raises(ValueError, match="depths first"):
        CA.carry(Mesh(m.xy, m.tri, {}, geographic=True), [d])
    with pytest.raises(ValueError, match="at least 1"):
        CA.carry(m, [d], deepest=0.5)
    with pytest.raises(ValueError, match="between 0"):
        CA.fit(m, [d], CA.Region(m.xy[:3], m.xy[:2], 1.0), flow=2)
    with pytest.raises(ValueError, match="project it first"):
        CA.carry(Mesh(m.xy * M, m.tri, dict(m.node_attrs), geographic=False), [d])


@pytest.mark.parametrize("width, deep, box, size", [(120, 5, False, 100), (120, 5, True, 100), (80, 4, False, 120), (80, 4, False, 200)])
def test_a_winding_river(width, deep, box, size):
    L = dem(river(width, deep, box), half=2000.0)
    m = rough(size, L)
    r = CA.carry(m, [L], step=0)
    was, now = along(L, m), along(L, r.mesh)
    assert rms(was) > 35 and rms(now) < 0.35 * rms(was) and np.mean(now < -20) < 0.1 and np.mean(was < -20) > 0.6
    assert np.array_equal(r.mesh.xy[:m.n_nodes], m.xy) and oms.find_issues(r.mesh).total("error") <= oms.find_issues(m).total("error")
    dry = m.depth <= 0
    assert np.array_equal(r.mesh.depth[:m.n_nodes][dry], m.depth[dry])
    d = np.abs(m.xy[:, 0] * M - 500 * np.sin(m.xy[:, 1] * M / 700))
    assert np.array_equal(r.mesh.depth[:m.n_nodes][d > width + 3 * size], m.depth[d > width + 3 * size])               # only at the river
    assert len(r.info["added"]) < 0.18 * m.n_nodes


def test_the_time_step_is_kept_unless_told_otherwise():
    L = dem(river(80, 4), half=2000.0)
    m = rough(120, L)
    t = timestep.steps(m).now
    a, b, c = CA.carry(m, [L]), CA.carry(m, [L], step=0), CA.carry(m, [L], step=0.8 * t)
    now = lambda r: timestep.steps(r.mesh).now
    assert now(a) >= 0.998 * t and now(b) < 0.9 * t and now(c) >= 0.798 * t
    assert len(a.info["left"]) >= len(c.info["left"]) >= len(b.info["left"]) and any("time step" in q["why"] for q in a.info["left"]) and "as before" in a.info["message"]


def test_weirs_keep_their_nodes():
    d, m = dem(lambda x, y: channel(x)), strip([-400, -200, 0, 200, 400], channel)
    mid = np.flatnonzero(np.abs(m.xy[:, 0]) < 1e-9)
    m = Mesh(m.xy, m.tri, m.node_attrs, boundaries=[BoundaryString("land", mid, 3, ["1.0 1.0"] * len(mid))], geographic=True)
    r = CA.carry(m, [d], step=0)
    assert np.array_equal(r.mesh.depth[mid], m.depth[mid])


def test_splitting_sides_anywhere():
    m = strip([-100, 0, 100], lambda x: -5 - x / 100, half=200)
    e = m.edges
    s = np.array([int(np.flatnonzero(m.boundary_nodes[e].all(axis=1) & (m.edge_count == 1))[2]), int(np.flatnonzero(m.edge_count == 2)[3])])
    a, b = e[s[0]]
    m = Mesh(m.xy, m.tri, m.node_attrs, boundaries=[BoundaryString("land", np.array([b, a]), 3, ["10 1", "20 1"])], constraints=[e[s[1]]], geographic=True)
    n, _, k = CH.split_sides(m, s, np.array([0.25, 0.4]))
    assert k == 2 and np.isclose(element_area(n).sum(), element_area(m).sum()) and element_quality(n).min() > 0.2
    p = n.xy[m.n_nodes:]
    assert np.allclose(p, m.xy[e[s, 0]] + np.array([[0.25], [0.4]]) * (m.xy[e[s, 1]] - m.xy[e[s, 0]])) and np.allclose(n.depth[m.n_nodes:], 5 + p[:, 0] * M / 100)
    assert n.boundaries[0].nodes.tolist() == [b, m.n_nodes, a] and float(n.boundaries[0].extra[1].split()[0]) == pytest.approx(17.5) and len(n.constraints) == 2


# ----------------------------------------------------------------------------- where the elevation model seems wrong
def test_a_closed_channel_is_doubted():
    L = dem(bridge(river(160, 5, True)), half=2000.0)
    m = rough(60, L)
    C = CV.check(m, [L])
    assert len(C.doubts) == 1
    q = C.doubts[0]
    x, y = q.at * M
    assert q.kind == "closed" and abs(y - 300) < 40 and abs(x - 500 * np.sin(300 / 700)) < 60 and 20 <= q.length <= 60 and 130 < q.width < 240 and "dry ground" in q.words()
    assert C.doubted.any() and (np.hypot(*((C.a + C.b)[C.doubted] / 2 * M - [x, y]).T) < 250).all() and "seems to close" in CV.summary(C)
    assert not CV.check(m, [L], right=[q.at]).doubts and not CV.check(m, [L], gap=0).doubts
    # along a line that follows the river too
    y = np.arange(-1500, 1501, 20.0)
    D = CV.check(m, [L], lines=[np.c_[500 * np.sin(y / 700), y] / M], widest=600).doubts
    assert [d.kind for d in D] == ["closed"] and abs(D[0].at[1] * M - 300) < 40


def test_a_shoal_across_a_channel_is_doubted():
    L = dem(shoal(river(160, 5)), half=2000.0)
    C = CV.check(rough(60, L), [L])
    assert [d.kind for d in C.doubts] == ["pinched"] and abs(C.doubts[0].at[1] * M + 600) < 60 and C.doubts[0].share < 35 and "on both sides" in C.doubts[0].words()


def test_what_is_not_doubted():
    levee = lambda x, y: np.where(np.abs(x) < 20, 3.0, np.where(np.abs(x) < 150, -3.0, 3.0))                      # water on both sides, all along
    pond = lambda x, y: np.where(np.hypot(x - 150, y) < 80, -3.0, river(120, 5, wind=0)(x, y))                    # beside a river
    neck = river(120, 5, wind=900.0)                                                                             # between two bends of one river
    narrows = lambda x, y: np.where(np.abs(x) < 200 - 120 * np.exp(-(y / 150) ** 2), -5 - 6 * np.exp(-(y / 150) ** 2), 2.0)      # narrower, but deeper
    for f in (levee, pond, neck, narrows, river()):
        L = dem(f, half=2000.0)
        assert not CV.check(rough(60, L), [L]).doubts
    creek = lambda x, y: np.where(np.abs(x + 800) < 200, -6.0, np.where((np.abs(y) < 40) & (x > -560) & (x < 1900), -3.0, 2.0))     # behind a road along a river
    L = dem(creek, half=2000.0)
    D = CV.check(rough(60, L), [L]).doubts
    assert [d.kind for d in D] == ["closed"] and abs(D[0].at[0] * M + 580) < 30


@pytest.mark.parametrize("wrong", [bridge, shoal])
def test_opening_the_channel_brings_the_mesh_close_to_the_truth(wrong):
    truth, L = dem(river(160, 5, True), half=2000.0), dem(wrong(river(160, 5, True)), half=2000.0)
    m = rough(90, L)
    C = CV.check(m, [L])
    y0 = 300 if wrong is bridge else -600
    near = lambda q: along(truth, q, lo=y0 - 250, hi=y0 + 250)
    cuts = [d.cut() for d in C.doubts]
    D = CV.corrected([L], cuts)
    assert len(D) == 2 and not CV.check(m, D).doubts
    n, k = CV.lay(m, cuts)
    r = CA.carry(n, D, step=0)
    assert k > 0 and (n.depth >= m.depth).all() and near(m).min() < -45 and near(r.mesh).min() > -35 and rms(near(r.mesh)) < 0.6 * rms(near(m))
    # matching to the wrong model as it is never takes away what the mesh carries at such a place
    assert near(CA.carry(m, [L], step=0).mesh).min() > near(m).min() - 5


def test_depths_from_a_corrected_model():
    """Cell averaging would make land beside a correction wet: nodes read a correction where they lie."""
    L = dem(bridge(river(160, 5, True)), half=2000.0)
    m = rough(60, L)
    cuts = [d.cut() for d in CV.check(m, [L]).doubts]
    S = oms.geodata.RasterStack("stack", CV.corrected([L], cuts))
    for how in ("ca", "linear"):
        a, b = (oms.interp_depth(m, x, L.crs, method=how)[0].depth for x in (L, S))
        k = np.flatnonzero(np.abs(a - b) > 1e-6)
        away = np.hypot(*(m.xy[k] * M - np.array([500 * np.sin(300 / 700), 300])).T)
        assert len(k) and (b[k] > a[k]).all() and away.max() < 200 and (np.abs(m.xy[k, 0] * M - 500 * np.sin(m.xy[k, 1] * M / 700)) < 160).all()


# ----------------------------------------------------------------------------- viewer, projects, commands
def viewer(tmp_path, f=None, size=90):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.tiff import write_tiff
    L = dem(f or bridge(river(160, 5, True)), half=2000.0)
    p = tmp_path / "dem.tif"
    write_tiff(p, L.read(), L.x0 - L.dx / 2, L.y0 - L.dy / 2, L.dx, -L.dy, epsg=4326, geographic=True)
    st = State(rough(size, L), None, leaf=4000)
    st._register_layer(G.load_layer(p))
    return st, p


def test_one_channel_at_a_time(tmp_path):
    st, _ = viewer(tmp_path)
    assert not st.channel_fit({"row": 0})["ok"] and not st.channel_apply()["ok"]
    r = st.check_channels({})
    assert r["ok"] and len(r["doubts"]) == 1 and len(r["doubt"]) == len(r["change"]) and max(r["doubt"]) == 0 and r["regions"]
    json.dumps(r, allow_nan=False)
    k = [i for i, q in enumerate(r["regions"]) if q["doubts"]][0]
    was, v = st.mesh, st.version
    a = st.channel_fit({"row": k, "keep_step": False})
    json.dumps(a, allow_nan=False)
    assert a["ok"] and st.mesh is was and st.version == v and a["changed"] and len(a["by"]) == len(a["nodes"]) and np.array(a["tri"]).max() < len(a["nodes"]) and len(a["added"]) == a["n_added"]
    assert len(a["along"]["s"]) == len(a["along"]["new"]) and a["sections"] and [q["s"] for q in a["sections"]] == sorted(q["s"] for q in a["sections"]) and a["flagged"][1] < a["flagged"][0]
    # opened where the elevation model closes it, in a width and depth of one's own
    q = r["regions"][k]["doubts"][0]
    b = st.channel_fit({"row": k, "keep_step": False, "cut": {"row": q["row"], "width": 120, "depth": 4.0}})
    top = lambda e, name: max(z for z, s in zip(e["along"][name], e["along"]["s"]) if z is not None)
    assert top(a, "model") > 1 and top(b, "model") < -3 and top(b, "new") < -2 and not st.flow_cuts
    longer = [st.channel_fit({"row": k, "keep_step": False, "reach": w})["along"]["s"][-1] for w in (0.5, 2, 4)]
    assert longer[0] < longer[1] <= longer[2]
    # an outline of one's own, and a depth
    o = np.array(b["outline"])
    c = o.mean(axis=0) + 0.6 * (o - o.mean(axis=0))
    d = st.channel_fit({"row": k, "outline": c.tolist(), "keep_step": False})
    assert d["ok"] and d["along"]["s"][-1] < a["along"]["s"][-1] and not st.channel_fit({"row": k, "outline": (o + 1e-3).tolist()})["ok"]
    j = len(a["along"]["s"]) // 4
    e = st.channel_fit({"row": k, "keep_step": False, "pins": [[*a["along"]["at"][j], 9.0]]})
    assert abs(e["along"]["new"][j] + 9.0) < 0.5
    # applied, as one step
    b = st.channel_fit({"row": k, "keep_step": False, "cut": {"row": q["row"], "width": 120, "depth": 4.0}})
    y = st.channel_apply()
    assert y["ok"] and y["changed"] == b["changed"] and st.mesh.n_nodes == was.n_nodes + b["n_added"] and len(st.flow_cuts) == 1 == len(st.flow_kept) and "opened" in y["message"] and len(y["flow"]["kept"]) == 1
    assert not st.channel_apply()["ok"] and (len(r["regions"]) < 2 or st.channel_fit({"row": 1 - k})["ok"]) and not st.check_channels({})["doubts"]
    now = st.mesh
    assert st.undo_redo("undo")["ok"] and st.channel_fit({"row": 0})["stale"] and np.array_equal(st.mesh.depth, was.depth) and not st.flow_cuts and not st.flow_kept
    assert st.undo_redo("redo")["ok"] and np.array_equal(st.mesh.depth, now.depth) and len(st.flow_cuts) == 1 == len(st.flow_kept)


def test_on_a_large_mesh_only_the_surroundings_are_touched(tmp_path):
    a, _ = viewer(tmp_path)
    b, _ = viewer(tmp_path)
    b.local_from = 0
    for st in (a, b):
        st.check_channels({})
        st.channel_fit({"row": 0, "keep_step": False})
        assert st.channel_apply()["ok"]
    assert np.array_equal(a.mesh.xy, b.mesh.xy) and np.array_equal(a.mesh.depth, b.mesh.depth) and set(map(tuple, np.sort(a.mesh.tri, axis=1).tolist())) == set(map(tuple, np.sort(b.mesh.tri, axis=1).tolist()))
    assert {k: v for k, v in a.report.counts().items()} == {k: v for k, v in b.report.counts().items()}
    d = b.mesh.depth.copy()
    assert b.undo_redo("undo")["ok"] and not b.flow_kept and b.undo_redo("redo")["ok"] and len(b.flow_kept) == 1 and np.array_equal(b.mesh.depth, d)


def test_kept_with_the_project_and_made_again(tmp_path):
    st, _ = viewer(tmp_path)
    r = st.check_channels({"limit": 15})
    k = [i for i, q in enumerate(r["regions"]) if q["doubts"]][0]
    st.channel_fit({"row": k, "keep_step": False, "cut": {"row": 0}})
    assert st.channel_apply()["ok"]
    bad = lambda s: sum(v < -15 for v in s.check_channels({"limit": 15})["change"])
    c = st.carry_channels({"keep": True, "keep_step": False, "limit": 15})
    assert c["ok"] and st.flow_again["limit"] == 15
    json.dumps(c, allow_nan=False)
    left = bad(st)
    assert left <= 2 < sum(v < -15 for v in r["change"])
    i = st.interp({"layer": "stack"})
    assert "with 1 channel correction" in i["message"] and bad(st) > 3
    n = st.carry_channels({"again": True})
    assert n["ok"] and n["changed"] and bad(st) <= left + 1
    p = tmp_path / "p.om2c"
    assert st.save_project({"path": str(p)})["ok"]
    s2 = State(None, None)
    assert s2.load_project({"path": str(p)})["ok"] and s2.flow_info() == st.flow_info() and s2.flow_doc() == st.flow_doc() and not s2.check_channels({})["doubts"]
    s2.interp({"layer": "stack"})
    assert s2.carry_channels({"again": True})["changed"] and bad(s2) <= left + 1
    # taken back, or said to be right
    assert st.flow_doubt({"do": "forget", "kept": 0})["ok"] and not st.flow_kept
    assert st.flow_doubt({"do": "forget", "cut": 0})["ok"] and not st.flow_cuts and st.check_channels({})["doubts"]
    assert st.flow_doubt({"do": "right"})["ok"] and len(st.flow_right) == 1 and not st.check_channels({})["doubts"]
    assert st.flow_doubt({"do": "forget", "again": True})["ok"] and st.flow_again is None and st.carry_channels({"again": True})["changed"] == 0
    # only an area, which is not kept to be done again
    box = lonlat_to_merc(np.array([-0.02, 0.02]), np.array([0.004, 0.02])).tolist()
    st.interp({"layer": "stack"})
    d = st.mesh
    a = st.carry_channels({"region": {"type": "bbox", "coords": box}, "keep": True, "keep_step": False})
    k = np.flatnonzero(st.mesh.depth[:d.n_nodes] != d.depth)
    assert a["changed"] and st.flow_again is None and d.xy[k, 1].min() > 0.004 - 600 / M
    e = State(None, None)
    assert not e.carry_channels({})["ok"] and not e.flow_doubt({"do": "right"})["ok"] and not e.channel_fit({})["ok"]


def test_command(tmp_path, capsys):
    st, p = viewer(tmp_path)
    oms.write_mesh(tmp_path / "m.14", st.mesh)
    a = str(tmp_path / "m.14")
    assert main(["conveyance", a, "--dem", str(p), "--fix", str(tmp_path / "n.14"), "--step", "0"]) == 0
    t = capsys.readouterr().out
    assert "elevation model seems wrong at" in t and "after" in t and (tmp_path / "n.14").exists()
    assert main(["conveyance", a, "--dem", str(p), "--open", "--fix", str(tmp_path / "o.14"), "--depths-only"]) == 0
    t = capsys.readouterr().out
    assert "opened the channel" in t and "seems wrong" not in t and oms.read_mesh(tmp_path / "o.14").n_nodes == st.mesh.n_nodes


def test_a_mesh_in_another_coordinate_system():
    """A mesh in metres (UTM) is matched as the same mesh in longitude and latitude is."""
    from oceanmeshstudio.crs import CRS
    L = dem(river(120, 5), half=2000.0)
    m = rough(100, L)
    c = CRS.parse("EPSG:32631")
    p = Mesh(np.asarray(c.from_lonlat(m.xy[:, 0], m.xy[:, 1])), m.tri, dict(m.node_attrs), geographic=False)
    place = lambda xy: np.asarray(c.to_lonlat(xy[:, 0], xy[:, 1]))
    a, b = CA.carry(m, [L], step=0), CA.carry(p, [L], step=0, place=place)
    assert a.info["regions"] == b.info["regions"] and abs(len(a.info["added"]) - len(b.info["added"])) <= 2 and b.info["after"].change.min() > a.info["after"].change.min() - 5
