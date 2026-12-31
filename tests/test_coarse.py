"""Models that need a Courant number above a limit, such as SCHISM: where a mesh is too coarse, and refining it there."""
import sys
from pathlib import Path

import numpy as np
import pytest

import oceanmeshstudio as oms
from oceanmeshstudio import changes as CH
from oceanmeshstudio import coarse as CO
from oceanmeshstudio import edgefx as EF
from oceanmeshstudio import geodata as G
from oceanmeshstudio import obvious as OB
from oceanmeshstudio.cli import main
from oceanmeshstudio.issues import Thresholds, find_issues, update_report
from oceanmeshstudio.mesh import BoundaryString, Mesh
from oceanmeshstudio.quality import edge_lengths, element_area, element_quality, smallest_courant

sys.path.insert(0, str(Path(__file__).parent))
import test_carry as TC  # noqa: E402
import test_stepfix as TS  # noqa: E402
from test_oceanmeshstudio import build_inputs, synthetic_dem  # noqa: E402, F401

quiet = lambda *a: None  # noqa: E731


def slope(geo=True):
    """Elements of about 200 m, in 1 m of water in the middle and 20 m at the sides."""
    return TS.grid(depth=lambda P: 1 + 19 * np.abs(P[:, 0]) / 3000, geo=geo)


def test_largest_sides_are_those_of_the_manual():
    # SCHISM's manual, table of the coarsest grid sizes at 100 s; and dry land at a wave speed of 1 m/s
    for h, dx in ((1, 790), (10, 2500), (50, 5500), (100, 7900), (500, 17000), (1000, 25000), (4000, 50000)):
        assert CO.largest_side(h, 100.0) == pytest.approx(dx, rel=0.03)
    assert CO.largest_side(-3.0, 100.0) == CO.largest_side(0.0, 100.0) == pytest.approx(250, rel=0.02)


@pytest.mark.parametrize("geo", [True, False])
def test_measure(geo):
    m = slope(geo)
    S = CO.sizes(m)
    L, h = edge_lengths(m), m.depth[m.edges].mean(axis=1)
    c = 100 * np.sqrt(9.81 * np.maximum(h, 0.1)) / L
    assert np.allclose(smallest_courant(m, 100.0), c[m.elem_edge].min(axis=1), rtol=1e-3) and S.now == pytest.approx(0.4 * 100 / c.min(), rel=1e-3)
    assert not S.places(S.now)[1] and CO.sizes(m, 0.2).now == pytest.approx(S.now / 2)
    dt = 0.5 * S.now
    P, n, elems = S.places(dt)
    assert n == len(P) and elems == sum(p["elems"] for p in P) == int(S.bad(dt).sum()) and [p["limit"] for p in P] == sorted((p["limit"] for p in P), reverse=True)
    assert all(p["courant"] < 0.4 and p["side"] > p["most"] and p["most"] == pytest.approx(CO.largest_side(p["depth"], dt), rel=1e-3) for p in P)


@pytest.mark.parametrize("geo", [True, False])
def test_refine(geo):
    m = slope(geo)
    dt = 0.3 * CO.sizes(m).now
    r = CO.refine(m, dt)
    q, S = r.mesh, CO.sizes(m)
    assert CO.sizes(q).now <= dt * (1 + 1e-9) and r.info["added"] == q.n_nodes - m.n_nodes > 0 and not r.info["left"] and "fine enough" in r.info["message"]
    assert element_area(q).sum() == pytest.approx(element_area(m).sum(), rel=1e-6) and element_quality(q).min() > 0.3 and element_quality(q).mean() > 0.95
    assert r.info["added"] < 1.6 * r.info["about"] and r.info["about"] < 2 * r.info["added"]
    # no finer than it has to be
    assert np.median(CO.sizes(q).elem[CO.sizes(q).elem > 0.3 * dt]) > 0.5 * dt
    # and nothing changes away from what was too coarse
    few = 0.7 * S.now
    bad, near = S.bad(few), CO.refine(m, few).mesh
    far = np.setdiff1d(np.arange(m.n_elems), m.ring_elements(np.unique(m.tri[bad]), 6))
    rows = lambda a, E: {tuple(sorted(map(tuple, a.xy[t]))) for t in a.tri[E]}  # noqa: E731
    assert len(far) > 100 and rows(m, far) <= rows(near, np.arange(near.n_elems))
    assert set(q.node_attrs) == set(m.node_attrs) and set(q.elem_attrs) == set(m.elem_attrs)
    c = {k: v for k, v in find_issues(q).counts().items() if v}
    assert sum(c.values()) < 40 and not any(find_issues(q).counts().get(k) for k in ("inverted", "nonmanifold_edge", "dangling"))


def test_already_fine_far_too_coarse_and_one_place():
    m = slope()
    now = CO.sizes(m).now
    r = CO.refine(m, now * 1.01)
    assert not r.changed and r.mesh is m and "is fine enough" in r.info["message"]
    r = CO.refine(m, now * 0.02)
    assert not r.changed and r.info["refused"] and "nothing was changed" in r.info["message"]
    dt = 0.7 * now
    G_ = CO.sizes(m).groups(dt)
    r = CO.refine(m, dt, only=G_[0])
    left = CO.sizes(r.mesh).groups(dt)
    assert r.changed and len(left) == len(G_) - 1 and "places asked for" in r.info["message"]
    for bad in (0, -5):
        with pytest.raises(ValueError):
            CO.refine(m, bad)
    with pytest.raises(ValueError, match="depths"):
        CO.sizes(Mesh(m.xy, m.tri, geographic=True))


def test_shoreline_weirs_and_kept_elements():
    m = slope()
    dt = 0.4 * CO.sizes(m).now
    loop = m.boundary_edges
    s = [int(loop[0, 0])]
    nxt = {}
    for a, b in loop.tolist():
        nxt.setdefault(a, []).append(b), nxt.setdefault(b, []).append(a)
    was = -1
    while len(s) < 40:
        n = [v for v in nxt[s[-1]] if v != was][0]
        was = s[-1]
        s.append(n)
    m = Mesh(m.xy, m.tri, m.node_attrs, m.elem_attrs, [BoundaryString("land", np.array(s), 20)], m.fixed, m.frozen, True)
    q = CO.refine(m, dt).mesh
    b = q.boundaries[0].nodes
    old = {tuple(p) for p in m.xy[s]}
    assert old <= {tuple(p) for p in q.xy[b]} and len(b) >= len(s)              # the shoreline's nodes stay, and new ones lie in its string
    e = {tuple(sorted(x)) for x in q.boundary_edges.tolist()}
    assert all(tuple(sorted(x)) in e for x in zip(b[:-1].tolist(), b[1:].tolist()))
    # elements that are kept as they are stay too coarse, and it says so
    S = CO.sizes(m)
    m.frozen = np.zeros(m.n_elems, bool)
    m.frozen[S.elem.argmax()] = True
    r = CO.refine(m, dt)
    assert r.info["left"] and "kept as they are" in r.info["left"][0]["why"] and "still too coarse" in r.info["message"]


def test_the_check_and_its_updates():
    m = slope()
    dt = 0.6 * CO.sizes(m).now
    th = Thresholds(dt=dt, model="schism")
    c = find_issues(m, th)
    assert c.issues["too_coarse"].count == CO.sizes(m).bad(dt).sum() > 0 and "courant" not in c.issues
    assert "too_coarse" not in find_issues(m, Thresholds(dt=dt)).issues and "too_coarse" not in find_issues(m, Thresholds(model="schism")).issues
    k = int(c.issues["too_coarse"].index[0])
    p = m.xy.copy()
    p[m.tri[k, 0]] += 0.2 * (m.xy[m.tri[k, 1]] - p[m.tri[k, 0]])
    n = m.with_positions(p, m.node_attrs)
    u = update_report(c, n, n.ring_elements(m.tri[k, :1], 1))
    assert sorted(u.issues["too_coarse"].index) == sorted(find_issues(n, th).issues["too_coarse"].index)


def test_new_nodes_take_their_depth_from_the_elevation_model(tmp_path):
    st, dem = TC.viewer(tmp_path)
    m, L = st.mesh, [G.load_layer(dem)]
    dt = 0.6 * CO.sizes(m).now
    from oceanmeshstudio.transect import elevations
    r = CO.refine(m, dt, dems=L)
    q = r.mesh
    old = {tuple(p): h for p, h in zip(m.xy, m.depth)}
    new = np.array([tuple(p) not in old for p in q.xy])
    z = elevations(L, q.xy[new])
    ok = np.isfinite(z)
    assert r.changed and ok.sum() > 10 and np.allclose(q.depth[new][ok], -z[ok]) and CO.sizes(q).now <= dt * (1 + 1e-9)
    assert all(old[tuple(p)] == h for p, h in zip(q.xy[~new], q.depth[~new]))


def fixed(tmp_path, *more):
    st, dem = TC.viewer(tmp_path)
    oms.write_mesh(tmp_path / "m.14", st.mesh)
    dt = round(0.6 * CO.sizes(st.mesh).now, 2)
    return tmp_path / "m.14", tmp_path / "n.14", dem, dt


def test_command_line(tmp_path, capsys):
    a, b, dem, dt = fixed(tmp_path)
    assert main(["timestep", str(a), "--model", "schism", "--target", str(dt)]) == 0
    out = capsys.readouterr().out
    assert "too coarse for" in out and "Courant number 0." in out and "refining them adds about" in out
    assert main(["fix", str(a), str(b), "--model", "schism", "--target", str(dt), "--dem", str(dem)]) == 0
    out = capsys.readouterr().out
    q, c = oms.read_mesh(b), CH.read(b)
    assert CO.sizes(q).now <= dt * 1.001 and "nodes added" in out and [s["kind"] for s in c.runs[0]["steps"]] == ["quality", "timestep", "channel"]
    D = c.of("timestep")
    assert D and all(p["model"] == "schism" and p["cr"] == 0.4 and p["before"]["Smallest Courant number"] <= 0.4 <= p["after"]["Smallest Courant number"] + 1e-3 and p["old"] and p["box"] for p in D)
    # nothing was made coarser again by matching the channels
    assert not find_issues(q, Thresholds(dt=dt * 1.001, model="schism")).issues["too_coarse"].count
    assert main(["timestep", str(a), "--model", "schism", "--target", str(dt), "--fix", str(tmp_path / "o.14"), "--dem", str(dem)]) == 0
    assert CO.sizes(oms.read_mesh(tmp_path / "o.14")).now <= dt * 1.001 and CH.read(tmp_path / "o.14").of("timestep")
    assert main(["timestep", str(a), "--model", "schism", "--target", str(dt / 1000), "--fix", str(tmp_path / "p.14")]) == 1 and not (tmp_path / "p.14").exists()
    for bad in (["fix", str(a), str(b), "--model", "schism"], ["build", "x.om2c", "--model", "schism"]):
        with pytest.raises(SystemExit):
            main(bad)


def test_adcirc_is_as_before(tmp_path):
    a, b, dem, _ = fixed(tmp_path)
    m = oms.read_mesh(a)
    one, _ = OB.fix(m, target=4.8, say=quiet)
    two, c = OB.fix(m, target=4.8, model="adcirc", cr=0.5, say=quiet)
    assert (one.xy == two.xy).all() and (one.tri == two.tri).all() and all("model" not in q for q in c.places)
    with pytest.raises(ValueError, match="adcirc or schism"):
        OB.fix(m, model="other", say=quiet)


def test_sizes_when_building(build_inputs, synthetic_dem):
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.gui.server import size_options
    dom, shore = build_inputs
    D = Domain([Nest("d", outline=[dom.parts[0]], shorelines=[shore], dems=[synthetic_dem], h0=300)], need_dem=True)
    base = {"use_dis": True, "dis": 0.3, "max_el": 6000}
    dt = 100.0
    free = EF.build_nest_size(D, 0, size_options(base))
    got = EF.build_nest_size(D, 0, size_options({**base, "dt": dt, "model": "schism"}))
    h0, z = D.data[0].nest.h0, D.data[0].z
    most = CO.largest_side(-np.where(np.isfinite(z), z, 0), dt)
    assert (got.H <= np.maximum(CO.FIT * most, h0) * 1.001).all() and (got.H <= free.H * 1.001).all() and (got.H < 0.9 * free.H).any() and got.dt == dt and "above 0.4" in " ".join(got.notes)
    with pytest.raises(ValueError, match="in seconds"):
        EF.build_nest_size(D, 0, size_options({**base, "dt": "auto", "model": "schism"}))
    assert any(i["field"] == "dt" and i["level"] == "error" for i in EF.check_options(h0, size_options({**base, "dt": "auto", "model": "schism"})))


def test_in_the_viewer(tmp_path):
    from oceanmeshstudio.gui.server import State
    a, b, dem, dt = fixed(tmp_path)
    st = State(oms.read_mesh(a), a, leaf=4000)
    st._register_layer(G.load_layer(dem))
    st.set_thresholds({"model": "schism", "dt": dt})
    r = st.time_steps({"model": "schism", "cr": 0.4, "target": dt})
    assert r["ok"] and r["model"] == "schism" and r["n_places"] and r["dems"] == 1 and st.report.counts()["too_coarse"] == r["n_elems"] and "courant" not in st.report.counts()
    p = r["places"][0]
    assert p["box"][0] <= p["merc"][0] <= p["box"][2] and st.stats()["courant_min"] == pytest.approx(p["courant"], rel=1e-3)
    n = st.mesh.n_nodes
    one = st.mesh_op({"op": "refine", "dt": dt, "elem": p["elem"], "version": r["version"]})
    assert one["ok"] and st.mesh.n_nodes > n and st.time_steps({"model": "schism", "target": dt})["n_places"] < r["n_places"]
    assert not st.mesh_op({"op": "refine", "dt": dt, "elem": p["elem"], "version": r["version"]})["ok"]          # another mesh since
    assert st.mesh_op({"op": "refine", "dt": dt})["ok"] and not st.report.counts().get("too_coarse")
    assert not st.mesh_op({"op": "refine", "dt": dt})["ok"]
    st.undo_redo("undo")
    st.undo_redo("undo")
    assert st.mesh.n_nodes == n
    # a mesh refined on the command line is checked for what it was refined for
    assert main(["fix", str(a), str(b), "--model", "schism", "--target", str(dt)]) == 0
    st = State(oms.read_mesh(b), b, leaf=4000)
    assert (st.thresholds.model, st.thresholds.dt, st.thresholds.min_courant) == ("schism", dt, 0.4) and not st.report.counts().get("too_coarse")
    i = next(q["i"] for q in st.done_places()["places"] if q["kind"] == "timestep")
    assert st.done_one({"i": i})["model"] == "schism"


def test_the_report(tmp_path):
    from oceanmeshstudio import quality_report as QR
    m = slope()
    dt = 0.6 * CO.sizes(m).now
    page = QR.page(m, thresholds=Thresholds(dt=dt, model="schism"))
    assert "such as SCHISM" in page and "Too coarse for the time step" in page and "smallest time step" in page
    assert "such as SCHISM" not in QR.page(m, thresholds=Thresholds(dt=dt))
