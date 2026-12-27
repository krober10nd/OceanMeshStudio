"""Making a mesh allow a time step, a place at a time: what is changed, what is not, and why it may not be reached."""
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import Delaunay, cKDTree

import oceanmeshstudio as oms
from oceanmeshstudio import stepfix as SF
from oceanmeshstudio import timestep as TS
from oceanmeshstudio.cli import main
from oceanmeshstudio.issues import find_issues
from oceanmeshstudio.meshops import bound_courant
from oceanmeshstudio.mesh import BoundaryString, Mesh
from oceanmeshstudio.operators import _quality
from oceanmeshstudio.quality import edge_lengths, element_area

sys.path.insert(0, str(Path(__file__).parent))
import test_carry as TC  # noqa: E402

D = 111194.93


def grid(extra=(), h=200.0, n=31, jitter=20.0, depth=20.0, geo=True):
    """Elements of about 200 m in 20 m of water, with nodes put beside others: (where, how far away)."""
    r = np.random.default_rng(1)
    x, y = np.meshgrid(np.arange(n) * h, np.arange(n) * h * 0.866)
    P = np.c_[(x + (np.arange(n)[:, None] % 2) * h / 2).ravel(), y.ravel()] + r.uniform(-jitter, jitter, (n * n, 2))
    P -= P.mean(axis=0)
    for at, by in extra:
        P = np.r_[P, [P[np.hypot(*(P - at).T).argmin()] + by]]
    t = Delaunay(P).simplices
    q = _quality(P, t)
    c = P[t].mean(axis=1)
    t = np.where((q < 0)[:, None], t[:, ::-1], t)[(np.abs(q) > 0.15) | (np.abs(c) < 0.8 * np.abs(P).max(axis=0)).all(axis=1)]         # none that lie flat along the edge
    d = np.full(len(P), depth) if np.isscalar(depth) else depth(P)
    return Mesh(P / D if geo else P, t, {"depth": d, "id": np.arange(len(P))}, geographic=geo).compact().oriented()


def place(m, dt, k=0, **o):
    g = TS.steps(m).groups(dt)[k]
    return SF.fit(m, SF.outline_of(m, g), dt, **o)


def alike(m, n, outline):
    """That a mesh is the same outside an outline: every node there where it was, as deep as it was, with the same elements."""
    ins = np.zeros(m.n_nodes, bool)
    ins[SF._within(m, outline)] = True
    a, b = {int(i): (tuple(p), d) for i, p, d in zip(m.node_attrs["id"][~ins], m.xy[~ins], m.depth[~ins])}, dict(zip(n.node_attrs["id"].tolist(), zip(map(tuple, n.xy), n.depth)))
    assert all(b[i] == v for i, v in a.items())
    rows = lambda q, away: {tuple(sorted(t)) for t in q.node_attrs["id"][q.tri].tolist() if not away.intersection(t)}
    away = set(m.node_attrs["id"][ins].tolist())
    assert rows(m, away) == rows(n, away)


NEAR = [((0, 0), (50, 30))]


@pytest.mark.parametrize("geo", [True, False])
def test_moving_is_tried_first_and_is_enough(geo):
    m = grid(NEAR, geo=geo)
    assert TS.steps(m).now < 2
    F = place(m, 3.0)
    n = F.put(m)
    assert F.done and TS.steps(n).now >= 3 and (F.turned, F.removed, F.shallower) == (0, 0, 0) and 1 <= F.moved <= 6 and n.n_nodes == m.n_nodes and F.quality[1] > F.quality[0]
    assert np.array_equal(n.tri, m.tri) and (n.xy != m.xy).any(axis=1).sum() == F.moved and TS.steps(m).now < 2                       # the mesh given is not touched
    assert 5 < F.shift.max() < 30                                 # the edge had 58 m and needs 88
    alike(m, n, F.outline)
    F2 = place(m, 2.1)
    assert F2.done and F2.shift.max() < F.shift.max() / 3         # no farther than needed


def test_depths_go_along_from_the_mesh_as_it_was():
    m = grid(NEAR, depth=lambda P: 20 + P[:, 0] / 500)
    F = place(m, 3.0)
    n = F.put(m)
    assert F.moved and np.abs(n.depth - (20 + n.xy[:, 0] * D / 500)).max() < 1e-6


def test_removing_only_where_moving_and_flipping_are_not_enough():
    m = grid(NEAR)
    F = place(m, 3.0, move=False, flip=False)
    n = F.put(m)
    assert F.done and F.removed == 1 and n.n_nodes == m.n_nodes - 1 and n.n_elems == m.n_elems - 2 and not find_issues(n).counts().get("inverted")
    alike(m, n, F.outline)
    # twenty-five nodes where there is room for few
    crowd = grid([((0, 0), (r * np.cos(a), r * np.sin(a))) for r in (40, 80, 120) for a in np.arange(8) * np.pi / 4])
    F = place(crowd, 5.2)
    assert F.done and 1 <= F.removed <= 23 and F.quality[1] >= F.quality[0] and F.shift.max() < 110
    F = place(crowd, 5.2, remove=False)
    assert not F.done and any("removing nodes may do it" in w for w in F.left)
    F = place(m, 3.0, move=False, flip=False, remove=False)
    assert F.changed == 0 and F.put(m) is m and not F.done


def test_an_edge_is_turned():
    """Two elements over a short diagonal: the other one is long enough."""
    P = np.array([[0, 0], [200, 0], [100, 40], [100, -40.0], [-150, 170], [100, 210], [350, 170], [350, -170], [100, -210], [-150, -170]])
    t = np.array([[0, 3, 2], [3, 1, 2], [0, 2, 4], [4, 2, 5], [5, 2, 6], [6, 2, 1], [1, 3, 7], [7, 3, 8], [8, 3, 9], [9, 3, 0], [0, 4, 9], [1, 7, 6]])
    m = Mesh(P, t, {"depth": np.full(10, 10.0)}, geographic=False)
    m = m.with_positions(m.xy)
    F = SF.fit(m, np.array([[-300, -300], [500, -300], [500, 300], [-300, 300.0]]), 4.0, move=False, remove=False)
    assert F.turned == 1 and F.dt > F.was and F.put(m).n_elems == m.n_elems


def coast(turn=0.0):
    """Water north of a shoreline along y = 0, one node of which is 40 m from the next."""
    x = np.r_[np.arange(0, 2001, 200.0), 960.0]
    P = np.vstack([np.c_[x, np.where(x == 960, turn, 0)]] + [np.c_[np.arange(0, 2001, 200.0) + (r % 2) * 100, np.full(11, r * 173.0)] for r in range(1, 9)])
    t = Delaunay(P).simplices
    q = _quality(P, t)
    t = np.where((q < 0)[:, None], t[:, ::-1], t)[np.abs(q) > 0.15]
    m = Mesh(P, t, {"depth": np.full(len(P), 10.0), "id": np.arange(len(P))}, geographic=False)
    m.boundaries = [BoundaryString("land", np.argsort(x, kind="stable"), 20)]
    return m


def test_the_shoreline():
    m = coast()
    F = place(m, 3.0)
    n = F.put(m)
    assert F.done and F.coastal == 1 and F.removed == 1 and len(n.boundaries) == 1 and len(n.boundaries[0].nodes) == 11 and (np.diff(n.xy[n.boundaries[0].nodes, 0]) > 0).all()
    ends = lambda q: np.sort(q.xy[np.unique(q.boundary_edges)], axis=0)[[0, -1]]
    assert np.array_equal(ends(m), ends(n)) and np.isclose(element_area(m).sum(), element_area(n).sum())
    F = place(m, 3.0, coast=False)
    assert not F.done and F.changed == 0 and any("shoreline" in w for w in F.left)
    m = coast(-30.0)                                              # it turns there: the node stays
    F = place(m, 3.0)
    assert not F.done and any("shoreline" in w for w in F.left)


def test_kept_nodes_and_weirs():
    m = grid(NEAR)
    S = TS.steps(m)
    e = m.edges[edge_lengths(m).argmin()]
    m.fixed[e] = True
    F = place(m, 3.0)
    n = F.put(m)
    at = [int(np.flatnonzero(n.node_attrs["id"] == m.node_attrs["id"][v])[0]) for v in e]
    assert not F.done and np.array_equal(n.xy[at], m.xy[e]) and "both ends lie on a line that is kept" in F.left and S.now == F.was
    # a barrier's nodes keep their depth: that is its crest's business
    m.boundaries = [BoundaryString("land", e, 23, [[1.0, 1.0]] * 2)]
    F = place(m, 3.0, move=False, flip=False, remove=False, bed=True)
    assert F.changed == 0


def test_the_bed():
    m = grid(NEAR)
    F = place(m, 2.2, move=False, flip=False, remove=False, bed=True, most=25)
    n = F.put(m)
    h = m.depth - n.depth
    L = edge_lengths(m)
    v, L = m.edges[L.argmin()], L.min()
    need = 20 - float(TS.depth_for(L / SF.SPARE, 2.2))
    assert F.done and np.array_equal(n.xy, m.xy) and np.allclose(h[v], need, atol=1e-3) and h.max() < need + 1e-3 and h.min() >= 0       # just as shallow as it takes, and no more
    d = np.hypot(*((m.xy - m.xy[v].mean(axis=0)) * D).T)
    ring = [h[(d >= a) & (d < a + 150)].max() for a in (0, 150, 300, 450)]
    assert (np.diff(ring) < 0).all() and ring[1] > 0.1 * need and h[d > 1000].max() == 0                 # it fades out
    alike(m, n, F.outline)
    wide = place(m, 2.2, move=False, flip=False, remove=False, bed=True, most=25, fade=2000)
    assert wide.bed.sum() > 1.3 * F.bed.sum() and np.isclose(wide.bed.max(), F.bed.max(), atol=1e-3)
    # the limit holds, and nothing is raised for a time step that is out of reach
    F = place(m, 3.0, move=False, flip=False, remove=False, bed=True, most=10)
    assert not F.done and F.dt > F.was and np.isclose(F.bed.max(), 2.0, atol=1e-3) and any("more than 10% of the depth" in w for w in F.left)
    shoal = grid(NEAR, depth=0.8)
    F = place(shoal, 6.0, move=False, flip=False, remove=False, bed=True)
    assert F.changed == 0 and "too short even in 1 m of water" in F.left
    # with everything allowed the bed is left alone where the mesh is enough
    F = place(m, 3.0, bed=True)
    assert F.done and F.shallower == 0


def test_side_and_depth_are_each_others_way_back():
    for v in ("om2d", 1.5):
        h = np.array([1.0, 2, 10, 4000])
        assert np.allclose(TS.depth_for(TS.side_for(h, 2.0, 0.5, v), 2.0, 0.5, v), h)
    assert TS.depth_for(1.0, 2.0) < 1 and TS.side_for(-5, 2.0) == TS.side_for(1, 2.0)
    m = grid(NEAR)
    S = TS.steps(m)
    assert np.isclose(float(TS.side_for(m.depth[S.order[0]], S.now)), S.edge[S.order[0]])


def test_groups_go_with_the_list():
    m = grid([((0, 0), (50, 30)), ((2000, 0), (40, 30)), ((-2000, 1000), (0, 60))])
    S = TS.steps(m)
    P, n, k = S.places(3.0)
    G = S.groups(3.0)
    assert n == len(G) == 3 and [p["node"] for p in P] == [g[S.node[g].argmin()] for g in G] and [p["nodes"] for p in P] == [len(g) for g in G] and k == sum(map(len, G))
    assert S.groups(0.1) == [] and S.places(0.1) == ([], 0, 0)


def test_everything_at_once():
    m = grid([((0, 0), (50, 30)), ((2000, 0), (40, 30)), ((-2000, 1000), (0, 60)), ((250, 0), (30, -40))])
    said = []
    r = SF.fix_all(m, 3.0, say=lambda i, n: said.append((i, n)))
    assert TS.steps(r.mesh).now >= 3 and r.info["left"] == [] and r.info["moved"] < 40 and "The mesh allows" in r.info["message"] and said
    one = SF.fix_all(m, 3.0, only=lambda p: p[0] * D > 1500)
    assert 1 <= one.info["moved"] < r.info["moved"] and one.info["places"] == 1 and TS.steps(one.mesh).now < 3
    none = SF.fix_all(r.mesh, 3.0)
    assert none.changed == 0 and none.mesh is r.mesh and "Nothing is in the way" in none.info["message"]
    # a mesh that is too fine as a whole wants larger elements: said, not forced
    r = SF.fix_all(grid(n=14), 14.0)
    assert r.info["left"] and any("larger elements" in q["why"] for q in r.info["left"])


def test_attributes_and_elements_stay_in_order():
    m = grid([((0, 0), (40 * np.cos(a), 40 * np.sin(a))) for a in np.arange(8) * np.pi / 4])
    m.elem_attrs["kind"] = (m.centroids()[:, 0] > 0).astype(int) if hasattr(m, "centroids") else (m.xy[m.tri].mean(axis=1)[:, 0] > 0).astype(int)
    n = SF.fix_all(m, 3.0).mesh
    away = np.abs(n.xy[n.tri].mean(axis=1)[:, 0]) * D > 700
    assert len(n.elem_attrs["kind"]) == n.n_elems and np.array_equal(n.elem_attrs["kind"][away], (n.xy[n.tri].mean(axis=1)[:, 0] > 0).astype(int)[away])
    assert "_work" not in "".join(n.node_attrs) and set(n.node_attrs) == set(m.node_attrs)


def test_across_180_degrees():
    m = grid(NEAR)
    x = m.xy + [180.0, 0]
    x[:, 0] = (x[:, 0] + 180) % 360 - 180
    m = m.with_positions(x)
    F = place(m, 3.0)
    n = F.put(m)
    assert F.done and F.removed == 0 and np.abs(n.xy[:, 0]).max() <= 180 and TS.steps(n).now >= 3 and F.moved <= 6


def test_what_it_asks_for():
    m = grid(NEAR)
    o = SF.outline_of(m, TS.steps(m).groups(3.0)[0])
    assert SF.fit(m, o + 10, 3.0) is None
    for k in ({"dt": 0}, {"cr": 0}, {"most": 100}, {"quality": 1.0}, {"fade": 0}):
        with pytest.raises(ValueError):
            SF.fit(m, o, **{"dt": 3.0, **k})
    with pytest.raises(ValueError, match="interpolate the depths"):
        SF.fit(Mesh(m.xy, m.tri, {}, geographic=True), o, 3.0)


def test_what_it_does_to_a_channel():
    L = TC.dem(TC.river(120.0, 5.0))
    m = TC.rough(60, L)
    dt = TS.steps(m).suggest() * 1.2
    F = place(m, dt)
    n, less, more = SF.flow(F, m)
    assert n >= 3 and 0 <= less < 30 and more < 30
    B = place(m, dt, move=False, flip=False, remove=False, bed=True, most=30)
    assert B.shallower and SF.flow(B, m)[1] > 5 and SF.flow(B, m)[2] < 1
    assert SF.flow(place(grid(NEAR), 3.0), grid(NEAR)) is None      # open water


def test_removing_nodes_smooths_only_beside_them():
    m = grid(NEAR)
    for r in (bound_courant(m, 3.0), TS.mend(m, 3.0)):
        d = cKDTree(r.mesh.xy).query(m.xy)[0] * D
        far = np.hypot(*(m.xy * D).T) > 1200
        assert r.changed == 1 and TS.steps(r.mesh).now >= 3 and d[far].max() == 0 and set(r.mesh.node_attrs) == set(m.node_attrs)


# ----------------------------------------------------------------------------- the viewer's side and the command
def test_one_place_at_a_time(tmp_path):
    st = TC.viewer(tmp_path)
    st = st[0] if isinstance(st, tuple) else st
    dt = st.time_steps({})["target"] * 1.1
    ask = lambda **k: st.step_fit({"target": dt, "node": st.time_steps({"target": dt})["places"][0]["node"], "version": st.version, **k})
    seen = {}
    for large in (False, True):
        st.local_from = 0 if large else 150_000
        for k in ({}, {"move": False, "flip": False}, {"move": False, "flip": False, "remove": False, "bed": True}):
            was, r = st.mesh, ask(**k)
            xy, tri = was.xy.copy(), was.tri.copy()
            assert r["ok"] and r["changed"] and np.array_equal(st.mesh.xy, xy) and r["limit"][1] > r["limit"][0] and len(r["along"]["s"]) == len(r["along"]["new"]) == 161 and r["flow"] is not None
            assert max(map(max, r["after"]["tri"])) < len(r["after"]["nodes"]) == len(r["after"]["limit"])
            a = st.step_apply({})
            assert a["ok"] and np.isclose(st.time_steps({"target": dt})["now"], r["whole"][1])
            seen.setdefault(str(k), []).append(sorted(map(tuple, st.mesh.xy.round(9).tolist())))
            assert st.undo_redo("undo")["ok"] and np.array_equal(st.mesh.xy, xy) and np.array_equal(st.mesh.tri, tri)
    assert all(a == b for a, b in seen.values())                    # the same on a large mesh
    st.local_from = 150_000
    old = st.version
    r = ask()
    q = np.array(r["outline"])
    assert ask(outline=(q.mean(axis=0) + 1.5 * (q - q.mean(axis=0))).tolist())["ok"] and not ask(outline=q[:2].tolist())["ok"] and not ask(outline=(q + 0.2).tolist())["ok"]
    assert len(ask(reach=6)["before"]["tri"]) > len(r["before"]["tri"])
    all_ = st.step_all({"target": dt})
    assert all_["ok"] and all_["changed"] and st.time_steps({"target": dt})["n_places"] == 0 and not all_["left"]
    assert st.step_fit({"target": dt, "node": 0, "version": old})["stale"] and st.step_apply({})["stale"] and st.step_all({"target": dt})["changed"] == 0
    assert not st.step_fit({"target": 0})["ok"] and not type(st)(None, None).step_all({"target": 2})["ok"]


def test_command(tmp_path, capsys):
    oms.write_mesh(tmp_path / "m.14", grid(NEAR))
    a, b = str(tmp_path / "m.14"), str(tmp_path / "n.14")
    assert main(["timestep", a, "--target", "3", "--fix", b]) == 0
    out = capsys.readouterr().out
    assert "moved" in out and TS.steps(oms.read_mesh(b)).now >= 3 * (1 - 1e-6)
    assert main(["timestep", a, "--target", "2.2", "--fix", b, "--by", "bed", "--shallower", "30", "--overwrite"]) == 0 and "shallower" in capsys.readouterr().out
    assert main(["timestep", a, "--target", "3", "--fix", b, "--by", "bed", "--shallower", "1", "--overwrite"]) in (0, 1) and "still in the way" in capsys.readouterr().out
