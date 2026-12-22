"""Edits of large meshes made on their surroundings only: always the same as editing and checking the whole mesh (change
improve-boundaries-..., part J).  Small meshes stand in for large ones by lowering State.local_from."""
import numpy as np
import pytest

from oceanmeshstudio import operators as O
from oceanmeshstudio import workarea as W
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.issues import Thresholds, find_issues
from oceanmeshstudio.mesh import Mesh
from test_workarea import full, same, triangles


def state(local=True, n=45, depth_check=True, mesh=None):
    m = mesh if mesh is not None else full(n)
    th = Thresholds(dt=20.0, max_slope=0.004) if depth_check else Thresholds()
    s = State(W.own_copy(m), None, thresholds=th, leaf=500)
    s.local_from = 0 if local else np.inf
    s._hook()
    for name in ("quality", "min_angle", "area_change", "size", "issues"):
        s.field(name)
    s.quick_summary()
    return s


def entries(rep, m):
    """The report as sets, whatever the order: element and node numbers, group members, loops."""
    out = {}
    for k, i in rep.issues.items():
        if i.kind == "group":
            out[k] = sorted(tuple(sorted(np.asarray(g).tolist())) for g in i.members)
        elif k in ("one_element_hole", "tiny_island"):
            out[k] = sorted(float(f"{v:.4g}") for v in i.value)                # an area in a projection centred nearby
        else:
            on = np.abs(i.value - 0.5) < 1e-5 if k == "area_change" else np.zeros(i.count, bool)    # on the limit: up to rounding
            out[k] = sorted(i.index[~on].tolist())
    return out


def check(s):
    """Everything kept up to date equals what a fresh look at the whole mesh gives."""
    m = s.mesh
    f = Mesh(m.xy, m.tri, dict(m.node_attrs), dict(m.elem_attrs), m.boundaries, m.fixed, None, m.geographic, None, m.title, m.constraints)
    whole = find_issues(f, s.thresholds)
    a, b = entries(s.report, m), entries(whole, f)
    assert a == b, {k: (len(a.get(k, [])), len(b[k])) for k in b if a.get(k) != b[k]}
    if s.report.issues["one_element_hole"].count and getattr(s.report.issues["one_element_hole"], "loops", None):
        assert sorted(sorted(np.asarray(l).tolist()) for l in s.report.issues["one_element_hole"].loops) == \
            sorted(sorted(l.tolist()) for l in whole.issues["one_element_hole"].loops)
    assert np.array_equal(m.valence, f.valence) and np.array_equal(m.boundary_nodes, f.boundary_nodes) and np.array_equal(m.used_nodes, f.used_nodes)
    assert np.allclose(s.merc, s.view.to_merc(m.xy), atol=1e-13)
    assert np.array_equal(np.sort(np.concatenate(s.chunk_elems)), np.arange(m.n_elems))
    for c, e in enumerate(s.chunk_elems):
        assert (s.chunk_of[e] == c).all() and (np.diff(e) > 0).all()
        if len(e):
            assert np.allclose(s.chunk_box[c], s._box(e), atol=0)
    for name, v in s.fields.items():
        if name != "issues":
            assert np.allclose(v, s._field_values(m, name), rtol=2e-3 if name == "size" else 2e-4, atol=2e-4, equal_nan=True), name
    assert np.array_equal(s.field("issues"), s.issue_codes())
    q = s.quick_summary()
    t = s.field("quality").astype(float)
    assert q["q_mean"] == pytest.approx(np.nanmean(t)) and q["q_min"] == pytest.approx(np.nanmin(t)) and q["pct_below_03"] == pytest.approx(100 * np.nanmean(t < 0.3))
    assert sum(q["dist"]["size"]["counts"]) == m.n_elems and q["elements"] == m.n_elems and q["max_valence"] == m.valence[~m.boundary_nodes].max()


def box_at(s, x, y, r=0.004):
    a, b = s.view.to_merc(np.array([[x - r, y - r], [x + r, y + r]]))
    return [float(min(a[0], b[0])), float(min(a[1], b[1])), float(max(a[0], b[0])), float(max(a[1], b[1]))]


def random_edit(s, rng, kind):
    m = s.mesh
    e = int(rng.integers(m.n_elems))
    c = s.merc[m.tri[e]].mean(axis=0)
    ll = m.xy[m.tri[e]].mean(axis=0)
    if kind == "insert":
        return s.node_insert({"x": float(c[0]), "y": float(c[1]), "r": 1e-12})
    if kind == "delete":
        return s.delete({"elements": m.ring_elements([m.tri[e][0]], 1).tolist()[: int(rng.integers(1, 7))]})
    if kind == "move":
        v = int(m.tri[e][0])
        return s.move_node({"node": v, "x": float(c[0]), "y": float(c[1]), "allow_boundary": bool(rng.integers(2)), "auto_flip": bool(rng.integers(2))})
    if kind == "flip":
        a, b = m.tri[e][:2]
        return s.flip({"a": int(a), "b": int(b)})
    if kind == "climb":
        return s.run({"mode": "climb", "region": {"type": "bbox", "coords": box_at(s, *ll, 0.006)}, "rings": 1})
    if kind == "thin":
        return s.run({"op": "collapse_small", "params": {}, "region": {"type": "bbox", "coords": box_at(s, *ll, 0.012)}, "rings": 1})
    raise KeyError(kind)


@pytest.mark.parametrize("seed", range(6))
def test_any_run_of_edits_equals_the_whole_mesh_check_and_undoes_exactly(seed):
    s = state()
    s.undo_changes = 200
    m0 = W.own_copy(s.mesh)
    r0 = entries(s.report, m0)
    rng = np.random.default_rng(seed)
    n = 0
    for k in range(25):
        r = random_edit(s, rng, rng.choice(["insert", "delete", "move", "flip", "climb"]))
        assert r["ok"], r
        if r.get("changed"):
            n += 1
            assert {c for c in np.unique(s.chunk_of[s._last_E])} <= set(r["dirty"])
            check(s)
    assert n > 12 and len(s.undo) == n and all(isinstance(u[0], W.Change) for u in s.undo)
    end = W.own_copy(s.mesh)
    for _ in range(n):
        assert s.undo_redo("undo")["ok"]
    same(s.mesh, m0)
    assert entries(s.report, m0) == r0
    check(s)
    for _ in range(n):
        assert s.undo_redo("redo")["ok"]
    same(s.mesh, end)
    check(s)


@pytest.mark.parametrize("kind", ["insert", "delete", "move", "flip", "climb"])
def test_the_same_mesh_as_the_whole_mesh_way(kind):
    for seed in range(4):
        m = full(45)
        hang = np.flatnonzero((m.neighbors >= 0).sum(axis=1) <= 1)              # the corners of the test mesh
        m = O.delete_elements(m, hang)[0]
        a, b = state(True, mesh=m), state(False, mesh=m)
        ra, rb = (random_edit(s, np.random.default_rng(seed), kind) for s in (a, b))
        assert ra["ok"] and ra["changed"] == rb["changed"], (ra, rb)
        ta, tb = np.array(triangles(a.mesh)), np.array(triangles(b.mesh))
        assert ta.shape == tb.shape and np.abs(ta - tb).max() < 1e-9
        assert a.report.counts() == b.report.counts()
        if ra["changed"]:
            strip = lambda t: t.split(" in ")[0].split(" (")[0].split(";")[0]
            assert strip(ra["message"]) == strip(rb["message"]) and ra["issue_changes"] == rb["issue_changes"]
            if ra.get("review"):
                assert {k: ra["review"][k] for k in ("gone", "added", "bnd_changed", "min_ring", "fix_touched")} == \
                    {k: rb["review"][k] for k in ("gone", "added", "bnd_changed", "min_ring", "fix_touched")}


def cut(s, x):
    """The elements crossing a north-south line."""
    P = s.mesh.xy[s.mesh.tri][:, :, 0]
    return np.flatnonzero((P.min(axis=1) < x) & (P.max(axis=1) > x))


def test_cutting_the_mesh_in_two_is_noticed():
    s = state(n=30)
    E = cut(s, -74.9601)
    E = E[np.argsort(s.mesh.xy[s.mesh.tri[E]].mean(axis=1)[:, 1])]
    s.delete({"elements": E[:-8].tolist(), "remove_dangling": False})
    assert s.report.issues["disconnected"].count == 0
    check(s)
    r = s.delete({"elements": cut(s, -74.9601).tolist(), "remove_dangling": False})
    assert r["changed"] and s.report.issues["disconnected"].count == 1
    check(s)
    g = s.report.issues["disconnected"].members[0]
    r = s.delete({"elements": g[:3].tolist(), "remove_dangling": False})        # eat into the smaller part
    assert r["changed"]
    check(s)
    s.undo_redo("undo"), s.undo_redo("undo")
    assert s.report.issues["disconnected"].count == 0
    check(s)


def test_a_small_cut_off_part_can_be_deleted_whole():
    s = state()
    e = s.element_at(*s.view.to_merc(np.array([[-74.95, 38.07]]))[0])
    inner = s.mesh.ring_elements(s.mesh.tri[e], 1)
    ring = np.setdiff1d(s.mesh.ring_elements(np.unique(s.mesh.tri[inner]), 1), inner)
    s.delete({"elements": ring.tolist(), "remove_dangling": False})
    check(s)
    g = s.report.issues["disconnected"].members
    assert len(g) == 1 and len(g[0]) == len(inner)
    r = s.delete({"elements": g[0].tolist()})
    assert r["ok"] and r["changed"] == len(inner) and s.report.issues["disconnected"].count == 0
    check(s)


def test_loose_nodes_new_elements_and_holes():
    s = state()
    r = s.delete({"elements": [s.element_at(*s.view.to_merc(np.array([[-74.95, 38.07]]))[0])], "remove_dangling": False})
    check(s)
    assert s.report.issues["one_element_hole"].count == 1
    hole = [int(v) for v in s.report.issues["one_element_hole"].loops[0]]
    r = s.add_element({"nodes": hole})
    assert r["changed"] == 1 and s.report.issues["one_element_hole"].count == 0, r
    check(s)
    c = s.view.to_merc(np.array([[s.mesh.xy[:, 0].max() + 0.001, 38.05]]))[0]
    v = s.add_node({"x": float(c[0]), "y": float(c[1])})["node"]["node"]
    be = s.mesh.edges[s.mesh.edge_count == 1]
    d = np.hypot(*(s.mesh.xy[be].mean(axis=1) - s.mesh.xy[v]).T)
    a, b = be[np.argmin(d)]
    r = s.add_element({"nodes": [v, int(a), int(b)]})
    assert r["changed"] == 1 and f"nodes" in r["message"] and str(v + 1) in r["message"], r
    check(s)
    s.undo_redo("undo"), s.undo_redo("undo"), s.undo_redo("undo"), s.undo_redo("undo")
    check(s)


def test_undo_goes_through_whole_mesh_steps_and_renames():
    s = state()
    m0 = W.own_copy(s.mesh)
    rng = np.random.default_rng(3)
    random_edit(s, rng, "insert")
    s.set_title({"title": "renamed"})
    random_edit(s, rng, "climb")
    s.renumber()
    s._hook()
    random_edit(s, rng, "delete")
    random_edit(s, rng, "insert")
    check(s)
    end = W.own_copy(s.mesh)
    k = len(s.undo)
    for _ in range(k):
        s.undo_redo("undo")
        check(s)
    same(s.mesh, m0)
    for _ in range(k):
        s.undo_redo("redo")
        check(s)
    same(s.mesh, end)
    assert s.mesh.title == "renamed"


def test_undo_keeps_rows_not_meshes():
    s = state(n=60)
    s.undo_changes = 50
    rng = np.random.default_rng(1)
    for _ in range(60):
        random_edit(s, rng, "insert")
    assert len(s.undo) == 50
    whole = s.mesh.xy.nbytes + s.mesh.tri.nbytes
    assert sum(u[0].nbytes for u in s.undo) < whole


def test_the_walkthrough_step_on_a_large_mesh():
    """What the page does for each problem: the list, the patch before, the improvement, the patch after, the list again."""
    rng = np.random.default_rng(0)
    m = full(45)
    free = np.flatnonzero(~m.locked_nodes())
    v = rng.choice(free, 12, replace=False)
    m.xy[v] += rng.uniform(-0.0016, 0.0016, (12, 2))
    a, b = state(True, mesh=m, depth_check=False), state(False, mesh=m, depth_check=False)
    for _ in range(4):
        la, lb = a.issue_clusters({}), b.issue_clusters({})
        assert la["total"] == lb["total"] and [c["counts"] for c in la["clusters"]] == [c["counts"] for c in lb["clusters"]]
        assert a.cluster_triangles({"k": 0})["ok"]
        box = la["clusters"][0]["box"]
        pa, pb = a.patch({"box": box, "rings": 3}), b.patch({"box": box, "rings": 3})
        assert sorted(pa["tris"]) == sorted(pb["tris"]) and len(pa["bedges"]) == len(pb["bedges"]) and sorted(pa["ring"]) == sorted(pb["ring"])
        ra, rb = (s.run({"mode": "climb", "region": {"type": "bbox", "coords": box}, "rings": 2}) for s in (a, b))
        assert ra["ok"] and ra["changed"] == rb["changed"]
        assert a.report.counts() == b.report.counts()
        check(a)


def test_a_stopped_edit_leaves_the_mesh_alone(monkeypatch):
    from oceanmeshstudio.gui import server as SV
    s = state()
    m0, v0 = W.own_copy(s.mesh), s.version

    def stop(*a, **k):
        raise RuntimeError("stopped")
    monkeypatch.setattr(SV, "improve", stop)
    with pytest.raises(RuntimeError):
        random_edit(s, np.random.default_rng(0), "climb")
    same(s.mesh, m0)
    assert s.version == v0 and not s.undo
    check(s)


def labels(m):
    """Every edge of the boundary strings by position, with its kind and type; weirs by their pairs."""
    out = []
    for b in m.boundaries:
        for s in ([b.nodes] if b.back is None else [b.nodes, b.back]):
            P = np.round(m.xy[s], 9)
            out += [(b.kind, b.ibtype) + tuple(sorted((tuple(p), tuple(q)))) for p, q in zip(P[:-1].tolist(), P[1:].tolist())]
    return sorted(out, key=str)


def strings_ok(m):
    """The strings cover the mesh's edge exactly, once."""
    be = sorted(tuple(sorted(e)) for e in m.boundary_edges.tolist())
    got = sorted(tuple(sorted(e)) for b in m.boundaries for e in zip(b.nodes[:-1].tolist(), b.nodes[1:].tolist()))
    assert got == be


def area_of(m):
    return float(np.abs(O._area2(m.xy, m.tri)).sum())


def labelled():
    """A bay with two islands and strings on all of its edge: open where deep, land round the rest."""
    from oceanmeshstudio.boundary import make_bc
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(4000, seed=4, defects=False)
    m.node_attrs["two"] = np.c_[m.xy[:, 0], 2 * m.xy[:, 1]]
    m.elem_attrs["id"] = np.arange(m.n_elems)
    e = m.edges[(m.edge_count == 2) & ~m.boundary_nodes[m.edges].any(axis=1)]
    m = Mesh(m.xy, m.tri, m.node_attrs, m.elem_attrs, geographic=True, constraints=e[::301])
    out, counts = make_bc(m, depth=10.0)
    assert counts["open"] and counts["island"]
    return out


@pytest.mark.parametrize("where, mode", [((-75.86, 38.25), "remesh"), ((-75.86, 38.25), "both"), ("island", "both"), ("island", "remesh"), ("edge", "both"), ("edge", "fill")])
def test_a_patch_equals_the_whole_mesh_way(where, mode):
    m = labelled()
    if where == "island":
        x, y = m.xy[[b for b in m.boundaries if b.ibtype == 21][0].nodes].mean(axis=0)
    elif where == "edge":
        x, y = m.xy[:, 0].max(), 38.5
    else:
        x, y = where
    a, b = state(True, mesh=m, depth_check=False), state(False, mesh=m, depth_check=False)
    m0 = W.own_copy(a.mesh)
    q = box_at(a, x, y, 0.0613)
    reg = {"type": "polygon", "coords": [[q[0], q[1]], [q[2], q[1]], [q[2], q[3]], [q[0], q[3]]]}
    req = {"region": reg, "mode": mode, "size": "neighbours"}
    pa, pb = a.patch_area(req), b.patch_area(req)
    assert pa["ok"] and pb["ok"], (pa["message"], pb["message"])
    assert sorted(pa["removed"]) == sorted(pb["removed"]) and pa["n_removed"] == pb["n_removed"]
    assert abs(pa["added"] - pb["added"]) <= 0.25 * pb["added"] and pa["q_after"][0] > 0.1      # the same up to the rounding of the projection
    same(a.mesh, m0)                                                            # a preview changes nothing
    ra, rb = a.patch_area({"accept": True}), b.patch_area({"accept": True})
    assert ra["ok"] and rb["ok"] and isinstance(a.undo[-1][0], W.Change)
    assert len(ra["dirty"]) < len(rb["dirty"])
    check(a)
    M = a.mesh
    assert M.used_nodes.all() and (O._area2(M.xy, M.tri) > 0).all() and M.constraint_edges_present().all()
    assert area_of(M) == pytest.approx(area_of(b.mesh), rel=1e-3)
    strings_ok(M), strings_ok(b.mesh)
    far = lambda L: [r for r in L if all(abs(p[0] - x) > 0.09 or abs(p[1] - y) > 0.09 for p in r[2:])]
    assert far(labels(M)) == far(labels(b.mesh)) == far(labels(m0))
    count = lambda s: sorted((q.kind, q.ibtype) for q in s.mesh.boundaries)
    assert count(a) == count(b)
    if not isinstance(where, str):                                              # attributes with several values too, at the nodes' own places
        assert np.allclose(M.node_attrs["two"], np.c_[M.xy[:, 0], 2 * M.xy[:, 1]], atol=1e-6)
    if mode == "remesh":
        assert labels(M) == labels(m0)                                          # the edge did not move, nor its labels
    end = W.own_copy(M)
    end.boundaries = list(M.boundaries)
    a.undo_redo("undo")
    same(a.mesh, m0)
    check(a)
    a.undo_redo("redo")
    same(a.mesh, end)
    check(a)
    assert not a.patch_area({"accept": True})["ok"]


def test_a_patch_leaves_weirs_and_rivers_alone_and_a_stale_preview_is_refused():
    from oceanmeshstudio.mesh import BoundaryString
    m = labelled()
    land = [b for b in m.boundaries if b.kind == "land" and b.ibtype == 20][0]
    k = len(land.nodes) // 2
    m.boundaries = [b for b in m.boundaries if b is not land] + [BoundaryString("land", land.nodes[:k + 1], 20),
                    BoundaryString("land", land.nodes[k:k + 6], 22, flow={"q": 100.0}), BoundaryString("land", land.nodes[k + 5:], 20)]
    s = state(True, mesh=m, depth_check=False)
    before = labels(s.mesh)
    q = box_at(s, -75.86, 38.25, 0.06)
    reg = {"type": "polygon", "coords": [[q[0], q[1]], [q[2], q[1]], [q[2], q[3]], [q[0], q[3]]]}
    assert s.patch_area({"region": reg, "mode": "remesh", "size": "neighbours"})["ok"]
    random_edit(s, np.random.default_rng(0), "insert")
    assert not s.patch_area({"accept": True})["ok"]                             # the mesh changed since
    assert s.mesh_op({"op": "remesh", "region": reg})["ok"]
    assert labels(s.mesh) == before
    assert [b.flow for b in s.mesh.boundaries if b.ibtype == 22] == [{"q": 100.0}]
    check(s)
    s._bc_cache()                                                               # boundary loops are read again after an edit
    s.undo_redo("undo")
    assert sum(len(l[0]) for l in s._bc_cache()["loops"]) == len(s.mesh.boundary_edges)


def test_a_patch_on_the_edge_beside_a_weir_keeps_the_weir():
    from oceanmeshstudio.boundary import make_bc
    from oceanmeshstudio.edgefx import build_size
    from oceanmeshstudio.meshgen import generate
    from test_weirs import STRAIGHT, domain
    D = domain([STRAIGHT], 30)
    m, _ = make_bc(generate(D, build_size(D), itmax=30), method="domain", domain=D)
    pairs = lambda q: [sorted((tuple(np.round(q.xy[a], 9)), tuple(np.round(q.xy[b], 9))) for a, b in zip(w.nodes, w.back)) for w in q.boundaries if w.back is not None]
    a, b = state(True, mesh=m, depth_check=False), state(False, mesh=m, depth_check=False)
    w = [q for q in m.boundaries if q.back is not None][0]
    lo, hi = m.xy.min(axis=0), m.xy.max(axis=0)
    h = float(np.sqrt(np.median(np.abs(O._area2(m.xy, m.tri)))))
    for x, y, mode in ((hi[0], 0.5 * (lo[1] + hi[1]), "both"), (*m.xy[w.nodes[0]], "remesh")):
        q = box_at(a, x, y, 4 * h)
        reg = {"type": "polygon", "coords": [[q[0], q[1]], [q[2], q[1]], [q[2], q[3]], [q[0], q[3]]]}
        for s in (a, b):
            r = s.patch_area({"region": reg, "mode": mode, "size": "neighbours"})
            assert r["ok"], r["message"]
            assert s.patch_area({"accept": True})["ok"]
            assert pairs(s.mesh) == pairs(m)
            assert sorted((v.kind, v.ibtype) for v in s.mesh.boundaries) == sorted((v.kind, v.ibtype) for v in m.boundaries)
        assert isinstance(a.undo[-1][0], W.Change)
        check(a)
