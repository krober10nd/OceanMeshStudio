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
            out[k] = sorted(i.index.tolist())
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
            assert np.allclose(v, s._field_values(m, name), rtol=2e-4, atol=2e-4, equal_nan=True), name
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
