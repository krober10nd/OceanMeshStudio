"""The Add node tool: nodes joined to the mesh inside elements, on edges and on labelled boundaries; and bilinear as the
default way to put elevation on nodes (change improve-boundaries-..., part G)."""
import inspect

import numpy as np
import pytest

from oceanmeshstudio import boundary as BC
from oceanmeshstudio import geodata as G
from oceanmeshstudio import operators as O
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.mesh import BoundaryString, Mesh
from test_boundary_delete import plate


def areas(m):
    a = O._area2(m.xy, m.tri)
    return a


def check(new, old, nodes=1, elems=2):
    assert new.n_nodes == old.n_nodes + nodes and new.n_elems == old.n_elems + elems
    a = areas(new)
    assert (a > 0).all() and np.isclose(a.sum(), areas(old).sum(), rtol=1e-9)
    assert new.used_nodes.all() and new.edge_count.max() == 2


def centre(m, e=0):
    return m.xy[m.tri[e]].mean(axis=0)


@pytest.mark.parametrize("flip", [False, True])
def test_inside(flip):
    m = plate()
    m.node_attrs["depth"] = m.xy[:, 0] * 10
    m.node_attrs["two"] = np.c_[m.xy[:, 1], m.xy[:, 0]]
    p = centre(m, 40) + [2e-4, -1e-4]
    new, info = O.insert_node(m, p, flip=flip)
    assert info["ok"] and info["kind"] == "inside"
    check(new, m)
    assert np.allclose(new.xy[-1], p) and np.isclose(new.depth[-1], 10 * p[0]) and np.allclose(new.node_attrs["two"][-1], p[::-1])
    assert (info["flips"] > 0) == flip
    if flip:
        q0 = O.insert_node(m, p, flip=False)[1]["quality"].min()
        assert info["quality"].min() > q0
    assert m.n_nodes == plate().n_nodes and len(m.boundaries) == len(new.boundaries)       # the original is untouched


def test_on_an_inner_edge_and_snapping():
    m = plate()
    e = int(np.flatnonzero((m.edge_count == 2) & ~m.boundary_nodes[m.edges].any(axis=1))[0])
    a, b = m.edges[e]
    mid = m.xy[[a, b]].mean(axis=0)
    new, info = O.insert_node(m, mid + [1e-6, 0], flip=False)
    assert info["kind"] == "edge" and len(info["rows"]) == 4
    check(new, m)
    A, B, V = new.xy[a], new.xy[b], new.xy[-1]
    assert abs((B - A)[0] * (V - A)[1] - (B - A)[1] * (V - A)[0]) < 1e-12                  # exactly on the edge
    same, no = O.insert_node(m, m.xy[a] + 1e-7)
    assert same is m and "already" in no["reason"]


def test_island_and_open_boundary_gain_the_node():
    m = plate()
    for kind in ("island", "open", "river"):
        i = next(k for k, b in enumerate(m.boundaries) if BC.string_type(b) == kind)
        s = m.boundaries[i]
        a, b = s.nodes[1], s.nodes[2]
        new, info = O.insert_node(m, m.xy[[a, b]].mean(axis=0))
        assert info["ok"] and info["kind"] == "mesh edge", info
        check(new, m, elems=1)
        n = new.boundaries[i]
        assert n.nodes.tolist() == [*s.nodes[:2], m.n_nodes, *s.nodes[2:]] and n.ibtype == s.ibtype and BC.string_type(n) == kind
        assert all(np.array_equal(x.nodes, y.nodes) for k, (x, y) in enumerate(zip(new.boundaries, m.boundaries)) if k != i)
        be = {tuple(sorted(q)) for q in new.edges[new.edge_count == 1].tolist()}
        assert all(tuple(sorted(q)) in be for q in zip(n.nodes[:-1].tolist(), n.nodes[1:].tolist()))


def test_island_without_its_closing_side_and_columns():
    m = plate()
    i = next(k for k, b in enumerate(m.boundaries) if BC.string_type(b) == "island")
    s = m.boundaries[i].copy()
    s.nodes = s.nodes[:-1]
    s.extra = [f"{k}.0 1.0" for k in range(len(s.nodes))]
    m.boundaries[i] = s
    new, _ = O.insert_node(m, m.xy[[s.nodes[-1], s.nodes[0]]].mean(axis=0))
    assert new.boundaries[i].nodes.tolist() == [*s.nodes, m.n_nodes] and new.boundaries[i].extra[-1] == "3.5 1"
    new, _ = O.insert_node(m, 0.75 * m.xy[s.nodes[1]] + 0.25 * m.xy[s.nodes[2]])
    assert new.boundaries[i].extra[2] == "1.25 1" and len(new.boundaries[i].extra) == len(new.boundaries[i].nodes)


def test_constraint_line_gains_the_node_and_stays():
    m = plate()
    e = int(np.flatnonzero((m.edge_count == 2) & ~m.boundary_nodes[m.edges].any(axis=1))[0])
    a, b = m.edges[e]
    m = Mesh(m.xy, m.tri, m.node_attrs, {}, m.boundaries, geographic=True, constraints=[[a, b]])
    new, _ = O.insert_node(m, m.xy[[a, b]].mean(axis=0))
    v = m.n_nodes
    assert sorted(map(tuple, new.constraints.tolist())) == sorted([(a, v), (b, v)]) and new.constraint_edges_present().all()
    # beside it: flips nearby leave it alone
    f = m.edge_elems[e][0]
    new, _ = O.insert_node(m, centre(m, f))
    assert new.constraint_edges_present().all() and len(new.constraints) == 1


def test_refusals():
    m = plate()
    assert "outside" in O.insert_node(m, [-75.5, 38.05])[1]["reason"]
    loop = BC.ordered_loops(m)[0][0]
    w = Mesh(m.xy, m.tri, {}, {}, [BoundaryString("land", loop[:3], 24, ["1 1 1"] * 3, loop[5:8])], geographic=True)
    for a, b in (loop[:2], loop[5:7]):
        same, info = O.insert_node(w, w.xy[[a, b]].mean(axis=0))
        assert same is w and "weir" in info["reason"]
    m.frozen[3] = True
    assert "locked" in O.insert_node(m, centre(m, 3))[1]["reason"]


def test_just_outside_goes_on_the_edge():
    m = plate()
    a, b = BC.ordered_loops(m)[0][0][:2]
    mid = m.xy[[a, b]].mean(axis=0)
    out = mid + (mid - [-74.95, 38.05]) * 0.002
    new, info = O.insert_node(m, out, snap_m=50)
    assert info["ok"] and info["kind"] == "mesh edge"
    assert not O.insert_node(m, out, snap_m=1)[1]["ok"]


def test_many_nodes_in_a_planar_mesh():
    g = plate()
    m = Mesh((g.xy - [-75, 38]) * 1e5, g.tri, {"depth": g.depth}, {}, [b.copy() for b in g.boundaries], geographic=False)
    rng, n0, total = np.random.default_rng(1), m.n_nodes, areas(m).sum()
    added = 0
    for _ in range(150):
        m, info = O.insert_node(m, rng.uniform(0, 1e4, 2))
        added += info["ok"]
    assert added > 90 and m.n_nodes == n0 + added and (areas(m) > 0).all() and np.isclose(areas(m).sum(), total)
    be = {tuple(sorted(q)) for q in m.edges[m.edge_count == 1].tolist()}
    n = sum(1 for b in m.boundaries for q in zip(b.nodes[:-1].tolist(), b.nodes[1:].tolist()) if tuple(sorted(q)) in be)
    assert n == sum(len(b.nodes) - 1 for b in m.boundaries) == len(be)


def test_state_preview_is_the_result_and_undo(tmp_path):
    st = State(plate(), tmp_path / "a.14")
    m0 = st.mesh
    x, y = st.view.to_merc(centre(m0, 30)[None])[0]
    for flip in (True, False):
        req = {"x": x, "y": y, "r": 1e-7, "flip": flip}
        p = st.node_plan(req)
        assert p["ok"] and p["kind"] == "inside" and st.mesh.n_nodes == m0.n_nodes
        r = st.node_insert(req)
        assert r["changed"] == 1 and st.mesh.n_nodes == m0.n_nodes + 1 and st.merc.shape[0] == st.mesh.n_nodes
        new = st.merc[st.mesh.tri].reshape(-1, 6)
        for t in p["tris"]:
            assert np.abs(new - t).max(axis=1).min() < 1e-9                                 # every element previewed is there
        full = State(st.mesh.copy(), None).report.counts()
        assert {k: v for k, v in st.report.counts().items() if v} == {k: v for k, v in full.items() if v}
        assert sum(len(c) for c in st.chunk_elems) == st.mesh.n_elems
        st.undo_redo("undo")
        assert st.mesh.n_nodes == m0.n_nodes
    r = st.node_insert({"x": 0.1, "y": 0.1})
    assert r["changed"] == 0 and "outside the mesh" in r["message"] and not st.undo


def _dem(cells=100, z=lambda lon, lat: 10 * lon):
    lon = -75.01 + (np.arange(cells) + 0.5) * 0.12 / cells
    lat = 38.11 - (np.arange(cells) + 0.5) * 0.12 / cells
    Z = z(*np.meshgrid(lon, lat))
    return G.RasterLayer("dem", "", CRS.geographic(), cells, cells, -75.01, 38.11, 0.12 / cells, -0.12 / cells, lambda r0, r1, c0, c1, s: Z[r0:r1:s, c0:c1:s])


def test_bilinear_is_the_default_everywhere(tmp_path):
    for fn in (G.grid_data, G.interp_depth):
        assert inspect.signature(fn).parameters["method"].default == "linear"
    st = State(plate(), tmp_path / "a.14")
    i = st._register_layer(_dem())["id"]
    r = st.interp({"layer": i})
    st.note_history("/api/interp", {"layer": i}, r)
    assert "by bilinear" in r["message"] and st.mesh_history[-1]["label"].endswith("bilinear")
    r = st.interp({"layer": i, "method": "ca"})
    st.note_history("/api/interp", {"layer": i, "method": "ca"}, r)
    assert "cell averaging" in r["message"] and st.mesh_history[-1]["label"].endswith("cell averaging")


def test_note_for_a_coarse_mesh(tmp_path):
    st = State(plate(), tmp_path / "a.14")                       # elements about 900 m
    fine, coarse = st._register_layer(_dem(400))["id"], st._register_layer(_dem(20))["id"]
    r = st.interp_note({"layer": fine})
    assert r["coarse"] and 600 < r["element_m"] < 1000 and 20 < r["cell_m"] < 30
    assert not st.interp_note({"layer": coarse})["coarse"]
    assert st.interp_note({"layer": "stack", "layers": [coarse, fine]})["coarse"] and not st.interp_note({"layer": 999})["coarse"]
