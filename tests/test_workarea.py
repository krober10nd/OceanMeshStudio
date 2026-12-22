"""Working on part of a large mesh: taking an area, putting it back exactly, undo across areas (change
improve-boundaries-..., part J)."""
import numpy as np
import pytest

from oceanmeshstudio import boundary as BC
from oceanmeshstudio import operators as O
from oceanmeshstudio import workarea as W
from oceanmeshstudio.mesh import WORK_ATTR, Mesh
from oceanmeshstudio.pipeline import apply_on_region
from test_boundary_delete import plate


def full(n=25):
    m = plate(n, holes=((5, 5), (5, 16), (16, 5), (14, 15)))
    rng = np.random.default_rng(2)
    m.node_attrs["depth"] = rng.uniform(1, 9, m.n_nodes)
    m.node_attrs["two"] = rng.uniform(0, 1, (m.n_nodes, 2))
    m.elem_attrs["id"] = np.arange(m.n_elems)
    e = m.edges[(m.edge_count == 2) & ~m.boundary_nodes[m.edges].any(axis=1)]
    return W.own_copy(Mesh(m.xy, m.tri, m.node_attrs, m.elem_attrs, m.boundaries, geographic=True, constraints=e[::97]))


def touching(m):
    return lambda nodes: np.flatnonzero(np.isin(m.tri, nodes).any(axis=1))


def around(m, x, y, r=0.018):
    c = m.centroids()
    return np.flatnonzero(np.hypot(c[:, 0] - x, c[:, 1] - y) < r)


def same(a, b):
    assert np.array_equal(a.xy, b.xy) and np.array_equal(a.tri, b.tri) and np.array_equal(a.fixed, b.fixed) and np.array_equal(a.constraints, b.constraints)
    assert all(np.array_equal(a.node_attrs[k], b.node_attrs[k]) for k in b.node_attrs) and set(a.node_attrs) == set(b.node_attrs)
    assert all(np.array_equal(a.elem_attrs[k], b.elem_attrs[k]) for k in b.elem_attrs)
    assert [(q.kind, q.ibtype, q.nodes.tolist()) for q in a.boundaries] == [(q.kind, q.ibtype, q.nodes.tolist()) for q in b.boundaries]


def triangles(m, sel=None):
    """The elements by the positions of their corners, sorted: a mesh whatever its numbering."""
    T = m.xy[m.tri if sel is None else m.tri[sel]]
    return sorted(tuple(sorted(map(tuple, t))) for t in T.tolist())


def whole(m):
    """Still one sound mesh: no gap or overlap (area), no repeated or loose node, no element turned over."""
    assert (O._area2(m.xy, m.tri) > 0).all() and m.used_nodes.all() and m.edge_count.max() == 2
    assert len(np.unique(m.xy, axis=0)) == m.n_nodes
    be = {tuple(sorted(q)) for q in m.edges[m.edge_count == 1].tolist()}
    for b in m.boundaries:
        assert all(tuple(sorted(q)) in be for q in zip(b.nodes[:-1].tolist(), b.nodes[1:].tolist())), BC.string_type(b)
    assert m.constraint_edges_present().all()


def edit(name, a, rng):
    """One kind of edit of a work area."""
    free = np.flatnonzero(~a.frozen)
    if name == "nothing":
        return a
    if name == "add":
        for e in rng.choice(free, 6, replace=False):
            a, p = O.insert_node(a, a.xy[a.tri[e]].mean(axis=0), int(e))
            assert p["ok"]
        return a
    if name == "delete":
        return O.delete_elements(a, rng.choice(free, 5, replace=False), remove_dangling=True)[0]
    if name == "move":
        v = np.setdiff1d(np.flatnonzero(~a.boundary_nodes), np.unique(a.tri[a.frozen]))
        return O.move_nodes(a, v[:4], a.xy[v[:4]] + 4e-4)[0]
    if name == "smooth":
        return apply_on_region(a, "hill_climb_smooth", ~a.frozen, {})[0]
    if name == "remove nodes":                                   # thin out: fewer nodes than before
        P = a.planar()
        for _ in range(8):
            ed = P.edges[(P.edge_count == 2)]
            lock = P.locked_nodes if hasattr(P, "locked_nodes") else P.boundary_nodes
            ok = np.flatnonzero(~P.boundary_nodes[ed].any(axis=1) & ~P.fixed[ed].any(axis=1) & ~np.isin(ed, P.tri[P.frozen]).any(axis=1))
            for k in rng.permutation(ok)[:30]:
                u, v = ed[k]
                t = np.where(P.tri == v, u, P.tri)
                t = t[(t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 2] != t[:, 0])]
                src = np.flatnonzero(~np.isin(P.tri, v).any(axis=1) | ~np.isin(P.tri, u).any(axis=1))
                if O._quality(P.xy, t).min() > 0.2 and (O._area2(P.xy, t) > 0).all() and len(t) == P.n_elems - 2:
                    P = P.derive(P.xy, t, np.arange(P.n_nodes), src).compact()
                    break
        return P.native(a)
    raise KeyError(name)


KINDS = ["nothing", "add", "delete", "move", "smooth", "remove nodes"]


@pytest.mark.parametrize("name", KINDS)
@pytest.mark.parametrize("at", [(-74.95, 38.05), (-74.975, 38.0), (-74.9, 38.1)])
def test_put_back_and_undo_are_exact(name, at):
    m0 = full()
    m = W.own_copy(m0)
    A = W.take(m, around(m, *at), touching(m))
    outside = np.setdiff1d(np.arange(m.n_elems), A.elems)
    now = edit(name, A.mesh, np.random.default_rng(1))
    assert A.lock(now) is None and not A.new_edge(now)
    new, back = W.apply(m, W.put_back(m, A, now))
    if name == "nothing":
        same(new, m0)
        assert back.nbytes == 0
    else:
        assert triangles(new) == sorted(triangles(m0, outside) + triangles(now))
        if name != "delete":                                      # deleting elements at random may leave pinched boundaries
            whole(new)
    if name in ("add", "delete", "remove nodes"):
        assert new.n_nodes - m0.n_nodes == now.n_nodes - A.mesh.n_nodes and new.n_elems - m0.n_elems == now.n_elems - A.mesh.n_elems
    # attributes went with their nodes and elements
    key = {tuple(p): i for i, p in enumerate(m0.xy.tolist())}
    for i, p in enumerate(new.xy.tolist()):
        j = key.get(tuple(p))
        if j is not None and name not in ("smooth", "move"):
            assert new.node_attrs["depth"][i] == m0.node_attrs["depth"][j] and (new.node_attrs["two"][i] == m0.node_attrs["two"][j]).all()
    # numbers: kept nodes keep theirs, but for the last ones where the mesh got smaller
    moved = (new.xy[:min(new.n_nodes, m0.n_nodes)] != m0.xy[:min(new.n_nodes, m0.n_nodes)]).any(axis=1)
    assert moved.sum() <= max(A.mesh.n_nodes - len(A.held_nodes), 0)
    old, _ = W.apply(new, back)
    same(old, m0)


def test_boundary_gains_a_node_in_the_right_string():
    m0 = full()
    m = W.own_copy(m0)
    i = next(k for k, b in enumerate(m.boundaries) if BC.string_type(b) == "island")
    b = m.boundaries[i]
    p = m.xy[b.nodes[2:4]].mean(axis=0)
    A = W.take(m, around(m, *p, 0.008), touching(m))
    now, info = O.insert_node(A.mesh, p)
    assert info["kind"] == "mesh edge" and A.lock(now) is None
    new, back = W.apply(m, W.put_back(m, A, now))
    assert new.boundaries[i].nodes.tolist() == [*b.nodes[:3], m0.n_nodes, *b.nodes[3:]] and new.boundaries[i].ibtype == b.ibtype
    whole(new)
    same(W.apply(new, back)[0], m0)


def test_three_neighbouring_areas_and_undo_through_them():
    m0 = full()
    m, rng, log = W.own_copy(m0), np.random.default_rng(5), []
    for x, name in ((-74.965, "add"), (-74.95, "remove nodes"), (-74.935, "smooth"), (-74.95, "add")):
        A = W.take(m, around(m, x, 38.05), touching(m))
        now = edit(name, A.mesh, rng)
        assert A.lock(now) is None
        m, back = W.apply(m, W.put_back(m, A, now))
        log.append(back)
        whole(m)
    assert np.isclose(O._area2(m.xy, m.tri).sum(), O._area2(m0.xy, m0.tri).sum(), rtol=1e-9)
    while log:
        m, _ = W.apply(m, log.pop())
    same(m, m0)


def test_locked_rings_are_guarded():
    m = full()
    A = W.take(m, around(m, -74.95, 38.05), touching(m))
    a = A.mesh
    e = int(np.flatnonzero(a.frozen)[0])
    assert "locked elements" in A.lock(O.delete_elements(a, [e])[0])
    v = int(A.held_nodes[0])
    xy = a.xy.copy()
    xy[np.flatnonzero(a.node_attrs["_work"] == v + 1)] += 1e-4
    assert "locked elements" in A.lock(a.with_positions(xy))
    assert O.move_nodes(a, [int(a.tri[e, 0])], a.xy[[a.tri[e, 0]]] + 1e-4, allow_boundary=True)[1]["moved"] == 0
    assert W.take(m, [], touching(m)) is None


def test_an_element_that_gets_the_numbers_of_an_old_one_goes_the_right_way_round():
    """New nodes take the numbers of removed ones: a new element may then have the three numbers of an old one in the other order."""
    m = W.own_copy(full())
    near = touching(m)
    area = W.take(m, around(m, *m.xy.mean(axis=0)), near)
    a = area.mesh
    e = a.edges[~a.fixed[a.edges].any(axis=1) & ~a.boundary_nodes[a.edges].any(axis=1)][0]     # two neighbours, both free
    swap = np.arange(a.n_nodes)
    swap[e] = e[::-1]
    attrs = {k: v[swap].copy() for k, v in a.node_attrs.items()}
    attrs[WORK_ATTR][e] = 0                                          # both made anew, in the other order
    now = Mesh(a.xy[swap], swap[a.tri], attrs, a.elem_attrs, a.boundaries, a.fixed, a.frozen, a.geographic, a.projection, a.title)
    assert area.lock(now) is None and (now.signed_area() > 0).all()
    new, _ = W.apply(m, W.put_back(m, area, now, near))
    assert (new.signed_area() > 0).all()
    assert triangles(new) == triangles(full())
