"""Evening out the connections, and leaving out water too narrow for an element (change use-several-cores, part D)."""
import time

import numpy as np
import pytest

from oceanmeshstudio import geodata as G
from oceanmeshstudio import globe as GL
from oceanmeshstudio import operators as O
from oceanmeshstudio import parallel as par
from oceanmeshstudio import quality as Q
from oceanmeshstudio import regular as RG
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.domain import Domain, Nest, inpoly, ring_edges, without_narrow_water
from oceanmeshstudio.edgefx import SizeOptions, build_size
from oceanmeshstudio.grid import Grid
from oceanmeshstudio.issues import find_issues
from oceanmeshstudio.mesh import TransverseMercator
from oceanmeshstudio.meshgen import generate
from test_parallel import coast

BOX = np.array([[-74, 34.5], [-66, 34.5], [-66, 41.5], [-74, 41.5]])


@pytest.fixture(scope="module")
def made():
    D = Domain([Nest("a", outline=[BOX], shorelines=[coast()], h0=8000.0, size=SizeOptions(dis=0.15, max_el=40e3, g=0.15))])
    S = build_size(D)
    return D, S, generate(D, S, itmax=40, init="lattice")


def six(m):
    return float((m.valence[~m.boundary_nodes] == 6).mean())


def test_most_nodes_get_six_neighbours_and_nothing_gets_worse(made):
    D, S, m = made
    r = O.apply(m, "regularize", rounds=60, ratio=RG.against(m, D, S))
    n = r.mesh
    q0, q1 = Q.element_quality(m), Q.element_quality(n)
    assert six(m) < 0.75 and six(n) > 0.82 and six(n) == pytest.approx(r.info["six_after"])
    assert q1.mean() > q0.mean() + 0.01 and np.percentile(q1, 1) > np.percentile(q0, 1) + 0.03 and q1.min() >= q0.min() - 1e-9
    assert abs(n.n_nodes / m.n_nodes - 1) < 0.03                                    # as many as before
    a, b = m.xy[m.boundary_nodes], n.xy[n.boundary_nodes]                           # the edge of the mesh stays
    key = lambda x: x[np.lexsort(np.round(x, 9).T)]
    assert len(a) == len(b) and np.allclose(key(a), key(b), atol=1e-9)
    assert abs(Q.element_area(n).sum() / Q.element_area(m).sum() - 1) < 1e-6 and (n.signed_area() > 0).all()
    c0, c1 = find_issues(m).counts(), find_issues(n).counts()
    for k in ("inverted", "nonmanifold_edge", "pinched_boundary", "dangling", "disconnected", "duplicate_elem", "bridge", "low_valence", "high_valence"):
        assert c1[k] <= c0[k], k
    # sizes follow the size function as well as before
    def off(m):
        P = D.from_lonlat(m.xy)
        h = S(P)[m.edges].mean(axis=1)
        f = np.hypot(*(P[m.edges[:, 0]] - P[m.edges[:, 1]]).T) / h
        return np.std(np.log(f))
    assert off(n) < off(m) + 0.01


def test_the_same_on_any_number_of_cores_and_more_rounds_help(made, monkeypatch):
    monkeypatch.setattr(RG, "GROUP", 3)
    D, S, m = made
    got = []
    for c in (1, 3):
        with par.using(c):
            got.append(O.apply(m, "regularize", rounds=20).mesh)
    assert np.array_equal(got[0].tri, got[1].tri) and np.array_equal(got[0].xy, got[1].xy)
    assert six(m) < six(got[0]) < six(O.apply(m, "regularize", rounds=80).mesh)
    assert O.apply(m, "regularize", rounds=0).changed == 0


def test_what_must_stay_stays(made):
    D, S, m = made
    inner = np.flatnonzero(~m.boundary_nodes)
    m = m.derive(m.xy, m.tri, np.arange(m.n_nodes), np.arange(m.n_elems))
    fixed = inner[::97]
    m.fixed[fixed] = True
    e = m.edges[(m.edge_count == 2) & ~m.boundary_nodes[m.edges].any(axis=1)][::53]
    m.constraints = e.copy()
    m.fixed[e.ravel()] = True
    m.node_attrs["depth"] = 100 + 50 * m.xy[:, 0]
    m.elem_attrs["part"] = (m.xy[m.tri].mean(axis=1)[:, 1] > 38).astype(int)
    n = O.apply(m, "regularize", rounds=40).mesh
    from scipy.spatial import cKDTree
    d, i = cKDTree(n.xy).query(m.xy[fixed])
    assert d.max() < 1e-9 and n.fixed[i].all() and n.fixed.sum() == m.fixed.sum()
    assert len(n.constraints) == len(e) and n.constraint_edges_present().all()
    assert np.abs(n.depth - (100 + 50 * n.xy[:, 0])).max() < 2.0                     # depths go with the places
    assert (n.elem_attrs["part"] == (n.xy[n.tri].mean(axis=1)[:, 1] > 38)).mean() > 0.98


def test_nodes_along_the_edge_are_spaced_evenly(made):
    D, S, m = made
    n, moved = RG.even_edge(m, D, S)
    assert moved > 50 and np.array_equal(n.tri, m.tri) and (n.signed_area() > 0).all()
    q0, q1 = Q.element_quality(m), Q.element_quality(n)
    assert q1[q1 < q0 - 1e-9].min() > 0.6 and q1.min() >= q0.min() - 1e-9            # nothing poor came of it
    e = m.edges[m.edge_count == 1]
    P0, P1 = D.from_lonlat(m.xy), D.from_lonlat(n.xy)
    rel = lambda P: np.hypot(*(P[e[:, 0]] - P[e[:, 1]]).T) / S(P[e].mean(axis=1))
    assert np.std(np.log(rel(P1))) < 0.8 * np.std(np.log(rel(P0)))
    b = np.flatnonzero(m.boundary_nodes & (P1 != P0).any(axis=1))
    assert np.hypot(*(P1[b] - D.project(P1[b])).T).max() < 1.0                      # still on the shoreline and the outline
    assert np.array_equal(m.xy[~m.boundary_nodes], n.xy[~m.boundary_nodes])
    m2, f = RG.finish(m, D, S, 60)
    c = find_issues(m2).counts()
    assert f["six_after"] > 0.8 and f["edge_moved"] >= moved and c["area_change"] <= 2 and c["bridge"] <= find_issues(m).counts()["bridge"]
    m.fixed[:] = True
    try:
        assert RG.even_edge(m, D, S)[1] == 0
    finally:
        m.fixed[:] = False


def test_stop_keeps_what_there_is(made):
    from oceanmeshstudio import cancel
    D, S, m = made
    seen = []
    def say(rd, *a):
        seen.append(rd)
        cancel.request_finish()
    try:
        r = O.apply(m, "regularize", rounds=200, say=say)
    finally:
        cancel.clear()
    assert seen == [10] and six(r.mesh) > six(m)


def test_narrow_water_goes_and_the_rest_of_the_shoreline_stays():
    """A straight coast with a narrow inlet, a wide bay and a gap between islands."""
    k = 1000.0
    main = k * np.array([[-60, -60], [60, -60], [60, 0], [32, 0], [32, -20], [12, -20], [12, 0], [-20, 0], [-20, -25], [-22, -25], [-22, 0], [-60, 0]])
    a, b = k * np.array([[-10, 20], [0, 20], [0, 30], [-10, 30]]), k * np.array([[1.5, 20], [12, 20], [12, 30], [1.5, 30]])
    grid = Grid.covering(TransverseMercator(0.0), (-40 * k, -40 * k, 50 * k, 50 * k), 500.0)
    land = without_narrow_water(grid, [main, a, b], 4 * k)
    E = ring_edges(land)
    at = lambda *p: bool(inpoly(k * np.array([p], float), E)[0])
    assert at(-21, -15) and at(0.75, 25)                                            # the inlet and the gap are land now
    assert not at(22, -10) and not at(-21, 3) and not at(20, 25) and at(-5, 25) and at(-30, -10)
    P = np.vstack(land)
    for x in (-35, -30, -5, 5, 38):                                                 # the straight coast has not moved
        near = P[(np.abs(P[:, 0] - x * k) < 1500) & (np.abs(P[:, 1]) < 3000)]
        assert len(near) and np.abs(near[:, 1]).max() < 60
    corner = P[(np.abs(P[:, 0] - 12 * k) < 3000) & (np.abs(P[:, 1]) < 3000)]
    assert np.hypot(corner[:, 0] - 12 * k, corner[:, 1]).min() < 200                 # nor a headland
    assert without_narrow_water(grid, [main], 0.0) == [main]


def test_a_nest_leaves_out_narrow_water():
    def ends(narrow):
        D = Domain([Nest("a", outline=[BOX], shorelines=[coast()], h0=15e3, narrow=narrow, size=SizeOptions(dis=0.2, max_el=60e3, g=0.2))])
        m = generate(D, build_size(D), itmax=30, init="lattice")
        return find_issues(m).counts()["bridge"], D
    (b0, D0), (b1, D1) = ends(0.0), ends(1.5)
    assert b1 <= b0 and abs(D1.area() / D0.area() - 1) < 0.03 and any("narrower" in t for t in D1.notes + D1.data[0].notes)


def test_specks_do_not_slow_a_globe():
    """A hundred thousand islets smaller than an element cost next to nothing."""
    from test_globe import world
    L = world()
    rng = np.random.default_rng(2)
    c = np.c_[rng.uniform(-179, 179, 100_000), rng.uniform(-60, 75, 100_000)]
    ring = 0.002 * np.array([[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]])
    many = G.LineLayer("many", "", CRS.geographic(), L.parts + [p + ring for p in c], L.closed + [True] * len(c))
    n = lambda S: [Nest("sea", globe=True, shorelines=[S], h0=250e3, narrow=1.0, size=SizeOptions(dis=0.25, max_el=600e3, g=0.25)),
                   Nest("in", outline=[np.array([[-40, 20], [-20, 20], [-20, 40], [-40, 40.0]])], shorelines=[S], h0=100e3, size=SizeOptions(dis=0.2, max_el=150e3, g=0.2))]
    A = GL.make_domain(n(L))
    t = time.time()
    B = GL.make_domain(n(many))
    assert time.time() - t < 15
    assert all(np.array_equal(p.domain.data[0].sdf, q.domain.data[0].sdf) for p, q in zip(A.pieces, B.pieces))


def test_the_viewer_evens_out_after_generation(tmp_path):
    from oceanmeshstudio.gui.server import State
    s = State(None, None)
    s._register_layer(coast(), role="shoreline")
    s._register_layer(G.LineLayer("box", "", CRS.geographic(), [np.vstack([BOX, BOX[:1]])], [True]), role="domain")
    shore, box = sorted(s.layers)[-2:]
    req = {"nests": [{"name": "a", "outline": box, "shorelines": [shore], "h0": 10e3, "narrow": 1.2, "size": {"use_dis": True, "dis": 0.15, "max_el": 40e3, "g": 0.15}}]}
    assert s.build_domain(req)["ok"] and s.build_edgefx(req)["ok"]
    assert s.build["domain"].data[0].nest.narrow == 1.2
    a, b = (s.build_time({"name": "x", "folder": str(tmp_path), "itmax": 40, "even": e})["seconds"] for e in (False, True))
    assert b > a
    got = []
    for e in (False, True):
        r = s.build_generate({"itmax": 40, "clean": True, "even": e, "name": f"m{e}", "folder": str(tmp_path)})
        assert r["ok"], r
        while s.job["running"]:
            time.sleep(0.05)
        assert not s.job["error"], s.job["error"]
        got.append(six(s.mesh))
    assert got[1] > got[0] + 0.05 and got[1] > 0.8 and any("six neighbours" in m["text"] for m in s.job["messages"])
    r = s.run({"mode": "op", "op": "regularize", "target": "all", "params": {"rounds": 10}}) if hasattr(s, "run") else None


def test_large_meshes_done_in_batches_stay_whole(made, monkeypatch):
    """The viewer works on large meshes in batches whose rims are frozen: those elements must come back as they were."""
    from oceanmeshstudio.pipeline import apply_on_region
    D, S, m = made
    for most in (m.n_elems // 3, m.n_elems // 9):
        n, changed, nm, em = apply_on_region(m, "regularize", np.ones(m.n_elems, bool), {"rounds": 25}, max_patch_elems=most, return_maps=True)
        c = find_issues(n).counts()
        assert changed and not any(c[k] for k in ("inverted", "nonmanifold_edge", "duplicate_elem", "disconnected")), c
        assert (n.signed_area() > 0).all() and abs(Q.element_area(n).sum() / Q.element_area(m).sum() - 1) < 1e-6 and six(n) > six(m)
    keep = m.derive(m.xy, m.tri, np.arange(m.n_nodes), np.arange(m.n_elems))
    keep.frozen[::11] = True
    was = {tuple(r) for r in np.sort(np.round(keep.xy[keep.tri[keep.frozen]].reshape(-1, 6), 9), axis=1).tolist()}
    n = O.apply(keep, "regularize", rounds=25).mesh
    now = {tuple(r) for r in np.sort(np.round(n.xy[n.tri].reshape(-1, 6), 9), axis=1).tolist()}
    assert was <= now
