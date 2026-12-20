"""Constraint segments recorded on the mesh and kept through cleaning, operators, saving and reopening; boundaries
not made by default (change rework-inputs-layers-and-constraints, part C).

Author: Keith Roberts.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pytest

from oceanmeshstudio import geodata as G
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.mesh import Mesh

sys.path.insert(0, str(Path(__file__).resolve().parent))


def _square(n=6):
    x, y = np.meshgrid(np.arange(n, dtype=float), np.arange(n, dtype=float))
    xy = np.c_[x.ravel(), y.ravel()]
    tri = []
    for j in range(n - 1):
        for i in range(n - 1):
            a, b, c, d = j * n + i, j * n + i + 1, (j + 1) * n + i, (j + 1) * n + i + 1
            tri += [[a, b, d], [a, d, c]]
    return Mesh(xy, np.array(tri), {"depth": np.ones(len(xy))}, geographic=False)


def test_constraints_normalised_and_carried_by_derive():
    m = _square()
    m2 = Mesh(m.xy, m.tri, m.node_attrs, geographic=False, constraints=[[7, 1], [1, 7], [8, 9], [3, 3], [40, 1]])
    assert m2.constraints.tolist() == [[1, 7], [8, 9]]           # sorted, unique, no loops, in range
    assert m2.constraint_edges_present().tolist() == [True, True]
    assert m2.copy().constraints.tolist() == [[1, 7], [8, 9]]
    assert m2.planar().constraints.tolist() == [[1, 7], [8, 9]]
    # dropping the elements of node 0 removes node 0 and renumbers: the segments follow their nodes
    keep = ~(m2.tri == 0).any(axis=1)
    sub = m2.subset_elements(keep)
    assert sub.n_nodes == m2.n_nodes - 1 and sub.constraints.tolist() == [[0, 6], [7, 8]]
    # a node that goes takes its segments with it
    keep = ~(m2.tri == 9).any(axis=1)
    assert m2.subset_elements(keep).constraints.tolist() == [[1, 7]]


def test_flip_guard_uses_recorded_segments_only():
    from oceanmeshstudio.operators import edge_flip_info
    m = _square()
    a, b = 0, 7                                     # the diagonal of the first square: an interior edge
    assert edge_flip_info(m, a, b)["elements"]
    con = Mesh(m.xy, m.tri, m.node_attrs, geographic=False, constraints=[[a, b]])
    assert edge_flip_info(con, a, b)["reason"].startswith("constraint edge")
    fx = np.zeros(m.n_nodes, bool); fx[[a, b]] = True       # fixed nodes alone do not lock the edge
    fixed_only = Mesh(m.xy, m.tri, m.node_attrs, fixed=fx, geographic=False)
    assert edge_flip_info(fixed_only, a, b).get("reason") != "constraint edge (kept as a mesh edge)"


def test_renumbering_and_merge_keep_constraints():
    from oceanmeshstudio.operators import renumber
    m = _square(8)
    c = Mesh(m.xy, m.tri, m.node_attrs, geographic=False, constraints=[[9, 10], [10, 11], [10, 18]])
    r = renumber(c)[0]
    pts = {tuple(sorted((tuple(r.xy[i]), tuple(r.xy[j])))) for i, j in r.constraints}
    want = {tuple(sorted((tuple(c.xy[i]), tuple(c.xy[j])))) for i, j in c.constraints}
    assert pts == want and r.constraint_edges_present().all()
    # by position, as after merging or remeshing a patch
    plain = Mesh(r.xy, r.tri, r.node_attrs, geographic=False)
    back = plain.with_constraints_from(c)
    assert len(back.constraints) == 3 and back.fixed[np.unique(back.constraints)].all()


def test_constraint_file_round_trip(tmp_path):
    from oceanmeshstudio.io import constraints_path, read_mesh, write_mesh
    m = _square()
    c = Mesh(m.xy, m.tri, m.node_attrs, geographic=False, constraints=[[1, 7], [7, 8]])
    for ext in (".14", ".2dm"):
        p = tmp_path / f"m{ext}"
        write_mesh(p, c, constraints=True)
        assert constraints_path(p).exists()
        back = read_mesh(p)
        assert back.constraints.tolist() == [[1, 7], [7, 8]] and back.fixed[[1, 7, 8]].all()
        write_mesh(p, m, overwrite=True)                      # saved again without constraints: the file goes
        assert not constraints_path(p).exists() and len(read_mesh(p).constraints) == 0


@pytest.fixture(scope="module")
def built_state():
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, OUTER, lines
    st = State(None, None)
    dom = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    sh = st._register_layer(COARSE, role="shoreline")["id"]
    t = np.linspace(0, 1, 60)
    cid = st._register_layer(G.LineLayer("levee", "", CRS.geographic(), [np.c_[-75.9 + 0.5 * t, 38.5 + 0.1 * np.sin(4 * t)]], [False]),
                             role="constraint")["id"]
    req = {"nests": [{"name": "n", "outline": dom, "h0": 1500, "shorelines": [sh], "window": 0,
                      "size": {"dis": 0.2, "max_el": 4000}}], "constraints": [cid]}
    assert st.build_domain(req)["ok"] and st.build_edgefx(req)["ok"]
    return st


def _generate(st, **kw):
    assert st.build_generate({"itmax": 25, **kw})["ok"]
    t0 = time.time()
    while st.job["running"] and time.time() - t0 < 300:
        time.sleep(0.2)
    assert st.job["done"] and st.job["error"] is None


def test_state_generation_keeps_constraints_through_cleaning_and_saving(built_state, tmp_path):
    st = built_state
    _generate(st, clean=True)
    m = st.mesh
    assert len(m.constraints) > 5 and m.constraint_edges_present().all()
    line = [l for l in st.job["log"] if l.startswith("constraint edges:")][0]
    n = len(m.constraints)
    assert f"{n:,} of {n:,} after generation" in line and f"{n:,} of {n:,} after cleaning" in line
    assert not m.boundaries                                   # no boundaries unless asked for
    r = st.save(str(tmp_path / "g.14"))
    assert r["ok"] and "constraint edges in g.14.constraints.txt" in r["message"]
    st2 = type(st)(None, None)
    assert st2.open_mesh(str(tmp_path / "g.14"))["ok"]
    assert len(st2.mesh.constraints) == n
    before = st2.mesh.xy[np.unique(st2.mesh.constraints)].copy()
    for op in ("flip_delaunay", "direct_smooth", "flip_valence"):      # operators that flip edges and move nodes
        assert st2.run({"op": op, "region": {"type": "all"}, "rings": 0})["ok"]
    after = st2.mesh
    assert after.constraint_edges_present().all() and np.array_equal(after.xy[np.unique(after.constraints)], before)


def test_state_generation_makes_boundaries_only_when_asked(built_state):
    st = built_state
    _generate(st, clean=False, bc="domain")
    assert st.mesh.boundaries
