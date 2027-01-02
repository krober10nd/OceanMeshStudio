"""Patches in Edit by hand: fill empty space up to the meshing boundary, remesh a small area, sizes from the size
function, constraints kept, the size warning, the same remesh as Remesh or extract an area, the command line
(change add-patches-shoreline-edits-and-cleanup, part A).

Author: Keith Roberts.
"""
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

BOX = np.array([[-75.42, 38.38], [-75.2, 38.38], [-75.2, 38.62], [-75.42, 38.62]])     # across the shoreline at -75.3


def _valid(M):
    from oceanmeshstudio.meshops import _frame
    from oceanmeshstudio.operators import _quality
    q = _quality(_frame(M)[1], M.tri)
    e = np.sort(np.vstack([M.tri[:, [0, 1]], M.tri[:, [1, 2]], M.tri[:, [2, 0]]]), axis=1)
    _, c = np.unique(e, axis=0, return_counts=True)
    return (q > 0).all() and (c <= 2).all()


@pytest.fixture(scope="module")
def built():
    """A mesh generated on the test domain (outer nest, shoreline at longitude -75.3), with its size function."""
    from test_layer_tree import _gen, _state
    st, req, dom, sh = _state()
    st.build_domain(req)
    st.build_edgefx(req)
    _gen(st)
    return st


def _merc(b):
    from oceanmeshstudio.crs import lonlat_to_merc
    return lonlat_to_merc(b[:, 0], b[:, 1]).tolist()


def test_fill_a_gap_up_to_the_meshing_boundary(built):
    from oceanmeshstudio.meshops import _elem_size, _frame, extract, patch, points_in_polygon
    st = built
    m, D = st.mesh, st.build["domain"]
    cut = extract(m, BOX, keep="outside").mesh
    size_fn = lambda ll: st.intended_size_lonlat(ll, inside_only=False)
    r = patch(cut, BOX, mode="fill", size_fn=size_fn, domain=D)
    assert r.changed and _valid(r.mesh) and r.info["q_min"] > 0.5
    M = r.mesh
    cen = M.xy[M.tri].mean(axis=1)
    ins = points_in_polygon(cen, BOX)
    n0 = int(points_in_polygon(m.xy[m.tri].mean(axis=1), BOX).sum())
    assert abs(int(ins.sum()) - n0) <= 0.25 * n0                # about as many elements as the generated mesh had there
    # the patch reaches the shoreline: its nodes nearest the land lie on the meshing boundary
    near = M.xy[np.unique(M.tri[ins].ravel())]
    assert near[:, 0].max() > -75.3 - 0.01 and near[:, 0].max() < -75.3 + 1e-3
    # sizes follow the size function
    ratio = _elem_size(_frame(M)[1], M.tri[ins]) / size_fn(cen[ins])
    assert 0.88 < np.median(ratio) < 1.12 and np.mean(np.abs(ratio - 1) < 0.25) > 0.6        # (the worst of 48 random starts: 0.66)


def test_remesh_poor_elements_raises_quality(built):
    from oceanmeshstudio.meshops import _frame, patch, points_in_polygon
    from oceanmeshstudio.operators import _quality
    st = built
    m = st.mesh
    small = np.array([[-75.85, 38.3], [-75.55, 38.3], [-75.55, 38.7], [-75.85, 38.7]])
    cen = m.xy[m.tri].mean(axis=1)
    sel = points_in_polygon(cen, small)
    inner = np.setdiff1d(np.unique(m.tri[sel].ravel()), np.unique(m.tri[~sel].ravel()))   # nodes inside the area only
    rng = np.random.default_rng(1)
    xy = m.xy.copy()
    xy[inner] += rng.normal(0, 0.006, (len(inner), 2))         # jostled: poorer elements
    from oceanmeshstudio.mesh import Mesh
    bad = Mesh(xy, m.tri, dict(m.node_attrs), {}, [], None, None, True)
    q0 = _quality(_frame(bad)[1], bad.tri[points_in_polygon(cen, small)])
    r = patch(bad, small, mode="remesh", size_fn=lambda ll: st.intended_size_lonlat(ll, inside_only=False))
    assert r.changed and _valid(r.mesh), r.info
    M = r.mesh
    q1 = _quality(_frame(M)[1], M.tri[points_in_polygon(M.xy[M.tri].mean(axis=1), small)])
    assert q1.min() > q0.min() and q1.mean() > q0.mean()


def test_constraints_stay_edges(built):
    from oceanmeshstudio.meshops import patch
    st = built
    m = st.mesh
    # make an edge in the middle of the area a constraint segment and remesh across it
    from oceanmeshstudio.meshops import points_in_polygon
    small = np.array([[-75.85, 38.3], [-75.55, 38.3], [-75.55, 38.7], [-75.85, 38.7]])
    el = np.flatnonzero(points_in_polygon(m.xy[m.tri].mean(axis=1), small))
    a, b = m.tri[el[len(el) // 2], :2]
    from oceanmeshstudio.mesh import Mesh
    mc = Mesh(m.xy, m.tri, dict(m.node_attrs), {}, [], None, None, True, constraints=np.array([[a, b]]))
    r = patch(mc, small, mode="remesh")
    assert r.changed and len(r.mesh.constraints) == 1
    c0, c1 = r.mesh.constraints[0]
    assert np.allclose(np.sort(r.mesh.xy[[c0, c1]], axis=0), np.sort(m.xy[[a, b]], axis=0))
    e = {tuple(sorted(x)) for x in np.vstack([r.mesh.tri[:, [0, 1]], r.mesh.tri[:, [1, 2]], r.mesh.tri[:, [2, 0]]]).tolist()}
    assert tuple(sorted((int(c0), int(c1)))) in e


def test_large_patch_warns_first(built):
    from oceanmeshstudio.meshops import patch
    m = built.mesh
    big = np.array([[-76.0, 38.0], [-75.0, 38.0], [-75.0, 39.0], [-76.0, 39.0]])
    r = patch(m, big, mode="remesh", max_elems=50)
    assert not r.changed and r.info["large"] > 50
    assert patch(m, big, mode="remesh", max_elems=50, allow_large=True).changed


def test_state_preview_accept_undo_and_large(built):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.meshops import PATCH_LIMIT, extract
    st0 = built
    st = State(extract(st0.mesh, BOX, keep="outside").mesh, None)
    st.build = st0.build                                         # the same domain and size function
    n0 = st.mesh.n_elems
    reg = {"type": "polygon", "coords": _merc(BOX)}
    r = st.patch_area({"region": reg, "mode": "fill", "size": "sizefx"})
    assert r["ok"] and r["preview"] and r["added"] > 0 and r["changed"] == 0 and st.mesh.n_elems == n0
    assert len(r["tris"]) == r["added"] == len(r["q"]) and r["q_after"][0] > 0.5
    a = st.patch_area({"accept": True})
    assert a["ok"] and st.mesh.n_elems == n0 + r["added"]
    assert not st.patch_area({"accept": True})["ok"]                  # nothing pending any more
    st.undo_redo("undo")
    assert st.mesh.n_elems == n0
    # the size warning
    import oceanmeshstudio.meshops as MO
    old = MO.PATCH_LIMIT
    try:
        MO.patch.__defaults__ = tuple(10 if v == old else v for v in MO.patch.__defaults__)
        q = st.patch_area({"region": reg, "mode": "fill", "size": "sizefx"})
        assert not q["ok"] and q["large"] > 10 and q["message"].endswith("Go ahead?")
        assert st.patch_area({"region": reg, "mode": "fill", "size": "sizefx", "allow_large": True})["ok"]
    finally:
        MO.patch.__defaults__ = tuple(old if v == 10 else v for v in MO.patch.__defaults__)
    assert PATCH_LIMIT == 20000


def test_same_remesh_in_mesh_operations_and_patch_tool(built):
    from oceanmeshstudio.gui.server import State
    small = np.array([[-75.85, 38.3], [-75.55, 38.3], [-75.55, 38.7], [-75.85, 38.7]])
    reg = {"type": "polygon", "coords": _merc(small)}
    a = State(built.mesh, None)
    b = State(built.mesh, None)
    assert a.mesh_op({"op": "remesh", "region": reg, "h": ""})["ok"]
    assert b.patch_area({"region": reg, "mode": "remesh", "size": "neighbours"})["ok"] and b.patch_area({"accept": True})["ok"]
    assert a.mesh.n_nodes == b.mesh.n_nodes and np.array_equal(a.mesh.tri, b.mesh.tri) and np.allclose(a.mesh.xy, b.mesh.xy)


def test_command_line(tmp_path, built):
    from oceanmeshstudio.io import read_mesh, write_mesh
    from oceanmeshstudio.meshops import extract
    cut = extract(built.mesh, BOX, keep="outside").mesh
    write_mesh(tmp_path / "cut.14", cut)
    (tmp_path / "poly.csv").write_text("\n".join(f"{x},{y}" for x, y in BOX))
    r = subprocess.run([sys.executable, "-m", "oceanmeshstudio", "patch", str(tmp_path / "cut.14"), str(tmp_path / "out.14"),
                        "--polygon", str(tmp_path / "poly.csv"), "--mode", "fill", "--size", "2000"],
                       capture_output=True, text=True, cwd=Path(__file__).resolve().parents[1], timeout=300)
    assert r.returncode == 0, r.stdout + r.stderr
    out = read_mesh(tmp_path / "out.14")
    assert out.n_elems > cut.n_elems and "new elements" in r.stdout
