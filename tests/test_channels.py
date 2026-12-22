"""Channels one element wide: elements with all three nodes on the mesh's edge, refined or deleted (change
improve-boundaries-..., part L)."""
import numpy as np
import pytest

from oceanmeshstudio import channels as C
from oceanmeshstudio import operators as O
from oceanmeshstudio import workarea as W
from oceanmeshstudio.boundary import make_bc
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.issues import find_issues
from oceanmeshstudio.mesh import Mesh

H = 0.002


def waters(cells):
    """Equilateral elements on the cells (i, j, kind) of a sheared grid; kind 2 both halves."""
    ids, tri = {}, []
    node = lambda i, j: ids.setdefault((i, j), len(ids))
    for i, j in sorted(cells):
        a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
        tri += [[a, b, d], [b, c, d]]
    ij = np.array(list(ids), float)
    xy = np.c_[-75 + H * (ij[:, 0] + 0.5 * ij[:, 1]) / np.cos(np.radians(38)), 38 + H * ij[:, 1] * np.sqrt(3) / 2]
    m = Mesh(xy, np.array(tri), {"depth": np.full(len(xy), 20.0), "two": np.c_[xy[:, 0], xy[:, 1]]}, {"id": np.arange(len(tri))}, geographic=True)
    m = O.apply(m, "delete_dangling").mesh
    return make_bc(m, depth=100.0)[0]                                   # deep, and all of its edge is land


def bay():
    """A bay (left) and a lagoon (right) joined by a channel one element wide, a dead end, a pond behind a narrow link, and a
    second narrow way round between two places in the bay."""
    c = {(i, j) for i in range(24) for j in range(30)}
    c |= {(i, 15) for i in range(24, 34)} | {(i, j) for i in range(34, 50) for j in range(8, 24)}          # channel, lagoon
    c |= {(i, 4) for i in range(24, 31)} | {(i, j) for i in range(31, 33) for j in range(3, 6)}            # dead end
    c |= {(i, 26) for i in range(24, 28)} | {(i, j) for i in range(28, 31) for j in range(25, 28)}         # link, pond
    c -= {(i, j) for i in range(5, 12) for j in range(10, 20)}                                            # land in the bay
    c |= {(8, j) for j in range(10, 20)}                                                                  # a way through it
    return waters(c)


def sound(m, bridges=0):
    P = C._local_xy(m)
    assert (O._area2(P, m.tri) > 0).all() and m.used_nodes.all() and m.edge_count.max() == 2
    n = find_issues(m).counts()
    assert n["bridge"] == bridges and not any(n[k] for k in ("inverted", "pinched_boundary", "dangling", "duplicate_elem", "duplicate_node", "nonmanifold_edge")), n
    be = sorted(tuple(sorted(e)) for e in m.boundary_edges.tolist())
    assert sorted(tuple(sorted(e)) for b in m.boundaries for e in zip(b.nodes[:-1].tolist(), b.nodes[1:].tolist())) == be
    assert all(b.kind == "land" for b in m.boundaries)                   # deep water does not make a bank an open boundary
    return n


def area(m):
    return float(O._area2(C._local_xy(m, [0]), m.tri).sum())


def test_refine_puts_a_node_between_the_banks_and_leaves_the_banks():
    m = bay()
    E = C.narrow_elements(m)
    assert len(E) > 50 and len(E) == find_issues(m).counts()["bridge"]
    r, info = C.fix_mesh(m, "refine")
    n = sound(r)
    assert info["refined"] == len(E) and info["deleted"] == 0 and n["disconnected"] == 0
    assert area(r) == pytest.approx(area(m), rel=1e-12)
    old = {tuple(p) for p in np.round(m.xy[m.boundary_nodes], 12).tolist()}
    assert old <= {tuple(p) for p in np.round(r.xy, 12).tolist()}        # every node of the banks is where it was
    P = C._local_xy(r)
    assert O._quality(P, r.tri).min() > 0.55
    assert n["low_valence"] == 0
    assert np.allclose(r.node_attrs["two"], r.xy, atol=1e-6) and np.allclose(r.depth, 20)


def test_what_is_suggested():
    m = bay()
    r, info = C.fix_mesh(m, "auto")
    n = sound(r)
    assert n["disconnected"] == 0 and info["refined"] and info["deleted"]
    ij = lambda i, j: (-75 + H * (i + 0.5 * j) / np.cos(np.radians(38)), 38 + H * j * np.sqrt(3) / 2)
    cen = r.xy[r.tri].mean(axis=1)
    at = lambda i, j: np.hypot(*((cen - ij(i, j)) * [0.79, 1]).T).min() < 0.6 * H
    assert at(29, 15.5) and at(42, 16)                                   # the channel to the lagoon, and the lagoon
    assert not at(28, 4.5) and not at(29.5, 26.5) and not at(8.5, 15)    # the dead end, the pond and the way round are gone
    big, _ = C.fix_mesh(m, "auto", small=5)
    cen = big.xy[big.tri].mean(axis=1)
    assert at(29.5, 26.5)                                                # a pond of 18 elements stays when only 5 may go
    sound(big)


def test_delete_never_cuts_off_a_large_part():
    m = bay()
    r, info = C.fix_mesh(m, "delete")
    assert info["left"] > 0 and info["refined"] == 0 and "left" in info["message"]
    n = sound(r, bridges=info["left"])
    assert n["disconnected"] == 0
    none, i2 = C.fix_mesh(waters({(i, j) for i in range(8) for j in range(8)}), "auto")
    assert "no channels" in i2["message"]


def test_a_single_element_between_two_waters_and_weirs_and_constraints():
    c = {(i, j) for i in range(12) for j in range(12)} - {(i, 6) for i in range(12) if i != 5}
    m = waters(c)
    for how in ("auto", "refine"):
        r, info = C.fix_mesh(m, how)
        assert info["refined"] and sound(r)["disconnected"] == 0
    # a constraint line across the dead end keeps it: refined, and still a line of element edges
    m = bay()
    E = C.narrow_elements(m)
    cen = m.xy[m.tri[E]].mean(axis=1)
    e = E[np.argmax(cen[:, 0] - 100 * (cen[:, 1] > 38 + 5 * H))]
    pair = m.tri[e][:2]
    m = Mesh(m.xy, m.tri, m.node_attrs, m.elem_attrs, m.boundaries, geographic=True, constraints=[pair])
    r, info = C.fix_mesh(m, "auto")
    sound(r)
    assert len(r.constraints) == 2 and r.constraint_edges_present().all()


def test_random_coasts_come_out_sound():
    rng = np.random.default_rng(0)
    for k in range(40):
        g = rng.random((18, 18)) > 0.33
        g[4:9, 4:9] = g[11:16, 10:16] = True
        from scipy import ndimage
        lab, _ = ndimage.label(g)
        g = lab == lab[6, 6]
        m = waters({(int(i), int(j)) for i, j in np.argwhere(g)})
        m = Mesh(m.xy, m.tri, m.node_attrs, m.elem_attrs, geographic=True)
        for op in ("make_traversable",):
            m = O.apply(m, op).mesh
        m = O.apply(m, "keep_largest_piece").mesh
        if m.n_elems < 30 or not len(C.narrow_elements(m)):
            continue
        m = make_bc(m, depth=100.0)[0]
        for how in ("auto", "refine", "delete"):
            r, info = C.fix_mesh(m, how, small=int(rng.integers(0, 30)))
            n = find_issues(r).counts()
            assert n["disconnected"] == 0 and n["bridge"] <= info["left"], (k, how, n)
            sound(r, bridges=n["bridge"])


def served(m, local=True):
    s = State(W.own_copy(m), None, leaf=300)
    s.local_from = 0 if local else np.inf
    s._hook()
    for f in ("quality", "issues"):
        s.field(f)
    return s


def test_the_parts_of_a_mesh_tile_by_tile():
    from oceanmeshstudio.workarea import parts as whole
    m = bay()
    s = served(m)
    E = C.narrow_elements(m)
    for gone in (np.zeros(0, int), E, E[:7]):
        parts, size = s._tile_parts(gone)
        keep = np.setdiff1d(np.arange(m.n_elems), gone)
        got = s._part_of(parts, keep)
        want = whole(m.subset_elements(keep))
        pairs = np.unique(np.c_[got, want], axis=0)
        assert len(pairs) == len(np.unique(got)) == len(np.unique(want)) == len(size) and size.sum() == len(keep)
        assert (s._part_of(parts, gone) == -1).all()


@pytest.mark.parametrize("how", ["auto", "refine", "delete"])
@pytest.mark.parametrize("local", [True, False])
def test_the_viewer_mends_them_all_in_one_step(how, local):
    from test_local_edits import check, same
    m = bay()
    s = served(m, local)
    m0 = W.own_copy(s.mesh)
    p = s.channels({"method": how})
    assert p["ok"] and p["changed"] == 0 and p["count"] == p["refine"] + p["delete"] + p["left"] == len(C.narrow_elements(m))
    same(s.mesh, m0)
    r = s.channels({"method": how, "apply": True})
    lib, info = C.fix_mesh(m, how)
    assert r["ok"] and r["changed"] and s.mesh.n_elems == lib.n_elems and s.mesh.n_nodes == lib.n_nodes, (r["message"], info["message"])
    sound(s.mesh, bridges=info["left"])
    assert info["message"].split(" (")[0] in r["message"]
    if local:
        check(s)
    assert len(s.undo) == 1
    s.undo_redo("undo")
    same(s.mesh, m0)
    s.undo_redo("redo")
    sound(s.mesh, bridges=info["left"])


def test_one_area_from_the_walkthrough():
    m = bay()
    s = served(m)
    seen = {"refine": 0, "delete": 0}
    for _ in range(12):
        cl = [c for c in s.issue_clusters({"required": ["bridge"]})["clusters"]]
        if not cl:
            break
        box = cl[0]["box"]
        p = s.channels({"box": box})
        assert p["count"] == cl[0]["counts"]["bridge"]
        how = "refine" if p["refine"] else "delete"
        seen[how] += 1
        r = s.channels({"box": box, "method": how, "apply": True})
        assert r["ok"] and r["changed"] and r["dirty"]
        sound(s.mesh, bridges=s.report.counts()["bridge"])
        assert s.report.counts()["disconnected"] == 0
    assert not cl and seen["refine"] >= 1 and seen["delete"] >= 3
    assert s.channels({})["count"] == 0
    # deleting the only channel to a large part is refused, with the way out
    s = served(m)
    main = [c["box"] for c in s.issue_clusters({"required": ["bridge"]})["clusters"] if s.channels({"box": c["box"]})["refine"]][0]
    r = s.channels({"box": main, "method": "delete", "apply": True})
    assert r["ok"] and r["changed"] == 0 and "Refine instead" in r["message"] and not s.undo


def test_deleting_a_link_by_hand_is_checked_tile_by_tile():
    from test_local_edits import check
    s = served(bay())
    main = [c["box"] for c in s.issue_clusters({"required": ["bridge"]})["clusters"] if s.channels({"box": c["box"]})["refine"]][0]
    s.delete({"region": {"type": "bbox", "coords": main}, "flagged_only": True, "categories": ["bridge"]})
    assert s.report.counts()["disconnected"] == 1
    check(s)


def test_command_line(tmp_path, capsys):
    from oceanmeshstudio.cli import main
    from oceanmeshstudio.io import read_mesh, write_mesh
    m = bay()
    m.node_attrs.pop("two")
    write_mesh(tmp_path / "in.14", m)
    assert main(["channels", str(tmp_path / "in.14"), str(tmp_path / "out.14")]) == 0
    assert "refined" in capsys.readouterr().out
    sound(read_mesh(tmp_path / "out.14"))
    assert main(["channels", str(tmp_path / "out.14"), str(tmp_path / "x.14")]) == 1


def test_labels_along_a_long_coast_need_little_memory():
    import tracemalloc
    from oceanmeshstudio.boundary import transfer_boundaries
    m = waters({(i, j) for i in range(4000) for j in range(3)})
    gone = np.flatnonzero(m.boundary_nodes)[::50]
    old = Mesh(m.xy, m.tri, m.node_attrs, m.elem_attrs, [b.copy() for b in m.boundaries], geographic=True)
    for b in old.boundaries:
        b.nodes = b.nodes[~np.isin(b.nodes, gone)]
    tracemalloc.start()
    new, _ = transfer_boundaries(m, [old], use_depth=False)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert peak < 60e6 and sum(len(b.nodes) - 1 for b in new.boundaries) == len(m.boundary_edges)
