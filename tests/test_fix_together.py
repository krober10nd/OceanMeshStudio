"""Problem areas improved several at a time, by helper programs: the same mesh on any number of cores, whole, and undone in one step."""
import sys

import numpy as np
import pytest

from oceanmeshstudio import cancel, crew
from oceanmeshstudio import parallel as par
from oceanmeshstudio import workarea as A
from oceanmeshstudio.gui import batch as B
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.issues import find_issues
from oceanmeshstudio.pipeline import improve


@pytest.fixture(autouse=True)
def tidy():
    yield
    cancel.clear()
    crew.close()


def spoiled(n=6000, seed=1, k=60):
    """A coastal mesh, good but for some nodes moved about, with boundaries."""
    from oceanmeshstudio.boundary import make_bc
    from oceanmeshstudio.regular import _node_size
    from oceanmeshstudio.synthetic import coastal_mesh
    m = improve(coastal_mesh(n, seed=4, defects=False), final_check=False).mesh
    rng = np.random.default_rng(seed)
    v = rng.choice(np.flatnonzero(~m.locked_nodes()), k, replace=False)
    m.xy[v] += rng.uniform(-0.45, 0.45, (k, 2)) * _node_size(m.xy, m.tri, m.n_nodes)[0][v, None]
    m._cache = {}
    m.node_attrs["depth"] = rng.uniform(1, 9, m.n_nodes)
    return make_bc(m)[0]


def run(s, **kw):
    """The whole run: (kept, nothing to gain, set aside, rounds)."""
    k = [0, 0, [], 0]
    r = s.walk_batch({"start": True, "keep": 0.3, "skip": True, **kw})
    while not r["done"]:
        k = [k[0] + r["kept"], k[1] + r["none"], k[2] + r["aside"], k[3] + 1]
        r = s.walk_batch({"keep": 0.3, "skip": True, **kw})
    return k


def counts(r):
    return {k: v for k, v in r.counts().items() if v}


def shape(m):
    T = m.xy[m.tri]
    return sorted(tuple(sorted(map(tuple, t))) for t in T.tolist())


# --- helpers
def test_helpers_answer_in_order_and_errors_come_back():
    name = "oceanmeshstudio.crew:_find"
    crew.close()                                                    # those of earlier tests, as many as the computer has cores
    with par.using(3):
        assert crew.each("operator:neg", list(range(40))) == [-i for i in range(40)]
        assert len(crew._free) == 3                                # kept for the next work
        assert crew.each("builtins:print", ["not between the answers", 2]) == [None, None]
        with pytest.raises(crew.Failed, match="ValueError"):
            crew.each("math:sqrt", [4.0, -1.0, 9.0])
        assert crew.each("builtins:len", [name, (1, 2)]) == [len(name), 2]
        assert crew.each("builtins:callable", [lambda: 1, 3]) == [True, False]          # what cannot be sent is done here
    with par.using(1):
        crew.close()
        assert crew.each("operator:neg", [1, 2]) == [-1, -2] and not crew._free


def test_helpers_that_cannot_start_or_die(monkeypatch):
    with par.using(2):
        monkeypatch.setattr(sys, "executable", "/nowhere/python")
        crew.close()
        assert crew.each("operator:neg", [1, 2, 3]) == [-1, -2, -3]
        monkeypatch.undo()
        crew.each("operator:neg", [1, 2])
        for h in crew._free:
            h.p.kill(); h.p.wait()
        assert crew.each("operator:neg", [1, 2, 3]) == [-1, -2, -3]


def test_stop_ends_the_helpers():
    import threading
    import time
    with par.using(2):
        crew.each("operator:neg", [1, 2])
        threading.Timer(0.4, cancel.request).start()
        t = time.time()
        with pytest.raises(cancel.Cancelled):
            crew.each("time:sleep", [30, 30, 30])
        assert time.time() - t < 5


# --- the run
@pytest.mark.parametrize("local_from", [0, 150_000])
def test_same_mesh_on_any_number_of_cores_and_whole(local_from):
    got = []
    for c in (1, 2):
        m = spoiled()
        with par.using(c):
            s = State(m, "a.14", leaf=900)
            s.local_from = local_from
            s._hook()
            before = s.report.total()
            k = run(s)
        m = s.mesh
        assert k[0] > 15 and s.report.total() < 0.5 * before and k[3] < 12
        assert (m.signed_area() > 0).all() and counts(s.report) == counts(find_issues(m, s.thresholds))
        assert np.array_equal(m.boundary_nodes, type(m)(m.xy.copy(), m.tri.copy()).boundary_nodes)
        assert np.allclose(s.merc, s.view.to_merc(m.xy)) and np.array_equal(np.sort(np.concatenate(s.chunk_elems)), np.arange(m.n_elems))
        got.append((m.xy.tobytes(), m.tri.tobytes(), k[:2], str(k[2])))
    assert got[0] == got[1]


def test_undo_takes_a_round_back_and_boundaries_stay():
    m = spoiled()
    s = State(m, "a.14", leaf=900)
    was, b0 = shape(m), [(b.kind, b.ibtype, m.xy[b.nodes].tolist()) for b in m.boundaries]
    c0 = counts(s.report)
    assert b0
    k = run(s)
    assert [(b.kind, b.ibtype, s.mesh.xy[b.nodes].tolist()) for b in s.mesh.boundaries] == b0
    n = 0
    while s.undo:
        assert s.undo_redo("undo")["ok"]
        n += 1
    assert n <= k[3] and shape(s.mesh) == was and counts(s.report) == c0
    while s.redo:
        assert s.undo_redo("redo")["ok"]
    assert counts(s.report) == counts(find_issues(s.mesh, s.thresholds))


def test_an_area_comes_out_as_when_improved_alone(monkeypatch):
    monkeypatch.setattr(B, "GROUP", 1)
    m = spoiled()
    a, b = State(m.copy(), "a.14"), State(m.copy(), "a.14")
    box = a.issue_clusters({})["clusters"][0]["box"]
    r = a.run({"mode": "climb", "region": {"type": "bbox", "coords": box}, "rings": 2})
    q = b.walk_batch({"start": True, "keep": 0.99, "skip": True})
    assert r["changed"] and q["kept"] == 1
    assert shape(a.mesh) == shape(b.mesh)


def test_areas_of_a_round_do_not_touch():
    s = State(spoiled(k=120), "a.14")
    boxes = [c["box"] for c in s.issue_clusters({})["clusters"]]
    got, alone, near = s._apart_areas(boxes, 2)
    assert 3 < len(got) < len(boxes) and not alone
    seen = np.zeros(s.mesh.n_nodes, int)
    for _, area, inner in got:
        ring = np.unique(s.mesh.tri[near(area.nodes)])
        assert not seen[ring].any() and not area.mesh.frozen[inner].any()
        seen[area.nodes] += 1
    whole, now = B.together(s.mesh, [a for _, a, _ in got], [a.mesh for _, a, _ in got], near)
    new, _ = A.apply(A.own_copy(s.mesh), A.put_back(s.mesh, whole, now, near))        # nothing changed: the same mesh
    assert np.array_equal(new.xy, s.mesh.xy) and np.array_equal(new.tri, s.mesh.tri)
    assert [b.nodes.tolist() for b in new.boundaries] == [b.nodes.tolist() for b in s.mesh.boundaries]


def test_run_ends_at_the_first_change_that_needs_review():
    s = State(spoiled(), "a.14")
    for _ in range(20):
        r = s.walk_batch({"start": _ == 0, "keep": 0.03, "skip": False})
        if r["done"]:
            break
    assert r["review"] in [a["box"] for a in r["aside"]] and r["aside"][0]["p"] > 0.03 and r["aside"][0]["why"]


def test_stop_in_a_round_changes_nothing():
    s = State(spoiled(), "a.14")
    m, v = s.mesh, s.version
    cancel.request()
    with pytest.raises(cancel.Cancelled):
        s.walk_batch({"start": True, "keep": 0.3, "skip": True})
    assert s.mesh is m and s.version == v and not s.undo


def test_improve_in_parts_is_the_same_with_helpers():
    m = spoiled(k=150)
    got = []
    for c in (1, 3):
        with par.using(c):
            r = improve(m, max_patch_elems=600)
        got.append((r.mesh.xy.tobytes(), r.mesh.tri.tobytes(), r.patches, r.improved_patches))
    assert got[0] == got[1] and got[0][2] > 2


def test_command_line(tmp_path, capsys):
    from oceanmeshstudio.cli import main
    from oceanmeshstudio.io import read_mesh, write_mesh
    write_mesh(tmp_path / "a.14", spoiled())
    assert main(["fix", str(tmp_path / "a.14"), str(tmp_path / "b.14"), "--keep", "30"]) == 0
    out = capsys.readouterr().out
    assert "places improved" in out and "left for review" in out
    assert find_issues(read_mesh(tmp_path / "b.14")).total() < 0.5 * find_issues(read_mesh(tmp_path / "a.14")).total()
