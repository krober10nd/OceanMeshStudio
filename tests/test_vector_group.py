"""Selecting points of a line layer with a box, moving them together, adding points (part B)."""
import numpy as np

from test_shoreline_edit import _lines_state, _merc


def box(x0, y0, x1, y1):
    return _merc([[x0, y0], [x1, y0], [x1, y1], [x0, y1]]).tolist()


def lines():
    x = np.linspace(-75, -74, 21)
    return [np.c_[x, np.full(21, 38.5)], np.c_[x, np.full(21, 38.6)], np.c_[x, np.full(21, 39.5)]]


def shift(dlon):
    a = _merc([[-75, 38.5], [-75 + dlon, 38.5]])
    return {"dx": float(a[1, 0] - a[0, 0]), "dy": 0.0}


def test_group_on_two_lines_moves_by_one_shift_and_one_undo():
    P = lines()
    st, lid = _lines_state(P, [False] * 3)
    L = st.layers[lid]
    r = st.vector_select({"id": lid, "polygon": box(-74.72, 38.4, -74.43, 38.7)})
    assert r["selected"] == 12 and r["lines"] == 2
    sel = {k: v.copy() for k, v in L._selection.items()}
    r = st.vector_edit({"id": lid, "op": "move_selection", **shift(0.01)})
    assert r["ok"] and r["selected"] == 12 and r["crossings"] == []
    for k in range(3):
        want = P[k].copy()
        if k in sel:
            want[sel[k], 0] += 0.01
        assert np.allclose(L.parts[k], want, atol=1e-10)
        rest = np.setdiff1d(np.arange(21), sel.get(k, []))
        assert np.array_equal(L.parts[k][rest], P[k][rest])           # the others are untouched, to the bit
    st.vector_edit({"id": lid, "op": "undo"})
    assert all(np.array_equal(a, b) for a, b in zip(L.parts, P)) and st._n_selected(L) == 0


def test_add_and_remove_from_the_selection():
    st, lid = _lines_state(lines(), [False] * 3)
    st.vector_select({"id": lid, "polygon": box(-75.1, 38.4, -74.78, 38.55)})
    a = st.vector_select({"id": lid, "polygon": box(-75.1, 38.55, -74.78, 38.7), "mode": "add"})["selected"]
    b = st.vector_select({"id": lid, "polygon": box(-75.1, 38.4, -74.98, 38.7), "mode": "remove"})["selected"]
    assert (a, b) == (10, 8)
    assert st.vector_select({"id": lid, "part": 2, "index": 0, "mode": "add"})["selected"] == 9
    assert st.vector_select({"id": lid, "clear": True})["selected"] == 0
    assert not st.vector_edit({"id": lid, "op": "move_selection", "dx": 1e-5, "dy": 0})["ok"]


def test_ring_with_its_first_point_repeated_stays_closed():
    t = np.linspace(0, 2 * np.pi, 21)
    ring = np.c_[-75 + 0.1 * np.cos(t), 38 + 0.1 * np.sin(t)]
    ring[-1] = ring[0]
    st, lid = _lines_state([ring], [True])
    L = st.layers[lid]
    assert st.vector_select({"id": lid, "part": 0, "index": 0})["selected"] == 1
    st.vector_edit({"id": lid, "op": "move_selection", **shift(0.02)})
    q = L.parts[0]
    assert np.array_equal(q[0], q[-1]) and abs(q[0, 0] - ring[0, 0] - 0.02) < 1e-10 and np.array_equal(q[1:-1], ring[1:-1])
    st.vector_edit({"id": lid, "op": "delete_selection"})
    q = L.parts[0]
    assert len(q) == 20 and np.array_equal(q[0], q[-1]) and L.closed[0] and np.array_equal(q[0], ring[1])


def test_crossings_made_by_the_move_are_reported():
    P = [np.array([[-75.0, 38.0], [-74.9, 38.0], [-74.8, 38.0]]), np.array([[-75.0, 38.05], [-74.8, 38.05]]),
         np.array([[-74.99, 37.99], [-74.99, 38.01]])]                # the third crosses the first already
    st, lid = _lines_state(P, [False] * 3)
    st.vector_select({"id": lid, "part": 0, "index": 1})
    d = _merc([[-74.9, 38.0], [-74.9, 38.1]])
    r = st.vector_edit({"id": lid, "op": "move_selection", "dx": 0.0, "dy": float(d[1, 1] - d[0, 1])})
    assert r["ok"] and "cross" in r["message"]
    X = np.array(r["crossings"])
    y = _merc([[-75, 38.05]])[0, 1]
    assert (np.abs(X[:, 1] - y) < 1e-6).sum() == 2


def test_two_lines_that_cross_and_move_together_are_not_reported():
    P = [np.array([[-75.0, 38.0], [-74.8, 38.0]]), np.array([[-74.9, 37.9], [-74.9, 38.1]])]
    st, lid = _lines_state(P, [False] * 2)
    st.vector_select({"id": lid, "polygon": box(-76, 37, -74, 39)})
    assert st.vector_edit({"id": lid, "op": "move_selection", **shift(0.05)})["crossings"] == []


def test_extend_and_insert():
    P = lines()[:1]
    st, lid = _lines_state(P, [False])
    L = st.layers[lid]
    m = _merc([[-73.95, 38.5], [-73.9, 38.5], [-75.05, 38.5]])
    for p, end in zip(m, ("last", "last", "first")):
        assert st.vector_edit({"id": lid, "op": "extend", "part": 0, "end": end, "x": p[0], "y": p[1]})["ok"]
    assert len(L.parts[0]) == 24 and np.allclose(L.parts[0][[0, -2, -1], 0], [-75.05, -73.95, -73.9])
    ring = np.array([[-75, 38], [-74, 38], [-74, 39.0]])
    st, lid = _lines_state([ring], [True])
    p = _merc([[-74.5, 38.5]])[0]
    assert not st.vector_edit({"id": lid, "op": "extend", "part": 0, "end": "last", "x": p[0], "y": p[1]})["ok"]
    st.vector_edit({"id": lid, "op": "insert", "part": 0, "index": 2, "x": p[0], "y": p[1]})      # the closing line
    assert len(st.layers[lid].parts[0]) == 4 and st.layers[lid].closed[0] and np.allclose(st.layers[lid].parts[0][3], [-74.5, 38.5])


def test_large_layer_selects_points_beyond_the_view_limit():
    x = np.linspace(-80, -70, 200_000)
    st, lid = _lines_state([np.c_[x, 38 + 0.1 * np.sin(x * 50)]], [False])
    assert st.vector_select({"id": lid, "polygon": box(-81, 37, -69, 39)})["selected"] == 200_000
    r = st.vector_edit({"id": lid, "op": "move_selection", **shift(0.01)})
    assert r["ok"] and r["crossings"] == []


def test_a_drawn_outline_keeps_its_layer_when_shaped_again():
    from oceanmeshstudio.crs import lonlat_to_merc
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    ring = lambda x1: lonlat_to_merc(np.array([-75, x1, x1, -75.0]), np.array([38, 38, 38.5, 38.5])).tolist()
    r = st.layer_from_polygon({"coords": ring(-74.5), "role": "domain", "name": "bay"})
    i = r["id"]
    first = np.array(st.layers[i].parts[0])
    a = st.vector_edit({"id": i, "op": "outline", "part": 0, "coords": ring(-74.2)})
    L = st.layers[i]
    assert a["ok"] and a["info"]["geom"] == 1 and a["info"]["name"] == "bay" and not getattr(L, "edited", False)
    assert L.closed == [True] and len(L.parts[0]) == 5 and np.isclose(L.parts[0][:, 0].max(), -74.2) and np.allclose(L.parts[0][0], L.parts[0][-1])
    assert a["info"]["merc_bbox"][2] > r["merc_bbox"][2]
    assert not st.vector_edit({"id": i, "op": "outline", "part": 0, "coords": ring(-74.2)[:2]})["ok"]
    u = st.vector_edit({"id": i, "op": "undo", "outline": True})
    assert u["info"]["geom"] == 0 and np.array_equal(st.layers[i].parts[0], first) and u["info"]["name"] == "bay"
