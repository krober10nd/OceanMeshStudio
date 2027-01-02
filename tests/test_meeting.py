"""Constraint lines that share nodes where they meet, what is kept of them, and when generation stops."""
import math

import numpy as np
import pytest
from test_front import BOX, bay, star

from oceanmeshstudio import constraints as CN
from oceanmeshstudio import meshgen as MG
from oceanmeshstudio import regular as RG
from oceanmeshstudio.constraints import build_constraints, check_set
from oceanmeshstudio.edgefx import build_size


def ray(at, deg, L=0.06, n=60):
    s = np.linspace(0, L, n)[:, None]
    a = math.radians(deg)
    return np.asarray(at) + s * [math.cos(a) / math.cos(math.radians(at[1])), math.sin(a)]


def winding(k, seed):
    r, out = np.random.default_rng(seed), []
    s = np.linspace(-0.1, 0.1, 80)
    for _ in range(k):
        c, th = np.array([r.uniform(-70.5, -69.5), r.uniform(39.65, 40.35)]), r.uniform(0, 6.28) + 18 * s * r.uniform(-2, 2)
        out.append(c + 0.0025 * np.c_[np.cumsum(np.cos(th)), np.cumsum(np.sin(th))])
    return out


def built(lines, how="share", **kw):
    D = bay([star()], h0=300, max_el=1200, lines=lines)
    S = build_size(D)
    return D, S, build_constraints(D, S, meeting=how, **kw)


def degrees(cs):
    return np.bincount(cs.segs.ravel(), minlength=len(cs.points))


@pytest.mark.parametrize("angle", [15, 25, 40, 60, 90])
def test_a_tributary_reaches_its_river(angle):
    at = (-70.35, 39.85)
    D, S, cs = built([ray(at, 0), ray(at, 180), ray(at, angle)])
    d = degrees(cs)
    assert (d == 3).sum() == 1 and (d == 1).sum() == 3 and cs.stats["chains"] == 1 and not check_set(cs)["cross"].any()
    assert cs.stats["length_kept"] > 0.93 * cs.stats["length"]
    e = cs.points[cs.segs[:, 0]] - cs.points[cs.segs[:, 1]]
    assert 0.5 < (np.hypot(*e.T) / S(cs.points[cs.segs[:, 0]])).min()
    m = MG.generate(D, S, constraints=cs, clean=False)
    assert m.constraint_edges_present().all() and len(m.constraints) == len(cs.segs)
    apart = built([ray(at, 0), ray(at, 180), ray(at, angle)], "apart")[2]
    assert (degrees(apart) < 3).all()                             # as it was: the tributary stops short of the river


def test_many_crossings():
    D, S, cs = built(winding(60, 3))
    apart = build_constraints(D, S, meeting="apart")
    share = lambda c: c.stats["length_kept"] / c.stats["length"]
    assert share(cs) > 0.95 > share(apart) and not check_set(cs)["cross"].any() and (degrees(cs) >= 3).sum() > 40
    got = {}
    for name, c, init in (("now", cs, "front"), ("was", apart, "random")):
        m = MG.generate(D, S, constraints=c, clean=False, init=init)
        m, _ = RG.finish(m, D, S, short=RG.SHORT if init == "front" else 0)
        assert m.constraint_edges_present().all()
        P = D.from_lonlat(m.xy)[m.tri]
        L = np.stack([np.hypot(*(P[:, (i + 1) % 3] - P[:, (i + 2) % 3]).T) for i in range(3)], 1)
        cos = np.stack([(L[:, (i + 1) % 3] ** 2 + L[:, (i + 2) % 3] ** 2 - L[:, i] ** 2) / (2 * L[:, (i + 1) % 3] * L[:, (i + 2) % 3]) for i in range(3)], 1)
        got[name] = int((cos.max(axis=1) > math.cos(math.radians(30))).sum())
    assert got["now"] <= got["was"], got


def test_side_by_side():
    """Two lines a third of an element apart, which then part."""
    x = np.linspace(-70.5, -70.2, 200)
    a = np.c_[x, np.full(200, 39.75)]
    b = np.c_[x, 39.75 + 0.0008 + np.clip(x + 70.35, 0, None) * 0.5]
    D, S, cs = built([a, b])
    d = degrees(cs)
    assert (d == 3).sum() == 1 and (d == 1).sum() == 3 and not check_set(cs, D, S)["cross"].any()
    P = cs.points
    from scipy.spatial import cKDTree
    assert (cKDTree(P).query(P, k=2)[0][:, 1] / S(P)).min() > 0.5
    west = D.to_lonlat(P)[:, 0] < -70.36
    assert np.ptp(P[west][:, 1]) < 100                             # one line of nodes there


def test_a_line_that_comes_back_to_itself():
    t = np.linspace(0, 4 * np.pi, 800)
    r = 0.004 + 0.004 * t                                           # a spiral, one or two elements between its turns, and a line that crosses itself
    spiral = np.c_[-70.35 + r * np.cos(t), 39.85 + 0.8 * r * np.sin(t)]
    eight = np.c_[-69.65 + 0.02 * np.sin(t[:400]), 39.85 + 0.02 * np.sin(2 * t[:400])]
    D, S, cs = built([spiral, eight])
    assert not check_set(cs)["cross"].any() and cs.stats["length_kept"] > 0.9 * cs.stats["length"]
    m = MG.generate(D, S, constraints=cs, clean=False)
    assert m.constraint_edges_present().all()


def test_lines_that_meet_nothing_are_as_before():
    """And with cleaning off neither is done."""
    y = np.linspace(39.68, 39.78, 4)
    lines = [np.c_[np.linspace(-70.5, -69.5, 100), np.full(100, v)] for v in y]
    a, b = built(lines)[2], built(lines, "apart")[2]
    assert all(np.array_equal(getattr(a, k), getattr(b, k)) for k in ("points", "segs", "chain", "fate")) and a.stats == b.stats
    crossed = winding(20, 1)
    a, b = built(crossed, clean=False)[2], built(crossed, "apart", clean=False)[2]
    assert np.array_equal(a.points, b.points) and np.array_equal(a.segs, b.segs)


def test_fates_and_layers_add_up():
    D, S, cs = built(winding(60, 3))
    n = np.bincount(cs.fate, minlength=len(CN.FATES))
    row, = cs.per_layer
    assert CN.FATES[5] == "shared" and n.sum() == len(cs.all_points) == row["points"] and row["shared"] == n[5] == cs.stats["shared"] > 50
    assert {f for f, _, _ in CN.fate_pieces(cs)} <= set(range(6))


def test_length_kept_by_hand():
    X = np.c_[np.arange(0.5, 10), np.zeros(10)]
    asked = X, np.ones(10), np.full(10, 1.0)
    A, B = np.array([[0.0, 0.3], [4, 2]]), np.array([[4.0, 0.3], [10, 2]])
    assert CN.length_kept(asked, A, B) == (10.0, 4.0) and CN.length_kept(asked, A[:0], B[:0]) == (10.0, 0.0)
    assert CN.check_kept(asked, A, B, lost=0.6) == (10.0, 4.0)
    with pytest.raises(CN.ConstraintsLost, match="60% of the length"):
        CN.check_kept(asked, A, B)
    with pytest.raises(CN.ConstraintsLost, match="3 of 4 fixed points"):
        CN.check_kept(asked, A, B, 0.6, (4, 1))


def test_generation_stops_only_when_more_than_half_is_lost():
    y = np.arange(39.66, 39.80, 0.0011)                             # contours 120 m apart, elements of 300 m and more
    dense = [np.c_[np.linspace(-70.5, -69.5, 200), np.full(200, v)] for v in y]
    D, S, cs = built(dense, "apart")
    assert cs.stats["length_kept"] < 0.75 * cs.stats["length"]
    share = 1 - cs.stats["length_kept"] / cs.stats["length"]
    its = []
    with pytest.raises(CN.ConstraintsLost, match="constraint lines"):
        MG.generate(D, S, constraints=cs, lost=share - 0.02, on_front=its.append)
    assert not its                                                  # before any meshing
    m = MG.generate(D, S, constraints=cs, lost=share + 0.02, itmax=5)
    assert m.n_nodes > 1000
    out = [np.array([BOX[0] - 1, BOX[1] - [0, 1]])]                 # a line over land or outside counts for nothing
    D, S, cs = built(winding(5, 1) + out)
    assert cs.stats["length_kept"] > 0.9 * cs.stats["length"]


def test_a_set_edited_by_hand_is_asked_for_as_it_is():
    D, S, cs = built(winding(30, 2))
    own = CN.make_set(cs.points, cs.segs, cs.h)
    X, w, h = CN.make_asked(own)
    assert own.asked is None and len(X) == len(cs.segs) and CN.length_kept((X, w, h), cs.points[cs.segs[:, 0]], cs.points[cs.segs[:, 1]])[1] == pytest.approx(w.sum())
