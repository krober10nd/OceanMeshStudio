"""Exact side and circle tests, and points put into a kept triangulation."""
from fractions import Fraction as Fr

import numpy as np

from oceanmeshstudio import exact
from oceanmeshstudio.delaunay import KeptDelaunay, inverted, neighbours, triangulate


def _side(a, b, c):
    a, b, c = ([Fr(x) for x in q] for q in (a, b, c))
    e = (a[0] - c[0]) * (b[1] - c[1]) - (a[1] - c[1]) * (b[0] - c[0])
    return (e > 0) - (e < 0)


def _circle(a, b, c, d):
    q = [[Fr(x) - Fr(y) for x, y in zip(z, d)] for z in (a, b, c)]
    m = [x * x + y * y for x, y in q]
    w = lambda i, j: q[i][0] * q[j][1] - q[j][0] * q[i][1]
    e = m[0] * w(1, 2) + m[1] * w(2, 0) + m[2] * w(0, 1)
    return (e > 0) - (e < 0)


def test_side_is_exact_for_points_on_edges_far_from_the_origin():
    r = np.random.default_rng(0)
    n = 20_000
    a = r.uniform(-1e6, 1e6, (n, 2))
    b = a + r.uniform(-3e3, 3e3, (n, 2))
    p = np.vstack([a, b, a + r.uniform(0, 1, (n, 1)) * (b - a)])
    i = np.arange(3 * n).reshape(3, n)
    s = np.sign(exact.side(p, *i))
    want = np.array([_side(*x) for x in p[i.T].tolist()])
    assert np.array_equal(s, want)
    A, B, C = p[i]
    plain = np.sign((B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (B[:, 1] - A[:, 1]) * (C[:, 0] - A[:, 0]))
    assert (plain != want).any()                                  # so it was worth it
    assert np.array_equal(np.sign(exact.side(p, i[1], i[2], i[0])), want) and np.array_equal(np.sign(exact.side(p, i[1], i[0], i[2])), -want)


def test_circle_is_exact_on_a_grid_and_near_circles():
    r = np.random.default_rng(1)
    g = np.stack(np.meshgrid(np.arange(40.0), np.arange(40.0)), -1).reshape(-1, 2) * 0.1 + 5e5
    i = r.integers(0, len(g), (4000, 4))
    ang = np.sort(r.uniform(0, 2 * np.pi, (1000, 4)), axis=1)[:, [0, 1, 2, 3]]
    c = 1e4 * r.normal(size=(1000, 1, 2)) + 300 * np.stack([np.cos(ang), np.sin(ang)], -1)          # four points of one circle, rounded
    p, j = np.vstack([g, c.reshape(-1, 2)]), len(g) + np.arange(4000).reshape(-1, 4)
    for k in (i, j):
        k = k[np.array([_side(*x[:3]) > 0 for x in p[k].tolist()])]
        assert np.array_equal(np.sign(exact.in_circle(p, *k.T)), [_circle(*x) for x in p[k].tolist()])


def _same(p, T):
    """Same triangles as from scratch, where no four points lie on one circle."""
    key = lambda t: np.unique(np.sort(t, axis=1), axis=0)
    return np.array_equal(key(T.tri), key(triangulate(p)))


def test_insert_gives_the_triangulation_from_scratch():
    r = np.random.default_rng(2)
    p = np.vstack([[0, 0], [1, 0], [1, 1], [0, 1], r.random((60, 2)) ** 2])
    T, put = KeptDelaunay(p, exact=True), 0
    new = r.random((9000, 2)) ** 2                                # dense towards one corner
    while len(new):
        p, went = T.insert(p, new[:1500], np.zeros(min(1500, len(new)), int))
        put += int(went.sum())
        new = np.vstack([new[:1500][~went], new[1500:]])
        assert went.any() and T.n == len(p)
    assert put == 9000 and T.rebuilds == 1 and _same(p, T) and not len(inverted(p, T.tri))
    assert np.array_equal(T.nb, neighbours(T.tri, len(p))) and T.check(p) == (True, 0)


def test_insert_leaves_out_points_on_edges_outside_and_doubles():
    p = np.array([[0.0, 0], [2, 0], [2, 2], [0, 2]])
    T = KeptDelaunay(p, exact=True)
    d = T.tri[0]
    shared = [k for k in range(3) if T.nb[0, k] >= 0][0]
    mid = 0.5 * (p[d[shared]] + p[d[(shared + 1) % 3]])           # on the diagonal
    q, went = T.insert(p, np.array([mid, [3.0, 1.0], [0.0, 0.0], p[d].mean(0), p[d].mean(0) + 0.01]), [0, 0, 0, 0, 0])
    assert went.tolist() == [False, False, False, True, False] and len(q) == 5 and len(T.tri) == 4 and T.check(q) == (True, 0)


def test_square_grids_end():
    """All ties: flips stop, and nothing is turned over."""
    x, y = np.meshgrid(np.arange(30.0), np.arange(30.0))
    left, p = np.c_[x.ravel(), y.ravel()] * 0.1, np.array([[-1.0, -1.3], [5, -1], [5.2, 5], [-1, 5.1]])
    T = KeptDelaunay(p, exact=True)
    area = lambda: 0.5 * np.array([exact.side(p, *T.tri.T)]).sum()
    whole = area()
    for _ in range(4000):
        p, went = T.insert(p, left, np.zeros(len(left), int))
        if not went.any():
            break
        left = left[~went]
    # (what is left lies on edges)
    assert len(p) > 600 and T.check(p) == (True, 0) and not len(inverted(p, T.tri)) and abs(area() - whole) < 1e-9
