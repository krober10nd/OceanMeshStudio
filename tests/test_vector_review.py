import numpy as np

from oceanmeshstudio.vectors import _area, _metric, _remove_self_loops, fix_lines


def test_closed_self_loop_fix_keeps_larger_area_not_more_vertices():
    small = 1e-5
    large = 1e-2
    ring = np.array([
        [-small, -small],
        [large, large],
        [large, 0],
        [-small, small],
        [-small, small / 2],
        [-small, 0],
        [-small, -small / 2],
    ])

    fixed, cut = _remove_self_loops(ring, True)

    assert cut == 1
    assert abs(_area(_metric([fixed])[0])) > 1e5
    assert len(fixed) == 3


def test_open_self_loop_fix_always_removes_inner_path():
    line = np.array([
        [-2.0, -1.0],
        [-1.0, -1.0],
        [1.0, 1.0],
        [2.0, 1.0],
        [2.0, -1.0],
        [0.5, -1.0],
        [1.0, -1.0],
        [-1.0, 1.0],
    ])

    fixed, cut = _remove_self_loops(line, False)

    assert cut == 1
    assert len(fixed) == 4


def test_empty_fix_kinds_means_no_fixes():
    parts = [
        np.array([[0.0, 0.0], [0.01, 0.0]]),
        np.array([[0.010001, 0.0], [0.02, 0.0]]),
    ]

    fixed, closed, done = fix_lines(parts, [False, False], kinds=[])

    assert done == {}
    assert closed == [False, False]
    assert len(fixed) == len(parts)
    for actual, expected in zip(fixed, parts):
        np.testing.assert_array_equal(actual, expected)
