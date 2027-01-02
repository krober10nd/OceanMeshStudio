"""Very many constraints: everything is kept, and lines that end at the shoreline leave room for an element."""
import importlib.util
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from test_front import bay, star

from oceanmeshstudio import meshgen as MG
from oceanmeshstudio import regular as RG
from oceanmeshstudio.constraints import build_constraints
from oceanmeshstudio.edgefx import build_size
from oceanmeshstudio.meeting import ROOM, short_of_shore
from oceanmeshstudio.pipeline import mend_worst

_spec = importlib.util.spec_from_file_location("constraints_at_scale", Path(__file__).parents[1] / "docs" / "tools" / "constraints_at_scale.py")
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)


def test_a_hundred_thousand_constraint_points():
    """Without evening out, which changes no constraint; a million by hand: docs/tools/constraints_at_scale.py."""
    D, one, h = C.domain(88_000)
    S = build_size(D)
    cs = build_constraints(D, S)
    want = np.vstack([cs.points, D.from_lonlat(one)])
    assert len(want) > 100_000 and cs.stats["length_kept"] > 0.999 * cs.stats["length"]
    m = MG.generate(D, S, constraints=cs, pfix=one, itmax=5)
    P = D.from_lonlat(m.xy)
    assert m.constraint_edges_present().all() and len(m.constraints) == len(cs.segs)
    assert cKDTree(P).query(want)[0].max() < 1e-6 * h and int(m.fixed.sum()) == len(want)
    assert np.percentile(np.abs(MG._quality(P, m.tri))[m.fixed[m.tri].any(axis=1)], 1) > 0.75


def test_where_a_line_stops():
    x = np.c_[np.arange(0, 5, 0.1), np.zeros(50)]
    d, h = -(x[:, 0] + 0.5), np.ones(50)                    # the shore half a size before the first point
    a, b = short_of_shore(x, d, h, True, False)
    assert b == 50 and abs(-d[a] - ROOM) < 0.1 and short_of_shore(x, d, h, False, False) == (0, 50)
    assert short_of_shore(x[::-1], d[::-1], h, False, True) == (0, 50 - a)
    assert short_of_shore(x, np.full(50, -0.6), h, True, True) == (0, 50)                    # alongside the shore: it stays
    slow = -(0.5 + 0.1 * x[:, 0])
    assert short_of_shore(x, slow, h, True, False) == (0, 50)                                # it would take too much of the line


def test_lines_that_end_at_the_shoreline(tmp_path):
    w = np.linspace(0, 2 * np.pi, 48, endpoint=False) + 0.03
    lines = [np.c_[-70 + np.linspace(0.02, 0.3, 200) * np.cos(a), 40 + np.linspace(0.02, 0.3, 200) * np.sin(a)] for a in w]          # from inside the island out to sea
    D = bay([star(wild=0.3)], lines=lines, dis=0.05)
    S = build_size(D)
    for meeting in ("share", "apart"):
        cs = build_constraints(D, S, meeting=meeting)
        ends = np.flatnonzero(np.bincount(cs.segs.ravel(), minlength=len(cs.points)) == 1)
        gap = -D.sdf(cs.points[ends]) / S(cs.points[ends])
        assert len(ends) >= 48 and gap.min() > ROOM - 0.1 and np.median(np.sort(gap)[:48]) < 1.9, meeting
        m = MG.generate(D, S, constraints=cs)
        m = mend_worst(RG.finish(m, D, S, short=RG.SHORT)[0])
        P = D.from_lonlat(m.xy)
        a = P[m.tri]
        v, w_ = a[:, [1, 2, 0]] - a, a[:, [2, 0, 1]] - a
        angle = np.degrees(np.abs(np.arctan2(v[..., 0] * w_[..., 1] - v[..., 1] * w_[..., 0], (v * w_).sum(-1)))).min(axis=1)
        assert m.constraint_edges_present().all() and (angle < 26).sum() == 0, (meeting, np.sort(angle)[:5])      # (22 when they ended half an element before it; 27.9 to 28.9 now, by the scipy)
