"""Which side of a line a point lies on, and whether it lies in a circle, decided as exact arithmetic would.

The sum that answers is small when a point is nearly on the line or the circle, and rounding can then turn its sign.  Shewchuk (1997)
showed how large the rounding can be at most.  So the sum is worked out as usual together with that bound, and only where the bound is
larger than the sum, for very few points, is it worked out again without rounding: for a line from the exact halves of the products
(Dekker 1971) added up by math.fsum, for a circle with fractions.

    side(p, a, b, c)            # numbers of points; > 0: c lies to the left of the line from a to b, 0: on it
    in_circle(p, a, b, c, d)    # > 0: d lies in the circle through a, b, c (counter-clockwise), 0: on it

Only the sign of the answers is exact.

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np

_E = 2.0 ** -53
_LINE = (3.0 + 16.0 * _E) * _E                    # Shewchuk's bounds, as parts of the sum of the sizes of the terms
_CIRCLE = (10.0 + 96.0 * _E) * _E
_SPLIT = 2.0 ** 27 + 1.0


def _product(x, y):
    """x * y as two numbers whose sum is exact."""
    z = x * y
    u, v = _SPLIT * x, _SPLIT * y
    xh, yh = u - (u - x), v - (v - y)
    xl, yl = x - xh, y - yh
    return z, ((xh * yh - z) + xh * yl + xl * yh) + xl * yl


def side(p, a, b, c):
    A, B, C = p.take(a, axis=0), p.take(b, axis=0), p.take(c, axis=0)
    l, r = (A[:, 0] - C[:, 0]) * (B[:, 1] - C[:, 1]), (A[:, 1] - C[:, 1]) * (B[:, 0] - C[:, 0])
    s = l - r
    near = np.flatnonzero(np.abs(s) <= _LINE * (np.abs(l) + np.abs(r)))
    if len(near):
        (ax, ay), (bx, by), (cx, cy) = A[near].T, B[near].T, C[near].T
        parts = [_product(ax, by), _product(-ay, bx), _product(bx, cy), _product(-by, cx), _product(cx, ay), _product(-cy, ax)]
        s[near] = [math.fsum(row) for row in np.stack([x for q in parts for x in q], axis=1).tolist()]
    return s


def in_circle(p, a, b, c, d):
    D = p.take(d, axis=0)
    (ax, ay), (bx, by), (cx, cy) = ((p.take(i, axis=0) - D).T for i in (a, b, c))
    a2, b2, c2 = ax * ax + ay * ay, bx * bx + by * by, cx * cx + cy * cy
    u = (bx * cy, cx * by, cx * ay, ax * cy, ax * by, bx * ay)
    s = a2 * (u[0] - u[1]) + b2 * (u[2] - u[3]) + c2 * (u[4] - u[5])
    u = [np.abs(x) for x in u]
    near = np.flatnonzero(np.abs(s) <= _CIRCLE * (a2 * (u[0] + u[1]) + b2 * (u[2] + u[3]) + c2 * (u[4] + u[5])))
    for i in near.tolist():
        dx, dy = (Fraction(v) for v in p[d[i]].tolist())
        q = [(Fraction(x) - dx, Fraction(y) - dy) for x, y in (p[a[i]].tolist(), p[b[i]].tolist(), p[c[i]].tolist())]
        m = [x * x + y * y for x, y in q]
        w = lambda i, j: q[i][0] * q[j][1] - q[j][0] * q[i][1]
        e = m[0] * w(1, 2) + m[1] * w(2, 0) + m[2] * w(0, 1)
        s[i] = float((e > 0) - (e < 0))
    return s
