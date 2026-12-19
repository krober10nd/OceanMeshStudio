"""Contours of a gridded field (marching squares), for shorelines and floodplain limits taken from an
elevation model, as OceanMesh2D's geodata does when no shoreline file is given.

    segs = contour_segments(Z, level, x0, y0, dx)      # (m, 2, 2) segments, vectorized
    lines = link_segments(segs)                        # polylines; closed ones repeat their first point

Author: Keith Roberts.
"""
from __future__ import annotations

import numpy as np


def contour_segments(Z, level, x0=0.0, y0=0.0, dx=1.0):
    """Segments of the contour Z = level on a grid with Z[i, j] at (x0 + j dx, y0 + i dx).  NaN cells are
    treated as above the level (land), so contours close along missing data."""
    A = np.where(np.isfinite(Z), Z - level, np.inf) >= 0          # True: at or above the level
    F = np.where(np.isfinite(Z), Z - level, 1e30)
    a, b, c, d = A[:-1, :-1], A[:-1, 1:], A[1:, 1:], A[1:, :-1]   # corners: (i,j) (i,j+1) (i+1,j+1) (i+1,j)
    case = a * 1 + b * 2 + c * 4 + d * 8
    ii, jj = np.nonzero((case != 0) & (case != 15))
    if len(ii) == 0:
        return np.zeros((0, 2, 2))
    cs = case[ii, jj]
    fa, fb, fc, fd = F[ii, jj], F[ii, jj + 1], F[ii + 1, jj + 1], F[ii + 1, jj]

    def cross(f1, f2):
        den = f1 - f2
        return np.clip(np.where(np.abs(den) > 1e-300, f1 / np.where(den == 0, 1, den), 0.5), 0, 1)

    # crossing points on the four cell sides, in (col, row) units: bottom (a-b), right (b-c), top (d-c), left (a-d)
    E = {
        0: np.c_[jj + cross(fa, fb), ii.astype(float)],
        1: np.c_[jj + 1.0, ii + cross(fb, fc)],
        2: np.c_[jj + cross(fd, fc), ii + 1.0],
        3: np.c_[jj.astype(float), ii + cross(fa, fd)],
    }
    # sides joined for each case (saddles 5 and 10 split by the cell mean)
    table = {1: [(0, 3)], 2: [(0, 1)], 3: [(1, 3)], 4: [(1, 2)], 6: [(0, 2)], 7: [(2, 3)], 8: [(2, 3)],
             9: [(0, 2)], 11: [(1, 2)], 12: [(1, 3)], 13: [(0, 1)], 14: [(0, 3)]}
    out = []
    for k, pairs in table.items():
        sel = cs == k
        if sel.any():
            for s1, s2 in pairs:
                out.append(np.stack([E[s1][sel], E[s2][sel]], axis=1))
    mean = (fa + fb + fc + fd) / 4
    isolate_bd, isolate_ac = [(0, 1), (2, 3)], [(0, 3), (1, 2)]
    for k in (5, 10):
        for hi in (True, False):
            sel = (cs == k) & ((mean >= 0) == hi)
            if not sel.any():
                continue
            # case 5: a, c above; a high centre joins them, so b and d are cut off (and vice versa)
            pairs = (isolate_bd if hi else isolate_ac) if k == 5 else (isolate_ac if hi else isolate_bd)
            for s1, s2 in pairs:
                out.append(np.stack([E[s1][sel], E[s2][sel]], axis=1))
    segs = np.concatenate(out)
    segs = segs * dx
    segs[..., 0] += x0
    segs[..., 1] += y0
    return segs


def link_segments(segs, tol=None):
    """Join segments sharing end points into polylines."""
    if len(segs) == 0:
        return []
    tol = tol or 1e-9 * (np.abs(segs).max() + 1)
    pts = segs.reshape(-1, 2)
    key = np.round(pts / tol).astype(np.int64)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.reshape(-1, 2)
    n = inv.max() + 1
    adj = [[] for _ in range(n)]
    for s, (u, v) in enumerate(inv):
        adj[u].append(s)
        adj[v].append(s)
    coords = np.zeros((n, 2))
    coords[inv[:, 0]] = segs[:, 0]
    coords[inv[:, 1]] = segs[:, 1]
    used = np.zeros(len(segs), bool)
    lines = []
    # start from line ends (vertices with one segment) first, then the remaining loops
    starts = [v for v in range(n) if len(adj[v]) == 1] + list(range(n))
    for v0 in starts:
        for s0 in adj[v0]:
            if used[s0]:
                continue
            path, v, s = [v0], v0, s0
            while s is not None:
                used[s] = True
                u = inv[s, 1] if inv[s, 0] == v else inv[s, 0]
                path.append(u)
                v = u
                s = next((t for t in adj[v] if not used[t]), None)
            lines.append(coords[path])
    return lines
