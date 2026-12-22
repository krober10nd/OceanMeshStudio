"""Checking and fixing vector data (shorelines, outlines, lines) before meshing.

A check reports what makes a layer unsafe or wasteful to mesh, with where each problem is, and the fixes
make a corrected copy.  Distances are in metres (longitude scaled by the cosine of latitude), so they can be
compared with a nest's h0.  Works on the parts of a geodata.LineLayer (longitude/latitude arrays).

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from .cancel import check as _stop_check

M_PER_DEG = 111_195.0

# kind -> (severity, label, what the fix does or None)
CHECKS = {
    "crossing_self": ("error", "line crosses itself", "removes the smaller loop"),
    "crossing_other": ("error", "lines cross each other", None),
    "duplicate": ("warning", "part repeated", "removes the copy"),
    "not_closed": ("warning", "ring nearly closed but open", "closes it"),
    "gap": ("warning", "gap between line ends", "joins the two lines"),
    "spike": ("warning", "spike (the line turns back)", "removes the spike's point"),
    "repeat": ("info", "repeated point", "removes it"),
    "degenerate": ("warning", "part with too few points", "removes it"),
    "speck": ("info", "polygon smaller than (4 h0)^2 (left out when meshing)", "removes it"),
    "sliver": ("warning", "polygon narrower than h0/2 on average", None),
}


@dataclass
class VectorIssue:
    kind: str
    part: int
    index: int                       # vertex (or segment) index within the part; -1 for the whole part
    lon: float
    lat: float
    value: float = float("nan")      # a size in metres, an angle in degrees..., by kind
    other: int = -1                  # the other part (crossings, gaps, duplicates)

    def as_dict(self):
        sev, label, fix = CHECKS[self.kind]
        return {"kind": self.kind, "severity": sev, "label": label, "fix": fix, "part": self.part, "index": self.index,
                "lon": self.lon, "lat": self.lat, "value": None if not np.isfinite(self.value) else float(self.value),
                "other": self.other}


@dataclass
class VectorReport:
    issues: list = field(default_factory=list)
    n_parts: int = 0
    n_vertices: int = 0
    h0: float = 0.0
    seconds: float = 0.0

    def counts(self):
        c = {}
        for i in self.issues:
            c[i.kind] = c.get(i.kind, 0) + 1
        return c

    def summary(self):
        c = self.counts()
        if not c:
            return f"{self.n_parts:,} parts, {self.n_vertices:,} points: nothing to fix for meshing at h0 = {self.h0:g} m."
        order = sorted(c, key=lambda k: (["error", "warning", "info"].index(CHECKS[k][0]), k))
        return (f"{self.n_parts:,} parts, {self.n_vertices:,} points: "
                + "; ".join(f"{c[k]:,} {CHECKS[k][1]}" for k in order))


def _lon0(parts):
    """A shared reference longitude for the parts (the middle of their longitudes)."""
    lons = [np.asarray(q, float)[:, 0] for q in parts if len(q)]
    return float(np.median(np.concatenate(lons))) if lons else 0.0


def _metric(parts, lon0=None):
    """Local metres for longitude/latitude, all parts in one frame: x is the longitude from a shared reference
    longitude lon0 (default: the middle of the parts' longitudes) scaled by cos(latitude), y the latitude.  Measured
    from a nearby reference, east-west distances are not sheared by the latitude (they would be if the absolute
    longitude were scaled); _unmetric is the inverse."""
    lon0 = _lon0(parts) if lon0 is None else lon0
    out = []
    for q in parts:
        q = np.asarray(q, float)[:, :2]
        out.append(np.c_[(q[:, 0] - lon0) * M_PER_DEG * np.cos(np.radians(q[:, 1])), q[:, 1] * M_PER_DEG])
    return out


def _unmetric(X, lon0):
    X = np.atleast_2d(np.asarray(X, float))
    lat = X[:, 1] / M_PER_DEG
    return np.c_[lon0 + X[:, 0] / (M_PER_DEG * np.cos(np.radians(lat))), lat]


def _dist_m(a, b):
    """Distance in metres between longitude/latitude points (equirectangular at their middle latitude)."""
    a, b = np.atleast_2d(a), np.atleast_2d(b)
    k = np.cos(np.radians(0.5 * (a[:, 1] + b[:, 1])))
    return M_PER_DEG * np.hypot((b[:, 0] - a[:, 0]) * k, b[:, 1] - a[:, 1])


def geometry_key(q, closed):
    """A key equal for the same line whichever end it starts from (and, for a ring, whichever point it starts at),
    and different for lines through the same points in another order or with another closure."""
    r = np.round(_ring(np.asarray(q, float)[:, :2], closed), 9)
    if not len(r):
        return (bool(closed), b"")
    cands = [r, r[::-1]]
    if closed and len(r) > 1:
        out = []
        for c in cands:
            first = np.lexsort(c.T[::-1])[0]
            starts = np.flatnonzero((c == c[first]).all(axis=1))
            out += [np.roll(c, -int(k), axis=0) for k in starts]
        cands = out
    return (bool(closed), min(c.tobytes() for c in cands))


def _ring(q, closed):
    """The vertices of a part without the repeated closing point, and whether it is closed."""
    q = np.asarray(q, float)
    if closed and len(q) > 1 and np.allclose(q[0], q[-1], rtol=0.0, atol=1e-12):
        q = q[:-1]
    return q


def _segments(parts, closed):
    """All segments: (A, B, part, index) with ring parts closed."""
    A, B, P, I = [], [], [], []
    for k, (q, c) in enumerate(zip(parts, closed)):
        q = _ring(q, c)
        if len(q) < 2:
            continue
        a = q
        b = np.roll(q, -1, axis=0) if c and len(q) > 2 else q[1:]
        a = a[:len(b)]
        A.append(a); B.append(b); P.append(np.full(len(b), k)); I.append(np.arange(len(b)))
    if not A:
        z = np.zeros((0, 2))
        return z, z, np.zeros(0, int), np.zeros(0, int)
    return np.vstack(A), np.vstack(B), np.concatenate(P), np.concatenate(I)


def _cross(A, B, C, D):
    """Proper or touching intersection of segments AB and CD (vectorised), and the crossing point."""
    r, s = B - A, D - C
    den = r[:, 0] * s[:, 1] - r[:, 1] * s[:, 0]
    qp = C - A
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (qp[:, 0] * s[:, 1] - qp[:, 1] * s[:, 0]) / den
        u = (qp[:, 0] * r[:, 1] - qp[:, 1] * r[:, 0]) / den
    eps = 1e-12
    scale = np.hypot(*r.T) * np.hypot(*s.T)
    hit = (np.abs(den) > 1e-12 * scale) & (t >= -eps) & (t <= 1 + eps) & (u >= -eps) & (u <= 1 + eps)
    X = A + np.clip(np.nan_to_num(t), 0, 1)[:, None] * r
    return hit, X


def segment_crossings(parts, closed, chunk=300_000):
    """Pairs of segments that cross: (i, j) indices into the segment list, the crossing points (in the
    coordinates given), and the segment table.  Neighbouring segments of one part (which share a point) are
    not crossings.  Candidates come from points sampled along every segment (k-d tree pairs); large inputs are
    split into strips (a segment reaching across a cut goes to both sides), to keep memory bounded."""
    A, B, P, I = _segments(parts, closed)
    n = len(A)
    if n < 2:
        return np.zeros((0, 2), int), np.zeros((0, 2)), (A, B, P, I)
    L = np.hypot(*(B - A).T)
    step = float(np.median(L[L > 0])) if (L > 0).any() else 1.0
    nseg = np.bincount(P, minlength=P.max() + 1)
    lo, hi = np.minimum(A, B), np.maximum(A, B)

    def core(idx):
        a, b = A[idx], B[idx]
        Li = L[idx]
        m = np.maximum(1, np.ceil(Li / (step / 2)).astype(np.int64))
        seg = np.repeat(np.arange(len(idx)), m + 1)
        off = np.arange(len(seg)) - np.repeat(np.cumsum(m + 1) - (m + 1), m + 1)
        t = off / np.repeat(m, m + 1)
        S = a[seg] + t[:, None] * (b - a)[seg]
        _stop_check()
        pr = cKDTree(S).query_pairs(step * 0.51, output_type="ndarray")
        del S
        if not len(pr):
            return np.zeros((0, 2), np.int64)
        ij = np.sort(np.c_[seg[pr[:, 0]], seg[pr[:, 1]]], axis=1)
        del pr
        ij = ij[ij[:, 0] != ij[:, 1]]
        ij = np.unique(ij, axis=0)
        return idx[ij]

    def split(idx, depth=0):
        if len(idx) <= chunk or depth > 30:
            return [core(idx)]
        ax = 0 if (hi[idx, 0].max() - lo[idx, 0].min()) >= (hi[idx, 1].max() - lo[idx, 1].min()) else 1
        cut = float(np.median(0.5 * (lo[idx, ax] + hi[idx, ax])))
        left, right = idx[lo[idx, ax] <= cut], idx[hi[idx, ax] >= cut]
        if len(left) == len(idx) or len(right) == len(idx):
            return [core(idx)]
        return split(left, depth + 1) + split(right, depth + 1)

    found = [x for x in split(np.arange(n)) if len(x)]
    if not found:
        return np.zeros((0, 2), int), np.zeros((0, 2)), (A, B, P, I)
    ij = np.unique(np.sort(np.vstack(found), axis=1), axis=0)
    # neighbours within one part share a point: not a crossing
    same = P[ij[:, 0]] == P[ij[:, 1]]
    di = np.abs(I[ij[:, 0]] - I[ij[:, 1]])
    ring = np.asarray([bool(c) for c in closed] + [False])[np.minimum(P[ij[:, 0]], len(closed))]
    wrap = (di == nseg[P[ij[:, 0]]] - 1) & ring          # first and last segments meet only on a ring
    ij = ij[~(same & ((di == 1) | wrap))]
    _stop_check()
    hit, X = _cross(A[ij[:, 0]], B[ij[:, 0]], A[ij[:, 1]], B[ij[:, 1]])
    return ij[hit], X[hit], (A, B, P, I)


def _area(q):
    x, y = q[:, 0], q[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def check_lines(parts, closed, h0=1000.0, gap=None):
    """Check line parts (longitude/latitude) for meshing at size h0 (metres).  `gap` is the largest distance at
    which line ends (or a ring's two ends) are taken as meant to meet; default h0."""
    import time
    t0 = time.time()
    gap = h0 if gap is None else float(gap)
    parts = [np.asarray(q, float)[:, :2] for q in parts]
    closed = [bool(c) for c in closed]
    rep = VectorReport(n_parts=len(parts), n_vertices=int(sum(len(q) for q in parts)), h0=float(h0))
    lon0 = _lon0(parts)
    met = _metric(parts, lon0)
    add = rep.issues.append
    # whole parts: too few points, nearly closed rings, specks, slivers, duplicates
    seen = {}
    for k, (q, m, c) in enumerate(zip(parts, met, closed)):
        if (c and len(_ring(q, c)) < 3) or len(q) < 2:
            add(VectorIssue("degenerate", k, -1, *(q[0] if len(q) else (np.nan, np.nan))))
            continue
        key = geometry_key(q, c)
        if key in seen:
            add(VectorIssue("duplicate", k, -1, *q[0], other=seen[key]))
            continue
        seen[key] = k
        if not c and len(q) >= 4:
            d = float(np.hypot(*(m[-1] - m[0])))
            length = float(np.hypot(*np.diff(m, axis=0).T).sum())
            if 0 < d <= gap and d < 0.25 * length:
                add(VectorIssue("not_closed", k, len(q) - 1, *q[-1], value=d))
        if c:
            r = _ring(m, True)
            a = abs(_area(r))
            per = float(np.hypot(*(np.roll(r, -1, axis=0) - r).T).sum())
            if a < (4 * h0) ** 2:
                add(VectorIssue("speck", k, -1, *q[0], value=math.sqrt(a)))
            elif per > 0 and 2 * a / per < h0 / 2:
                add(VectorIssue("sliver", k, -1, *q[int(np.argmin(q[:, 0]))], value=2 * a / per))
    # points: repeats and spikes
    for k, (q, m, c) in enumerate(zip(parts, met, closed)):
        r = _ring(m, c)
        if len(r) < 2:
            continue
        nxt = np.roll(r, -1, axis=0)
        d = np.hypot(*(nxt - r).T)
        rep_idx = np.flatnonzero(d < 1e-3) if c else np.flatnonzero(d[:-1] < 1e-3)
        for i in rep_idx:
            add(VectorIssue("repeat", k, int(i + 1) % len(r), *_ring(q, c)[int(i + 1) % len(r)]))
        if len(r) >= 3:
            prv = np.roll(r, 1, axis=0)
            u, v = prv - r, nxt - r
            nu, nv = np.hypot(*u.T), np.hypot(*v.T)
            ok = (nu > 1e-3) & (nv > 1e-3)
            cosang = np.where(ok, (u * v).sum(1) / np.maximum(nu * nv, 1e-300), -1)
            ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
            sp = np.flatnonzero(ok & (ang < 5.0))
            if not c:
                sp = sp[(sp > 0) & (sp < len(r) - 1)]
            for i in sp:
                add(VectorIssue("spike", k, int(i), *_ring(q, c)[i], value=float(ang[i])))
    _stop_check()
    # crossings, on the parts without repeated points (reported above) and leaving out copies and degenerate parts
    skip = {i.part for i in rep.issues if i.kind in ("duplicate", "degenerate")}
    cmet = []
    for k, (m, c) in enumerate(zip(met, closed)):
        if k in skip:
            cmet.append(m[:0]); continue
        r = _ring(m, c)
        if len(r) > 1:
            d = np.hypot(*np.diff(r, axis=0).T)
            r = r[np.r_[True, d >= 1e-3]]
        cmet.append(r)
    ij, X, (A, B, P, I) = segment_crossings(cmet, closed)
    if len(ij):
        XL = _unmetric(X, lon0)
        for (a, b), lo, la in zip(ij, XL[:, 0], XL[:, 1]):
            if P[a] == P[b]:
                add(VectorIssue("crossing_self", int(P[a]), int(I[a]), float(lo), float(la), other=int(I[b])))
            else:
                add(VectorIssue("crossing_other", int(P[a]), int(I[a]), float(lo), float(la), other=int(P[b])))
    # gaps between the ends of different open lines
    ends, who = [], []
    for k, (m, c) in enumerate(zip(met, closed)):
        if not c and len(m) >= 2 and not np.allclose(m[0], m[-1]):
            ends += [m[0], m[-1]]; who += [(k, 0), (k, len(m) - 1)]
    if len(ends) > 1:
        E = np.asarray(ends)
        for a, b in cKDTree(E).query_pairs(1.5 * gap, output_type="ndarray"):
            (ka, ia), (kb, ib) = who[a], who[b]
            d = float(_dist_m(parts[ka][ia], parts[kb][ib])[0])
            if ka != kb and 1e-3 < d <= gap:
                add(VectorIssue("gap", ka, ia, *parts[ka][ia], value=d, other=kb))
    rep.seconds = time.time() - t0
    return rep


# ----------------------------------------------------------------------------- fixes
def _remove_self_loops(q, c, max_rounds=50):
    """Cut the smaller loop at each place a part crosses itself (the crossing point is kept).  Returns the part
    and how many loops were cut."""
    q = np.asarray(q, float)
    cut = 0
    for _ in range(max_rounds):
        r = _ring(q, c)
        if len(r) < 4:
            return r, cut
        lon0 = _lon0([r])
        m = _metric([r], lon0)[0]
        ij, X, (A, B, P, I) = segment_crossings([m], [c])
        if not len(ij):
            return r, cut
        cut += 1
        a, b = sorted((int(I[ij[0, 0]]), int(I[ij[0, 1]])))
        x = X[0]
        xll = _unmetric(x, lon0)[0]
        if c:
            inner_loop = np.vstack([x, m[a + 1:b + 1]]) - x
            outer_loop = np.vstack([x, m[b + 1:], m[:a + 1]]) - x
            keep_inner = abs(_area(inner_loop)) > abs(_area(outer_loop))
        else:
            keep_inner = False
        if not c or not keep_inner:
            r = np.vstack([r[:a + 1], xll[None], r[b + 1:]])
        else:                                          # keep the loop a+1..b, closed through the crossing
            r = np.vstack([xll[None], r[a + 1:b + 1]])
        q = r
    return _ring(q, c), cut


def fix_lines(parts, closed, h0=1000.0, kinds=None, gap=None, simplify=None):
    """A corrected copy of the parts: each fixable kind of problem in `kinds` (default: all that have a fix) is
    repaired; `simplify` (metres) also thins every part with the Douglas-Peucker rule.  Returns
    (parts, closed, counts of what was done)."""
    kinds = set([k for k, v in CHECKS.items() if v[2]] if kinds is None else kinds)
    gap = h0 if gap is None else float(gap)
    parts = [np.asarray(q, float)[:, :2].copy() for q in parts]
    closed = [bool(c) for c in closed]
    done = {}
    def did(k, n=1):
        done[k] = done.get(k, 0) + n

    # whole parts first
    keep, seen = [], set()
    for k, (q, c) in enumerate(zip(parts, closed)):
        if "degenerate" in kinds and ((c and len(_ring(q, c)) < 3) or len(q) < 2):
            did("degenerate"); continue
        if "duplicate" in kinds and len(q):
            key = geometry_key(q, c)
            if key in seen:
                did("duplicate"); continue
            seen.add(key)
        keep.append(k)
    parts, closed = [parts[k] for k in keep], [closed[k] for k in keep]
    # join line ends that nearly meet (several passes, so chains join up)
    if "gap" in kinds:
        for _ in range(20):
            ends, who = [], []
            for k, (q, c) in enumerate(zip(parts, closed)):
                if not c and len(q) >= 2 and not np.allclose(q[0], q[-1]):
                    ends.append(q[[0, -1]]); who += [(k, 0), (k, 1)]
            if len(ends) < 2:
                break
            E = np.vstack(_metric(ends, _lon0(ends)))
            pr = cKDTree(E).query_pairs(1.5 * gap, output_type="ndarray")
            endll = lambda w: parts[w[0]][0 if w[1] == 0 else -1]
            pr = [(a, b) for a, b in pr if who[a][0] != who[b][0] and _dist_m(endll(who[a]), endll(who[b]))[0] <= gap]
            if not pr:
                break
            pr.sort(key=lambda ab: np.hypot(*(E[ab[0]] - E[ab[1]])))
            used, merged = set(), []
            for a, b in pr:
                (ka, ea), (kb, eb) = who[a], who[b]
                if ka in used or kb in used:
                    continue
                qa = parts[ka] if ea == 1 else parts[ka][::-1]          # qa ends at the join
                qb = parts[kb] if eb == 0 else parts[kb][::-1]          # qb starts at the join
                merged.append(np.vstack([qa, qb]))
                used |= {ka, kb}
                did("gap")
            parts = [q for k, q in enumerate(parts) if k not in used] + merged
            closed = [c for k, c in enumerate(closed) if k not in used] + [False] * len(merged)
    out_p, out_c = [], []
    for q, c in zip(parts, closed):
        m = _metric([q])[0]
        if "not_closed" in kinds and not c and len(q) >= 4:
            d = float(np.hypot(*(m[-1] - m[0])))
            length = float(np.hypot(*np.diff(m, axis=0).T).sum())
            if 0 <= d <= gap and d < 0.25 * length:
                c = True; did("not_closed")
        r = _ring(q, c)
        if "repeat" in kinds and len(r) >= 2:
            mm = _metric([r])[0]
            d = np.hypot(*np.diff(mm, axis=0).T)
            keepv = np.r_[True, d >= 1e-3]
            if c and len(r) > 2 and np.hypot(*(mm[-1] - mm[0])) < 1e-3:
                keepv[-1] = False
            if not keepv.all():
                did("repeat", int((~keepv).sum())); r = r[keepv]
        if "spike" in kinds and len(r) >= 3:
            for _ in range(10):
                mm = _metric([r])[0]
                prv, nxt = np.roll(mm, 1, axis=0), np.roll(mm, -1, axis=0)
                u, v = prv - mm, nxt - mm
                nu, nv = np.hypot(*u.T), np.hypot(*v.T)
                ok = (nu > 1e-3) & (nv > 1e-3)
                ang = np.degrees(np.arccos(np.clip(np.where(ok, (u * v).sum(1) / np.maximum(nu * nv, 1e-300), -1), -1, 1)))
                sp = ok & (ang < 5.0)
                if not c:
                    sp[[0, -1]] = False
                if not sp.any() or len(r) - sp.sum() < (3 if c else 2):
                    break
                did("spike", int(sp.sum())); r = r[~sp]
        if "crossing_self" in kinds and len(r) >= 4:
            r, cut = _remove_self_loops(r, c)
            if cut:
                did("crossing_self", cut)
        if simplify:
            r2 = douglas_peucker(r, c, float(simplify))
            if len(r2) < len(r):
                did("simplify", len(r) - len(r2)); r = r2
        if "speck" in kinds and c and len(r) >= 3 and abs(_area(_metric([r])[0])) < (4 * h0) ** 2:
            did("speck"); continue
        if (c and len(r) < 3) or len(r) < 2:
            continue
        out_p.append(np.vstack([r, r[:1]]) if c else r)
        out_c.append(c)
    return out_p, out_c, done


def douglas_peucker(q, closed, tol):
    """Thin a part (longitude/latitude) so no removed point is farther than tol metres from the kept line."""
    r = _ring(np.asarray(q, float), closed)
    if len(r) < 3:
        return r
    m = _metric([r])[0]
    if closed:                                         # split the ring at its two farthest-apart points
        i = 0
        j = int(np.argmax(np.hypot(*(m - m[0]).T)))
        idx = np.r_[_dp_idx(m[i:j + 1], tol) + i, _dp_idx(np.vstack([m[j:], m[:1]]), tol)[1:-1] + j]
        idx = np.unique(idx % len(r))
        return r[np.sort(idx)] if len(idx) >= 3 else r
    return r[_dp_idx(m, tol)]


def _dp_idx(m, tol):
    keep = np.zeros(len(m), bool)
    keep[[0, -1]] = True
    stack = [(0, len(m) - 1)]
    while stack:
        a, b = stack.pop()
        if b - a < 2:
            continue
        p, q = m[a], m[b]
        seg = q - p
        L = float(np.hypot(*seg))
        pts = m[a + 1:b]
        if L < 1e-12:
            d = np.hypot(*(pts - p).T)
        else:                                           # to the segment itself (a line that turns back keeps its end)
            t = np.clip(((pts - p) @ seg) / (L * L), 0.0, 1.0)
            d = np.hypot(*(pts - (p + t[:, None] * seg)).T)
        k = int(np.argmax(d))
        if d[k] > tol:
            keep[a + 1 + k] = True
            stack += [(a, a + 1 + k), (a + 1 + k, b)]
    return np.flatnonzero(keep)


def crossings_of_moved(parts, closed, moved, candidates=None):
    """Where lines cross because some of their points moved together: `moved` is {part: indexes of the moved
    points}.  Segments with one or both ends moved are tested against the others near them; two segments that
    both moved as a whole crossed before too and are left out.  Returns the crossing points (lon/lat)."""
    lon0 = _lon0([np.asarray(parts[k], float)[idx] for k, idx in moved.items()])
    ks = sorted(set(moved) | set(int(k) for k in (range(len(parts)) if candidates is None else candidates)))
    A, B, P, I, N, M = [], [], [], [], [], []
    for k in ks:
        q = np.asarray(parts[k], float)[:, :2]
        flag = np.zeros(len(q), bool)
        if k in moved:
            flag[moved[k]] = True
        if closed[k] and len(q) > 2 and not np.array_equal(q[0], q[-1]):
            q, flag = np.vstack([q, q[:1]]), np.r_[flag, flag[:1]]
        if len(q) < 2:
            continue
        X = _metric([q], lon0)[0]
        n = len(q) - 1
        A.append(X[:-1]); B.append(X[1:]); P.append(np.full(n, k)); I.append(np.arange(n))
        N.append(np.full(n, n if closed[k] else -1)); M.append(flag[:-1].astype(int) + flag[1:])
    if not A:
        return np.zeros((0, 2))
    A, B, P, I, N, M = np.vstack(A), np.vstack(B), *map(np.concatenate, (P, I, N, M))
    lo, hi = np.minimum(A, B), np.maximum(A, B)
    mv = np.flatnonzero(M > 0)
    near = np.flatnonzero((hi >= lo[mv].min(0)).all(1) & (lo <= hi[mv].max(0)).all(1))
    order = near[np.argsort(lo[near, 0], kind="stable")]
    left = lo[order, 0]
    reach = np.maximum.accumulate(hi[order, 0])          # a segment starting left of here may still reach right
    out = []
    for i in mv:
        a, b = np.searchsorted(reach, lo[i, 0], "left"), np.searchsorted(left, hi[i, 0], "right")
        j = order[a:b]
        j = j[(hi[j, 0] >= lo[i, 0]) & (lo[j, 1] <= hi[i, 1]) & (hi[j, 1] >= lo[i, 1])]
        d = np.abs(I[j] - I[i])
        j = j[~((P[j] == P[i]) & ((d <= 1) | (d == N[i] - 1)))]
        j = j[~((M[j] == 2) & (M[i] == 2)) & ~((M[j] > 0) & (j < i))]          # each pair once
        if len(j):
            hit, X = _cross(np.repeat(A[i][None], len(j), 0), np.repeat(B[i][None], len(j), 0), A[j], B[j])
            out.append(X[hit])
    X = np.vstack(out) if out else np.zeros((0, 2))
    return _unmetric(X, lon0) if len(X) else np.zeros((0, 2))
