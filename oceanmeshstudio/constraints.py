"""High-fidelity constraints: lines and polygons kept as edges of the generated mesh.

As in OceanMesh2D's high-fidelity meshing (Roberts, pull request 339), each constraint line or polygon is
resampled to the local mesh size (a one-dimensional mesh of the feature that follows the size function), the
resulting straight-line graph is cleaned of cases that would give bad elements, and the points become fixed
points of the generation.  After the last triangulation, any constraint segment that is not already an edge is
recovered by edge flips (Sloan's algorithm), so the final connectivity contains every kept segment.

Cleaning (in the spirit of OceanMesh2D's CleanPSLG):
  * points closer than `boundary_gap` x h to the meshing boundary are dropped (they would make slivers there), and a line that ends
    near it stops with room for an element before it;
  * a point closer than `collar` x h to a point or segment of another constraint (or of a far part of its own)
    is in conflict; the shorter constraint loses the point (longer chains are kept, as preserveLongChains);
    crossings are conflicts too, since crossing lines come within the collar of each other;
  * chains split by dropped points and shorter than `min_points` points are deleted (deleteShortChains).

That is what meeting="apart" does.  With meeting="share", the default, lines that meet, cross or run close together are not cut apart but
share nodes (meeting.py).

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from .meeting import NEAR, lay, pairs, short_of_shore, which_meet


@dataclass
class ConstraintSet:
    points: np.ndarray                       # (n, 2) projected coordinates of the fixed points
    segs: np.ndarray                         # (m, 2) indices into points: the constraint segments
    chain: np.ndarray                        # (n,) chain index of each point
    h: np.ndarray                            # (n,) local mesh size at each point
    collar: float = 0.5
    conflicts: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))   # dropped points (projected)
    stats: dict = field(default_factory=dict)
    closed: list = field(default_factory=list)     # per chain: a closed ring
    # every resampled point before cleaning, and what became of it (for showing what is kept and what is dropped)
    all_points: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))
    all_chain: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))   # input chain of each point
    fate: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int8))         # FATES index
    chain_layer: list = field(default_factory=list)                                 # layer name of each input chain
    chain_closed: list = field(default_factory=list)
    per_layer: list = field(default_factory=list)                                   # [{layer, points, kept, ...}]
    asked: tuple = None                      # the lines as given, in their nests and in the water: points along them, the length each stands for, the local sizes


FATES = ("kept", "near_boundary", "conflict", "short", "outside_nest", "shared")
WITHIN = 0.5                                 # a stretch of a line is kept when an edge of the set, or of the mesh, is this near, in local sizes
LOST = 0.5                                   # generation stops when more than this part of the constraints is not kept


class ConstraintsLost(ValueError):
    """More of the constraints is lost than was allowed."""


def _to_edges(X, A, B, k=4):
    """Distance from points to the nearest of the edges A-B (edges much alike in length near each other)."""
    if not len(A):
        return np.full(len(X), np.inf)
    j = cKDTree(0.5 * (A + B)).query(X, k=min(k, len(A)))[1].reshape(len(X), -1)
    a, v = A[j], (B - A)[j]
    t = np.clip(((X[:, None] - a) * v).sum(-1) / np.maximum((v * v).sum(-1), 1e-300), 0, 1)
    return np.hypot(*(a + t[..., None] * v - X[:, None]).transpose(2, 0, 1)).min(axis=1)


def length_kept(asked, A, B):
    """Of the lines given (ConstraintSet.asked): their length, and that of the stretches with one of the edges A-B within WITHIN sizes."""
    X, w, h = asked
    return float(w.sum()), float(w[_to_edges(X, A, B) <= WITHIN * h].sum())


def check_kept(asked, A, B, lost=LOST, points=(0, 0), when="at these sizes"):
    """(length asked for, length kept) with the edges A-B; ConstraintsLost when more than `lost` of the length, or of the single points (asked for,
    kept), is not."""
    length, kept = length_kept(asked, A, B)
    if length > 0 and kept < (1 - lost) * length:
        raise ConstraintsLost(f"{100 * (1 - kept / length):.0f}% of the length of the constraint lines is not kept {when}, more than the {100 * lost:.0f}% allowed. Use smaller sizes "
                              "where the lines are dense, or fewer lines, or allow more to be lost")
    if points[0] and points[1] < (1 - lost) * points[0]:
        raise ConstraintsLost(f"{points[0] - points[1]:,} of {points[0]:,} fixed points are not kept, more than the {100 * lost:.0f}% allowed")
    return length, kept


def _asked(P, h, cid, closed_of, first, allowed):
    """The resampled points and the middles between them, in their nests, with the length each stands for; and the chain of each."""
    b = np.arange(len(P)) + 1
    last = first[1:] - 1
    b[last] = np.where(np.asarray(closed_of, bool), first[:-1], last)
    L = np.hypot(*(P[b] - P).T)
    w, ok = 0.25 * L + np.bincount(b, 0.25 * L, len(P)), allowed & allowed[b]
    return (np.vstack([P[allowed], 0.5 * (P + P[b])[ok]]), np.r_[w[allowed], 0.5 * L[ok]], np.r_[h[allowed], 0.5 * (h + h[b])[ok]]), np.r_[cid[allowed], cid[ok]]


def _to_box_edge(p, q, box):
    """Point p moved along the segment p-q to where it enters the box (Liang-Barsky); p itself if inside."""
    d = q - p
    t0 = 0.0
    for k, lo, hi in ((0, box[0], box[2]), (1, box[1], box[3])):
        if abs(d[k]) < 1e-300:
            continue
        ta, tb = (lo - p[k]) / d[k], (hi - p[k]) / d[k]
        t0 = max(t0, min(ta, tb))
    return p + min(max(t0, 0.0), 1.0) * d


def _clip_to_box(q, box):
    """Pieces of a polyline (projected) that run inside box (x0, y0, x1, y1).  A piece's end vertex outside the box
    is moved to where its segment meets the box's edge, so a long sparse line crossing a small nest is cut to the
    nest's surroundings too."""
    q = np.asarray(q, float)
    ins = (q[:, 0] >= box[0]) & (q[:, 0] <= box[2]) & (q[:, 1] >= box[1]) & (q[:, 1] <= box[3])
    if ins.all():
        return [q]
    if len(q) > 1:   # a segment crossing the box with both ends outside still counts
        a, b = q[:-1], q[1:]
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        seg_in = (hi[:, 0] >= box[0]) & (lo[:, 0] <= box[2]) & (hi[:, 1] >= box[1]) & (lo[:, 1] <= box[3])
        ins = ins | np.r_[seg_in, False] | np.r_[False, seg_in]
    out, cuts = [], np.flatnonzero(np.diff(np.r_[0, ins.astype(int), 0]))
    inside = lambda v: box[0] <= v[0] <= box[2] and box[1] <= v[1] <= box[3]
    for s, e in zip(cuts[0::2], cuts[1::2]):
        piece = q[max(s - 1, 0):min(e + 1, len(q))].copy()
        if len(piece) >= 2:
            if not inside(piece[0]):
                piece[0] = _to_box_edge(piece[0], piece[1], box)
            if not inside(piece[-1]):
                piece[-1] = _to_box_edge(piece[-1], piece[-2], box)
            if np.hypot(*(piece[-1] - piece[0])) > 0 or len(piece) > 2:
                out.append(piece)
    return out


def resample_chain(q, size, h_floor, closed):
    """Points along a polyline or ring spaced by the local mesh size (a 1D mesh of the feature)."""
    q = np.asarray(q, float)
    if closed and len(q) > 2 and np.allclose(q[0], q[-1]):
        q = q[:-1]
    if len(q) < 2:
        return q
    line = np.vstack([q, q[:1]]) if closed else q
    seg = np.hypot(*np.diff(line, axis=0).T)
    s = np.r_[0, np.cumsum(seg)]
    if s[-1] <= 0:
        return q[:1]
    fine = np.linspace(0, s[-1], max(2, int(s[-1] / (0.25 * h_floor)) + 2))
    P = np.c_[np.interp(fine, s, line[:, 0]), np.interp(fine, s, line[:, 1])]
    h = np.maximum(size(P), h_floor)
    dens = np.r_[0, np.cumsum(0.5 * (1 / h[1:] + 1 / h[:-1]) * np.diff(fine))]
    n = max(1, int(round(dens[-1])))
    if closed:
        n = max(n, 3)
    target = np.linspace(0, dens[-1], n + 1)
    st = np.interp(target, dens, fine)
    out = np.c_[np.interp(st, s, line[:, 0]), np.interp(st, s, line[:, 1])]
    return out[:-1] if closed else out


def build_constraints(domain, size, collar=0.5, boundary_gap=0.5, min_points=3, clean=True, meeting="share"):
    """Resample and clean the constraint layers of every nest of `domain` with the size function `size`.  meeting: whether lines that meet
    "share" nodes or are cut "apart" (without cleaning neither is done).
    Returns a ConstraintSet in the domain's projected coordinates."""
    # each constraint layer applies only in the nests it is assigned to (where they decide the domain)
    layers = {}
    for k, Dk in enumerate(domain.data):
        for L in Dk.nest.constraints:
            layers.setdefault(id(L), [L, set()])[1].add(k)
    chains, closed_of, layer_of, nests_of, raw = [], [], [], [], []
    for L, ks in layers.values():
        h_floor = min(domain.data[k].nest.h0 for k in ks)
        rings = np.vstack([r for k in ks for r in domain.data[k].outline])
        pad = 2.0 * h_floor
        box = (rings[:, 0].min() - pad, rings[:, 1].min() - pad, rings[:, 0].max() + pad, rings[:, 1].max() + pad)
        for part, c in zip(L.parts, getattr(L, "closed", [False] * len(L.parts))):
            if len(part) < 2:
                continue
            Q = domain.from_lonlat(np.asarray(part, float))
            whole = (Q[:, 0] >= box[0]).all() and (Q[:, 0] <= box[2]).all() and (Q[:, 1] >= box[1]).all() and (Q[:, 1] <= box[3]).all()
            pieces = [(Q, bool(c))] if whole else [(x, False) for x in _clip_to_box(np.vstack([Q, Q[:1]]) if c else Q, box)]
            for piece, ring in pieces:           # cut to the nests' surroundings first: a national layer costs little
                q = resample_chain(piece, size, h_floor, ring)
                if len(q) >= 2:
                    chains.append(q)
                    raw.append(piece)
                    closed_of.append(ring and len(q) >= 3)
                    layer_of.append(getattr(L, "name", "constraint"))
                    nests_of.append(ks)
    n_in = len(chains)
    n_pts_in = int(sum(len(q) for q in chains))
    if not chains:
        return ConstraintSet(np.zeros((0, 2)), np.zeros((0, 2), np.int64), np.zeros(0, np.int64), np.zeros(0),
                             collar, stats={"chains_in": 0, "points_in": 0, "chains": 0, "points": 0, "segments": 0,
                                            "near_boundary": 0, "conflicts": 0, "short": 0, "outside_nest": 0, "shared": 0,
                                            "length": 0.0, "length_kept": 0.0})
    P = np.vstack(chains)
    cid = np.repeat(np.arange(len(chains)), [len(q) for q in chains])
    pos = np.concatenate([np.arange(len(q)) for q in chains])
    clen = np.array([len(q) for q in chains])
    h = np.maximum(size(P), size.h0 if hasattr(size, "h0") else 0)
    keep = np.ones(len(P), bool)
    conflicts = []
    n_boundary = n_conflict = 0
    # 0. outside the nests the constraint belongs to (another nest decides the domain there)
    gov = domain.nest_of(P)
    allowed = np.zeros(len(P), bool)
    for c, ks in enumerate(nests_of):
        sel = cid == c
        allowed[sel] = np.isin(gov[sel], list(ks))
    fate = np.where(allowed, 0, 4).astype(np.int8)
    keep &= allowed
    n_outside = int((~allowed).sum())
    # 1. too close to the meshing boundary (or outside it)
    d = domain.sdf(P)
    near = (d > -boundary_gap * h) & keep
    n_boundary = int(near.sum())
    keep &= ~near
    fate[near] = 1
    first = np.r_[0, np.cumsum(clen)]
    if clean and meeting == "share" and len(P) > 1:
        meets = which_meet(P, h, cid, pos, clen, np.asarray(closed_of, bool), allowed, max(NEAR, collar))
    else:
        meets = {}
    met = np.zeros(len(chains), bool)
    met[list(meets)] = True
    if clean and not meets and len(P) > 1:
        # 2. conflicts with other constraints (points and segment midpoints), or with far parts of the same one
        seg_a = np.flatnonzero((pos[:-1] + 1 == pos[1:]) & (cid[:-1] == cid[1:]))
        mids = 0.5 * (P[seg_a] + P[seg_a + 1])
        samp = np.vstack([P, mids])
        s_cid = np.r_[cid, cid[seg_a]]
        s_pos = np.r_[pos.astype(float), pos[seg_a] + 0.5]
        s_own = np.r_[np.arange(len(P)), -np.ones(len(mids), np.int64)]
        tree = cKDTree(samp)
        # what lies within the local collar (of the smaller size, below)
        got = tree.query_ball_point(P, r=collar * h, return_sorted=False)
        ii = np.repeat(np.arange(len(P)), [len(x) for x in got])
        jj = np.fromiter((j for x in got for j in x), np.int64, count=len(ii))
        other = s_cid[jj] != cid[ii]
        gap = np.abs(s_pos[jj] - pos[ii])
        ringed = np.asarray(closed_of, bool)[cid[ii]]
        ringgap = np.minimum(gap, np.where(ringed, clen[cid[ii]] - gap, np.inf))
        same_far = (~other) & (ringgap > 2.0)
        dist = np.hypot(*(samp[jj] - P[ii]).T)
        s_ok = np.r_[allowed, allowed[seg_a] & allowed[seg_a + 1]]          # pieces outside their nest do not count
        hit = (other | same_far) & s_ok[jj] & allowed[ii] & (dist < collar * np.minimum(h[ii], np.where(s_own[jj] >= 0, h[np.maximum(s_own[jj], 0)], h[ii])))
        ii, jj = ii[hit], jj[hit]
        # the shorter chain loses; on equal length the later one
        lose = np.zeros(len(P), bool)
        if len(ii):
            ci, cj = cid[ii], s_cid[jj]
            mine = (clen[ci] < clen[cj]) | ((clen[ci] == clen[cj]) & (ci > cj)) | (ci == cj)
            lose[ii[mine]] = True
        # segments that cross (they can pass between the sampled points): the lesser chain loses both ends
        sa, sb = seg_a, seg_a + 1
        if len(sa) > 1:
            slen = np.hypot(*(P[sb] - P[sa]).T)
            cand = pairs(mids, slen)
            if len(cand):
                u, v = cand[:, 0], cand[:, 1]
                ok = ((cid[sa[u]] != cid[sa[v]]) | (np.abs(pos[sa[u]] - pos[sa[v]]) > 1)) & \
                    allowed[sa[u]] & allowed[sb[u]] & allowed[sa[v]] & allowed[sb[v]]
                u, v = u[ok], v[ok]
                def orient(A, B, C):
                    return (B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (B[:, 1] - A[:, 1]) * (C[:, 0] - A[:, 0])
                A, B, C, Dd = P[sa[u]], P[sb[u]], P[sa[v]], P[sb[v]]
                x = (orient(A, B, C) * orient(A, B, Dd) < 0) & (orient(C, Dd, A) * orient(C, Dd, B) < 0)
                u, v = u[x], v[x]
                if len(u):
                    cu, cv = cid[sa[u]], cid[sa[v]]
                    lesser = (clen[cu] < clen[cv]) | ((clen[cu] == clen[cv]) & (cu > cv))
                    loser = np.where(lesser, u, v)
                    lose[sa[loser]] = True
                    lose[sb[loser]] = True
        n_conflict = int((lose & keep).sum())
        fate[lose & keep] = 2
        keep &= ~lose
        conflicts = P[fate == 2]
    if len(conflicts) == 0:
        conflicts = np.zeros((0, 2))
    # 3. split chains at dropped points; drop short pieces
    pts_out, ch_out, h_out, segs, ring = [], [], [], [], []
    base = 0
    n_short = 0
    nchain = 0
    for c in np.flatnonzero(~met).tolist():
        idx = np.arange(first[c], first[c + 1])
        k = keep[idx]
        if k.all() and closed_of[c]:
            m = len(idx)
            pts_out.append(P[idx]); h_out.append(h[idx]); ch_out.append(np.full(m, nchain))
            segs.append(np.c_[base + np.arange(m), base + (np.arange(m) + 1) % m])
            base += m; nchain += 1; ring.append(True)
            continue
        # runs of kept points (a ring cut open is rotated so a run does not wrap)
        if closed_of[c] and not k.all():
            r0 = int(np.flatnonzero(~k)[0])
            idx, k = np.roll(idx, -r0), np.roll(k, -r0)
        cuts = np.flatnonzero(np.diff(np.r_[0, k.astype(int), 0]))
        for a, b in zip(cuts[0::2], cuts[1::2]):
            run = idx[a:b]
            if clean:                                   # where it ends near the shoreline: with room for an element before it
                u, v = short_of_shore(P[run], d[run], h[run], fate[idx[a - 1]] == 1 if a else not closed_of[c], fate[idx[b]] == 1 if b < len(idx) else not closed_of[c])
                n_boundary += len(run) - (v - u)
                fate[run[:u]] = fate[run[v:]] = 1
                run = run[u:v]
            if len(run) < min_points:
                n_short += len(run)
                fate[run] = 3
                continue
            m = len(run)
            pts_out.append(P[run]); h_out.append(h[run]); ch_out.append(np.full(m, nchain))
            segs.append(np.c_[base + np.arange(m - 1), base + np.arange(1, m)])
            base += m; nchain += 1; ring.append(False)
    if pts_out:
        pts, hh, ch = np.vstack(pts_out), np.concatenate(h_out), np.concatenate(ch_out)
        sg = np.vstack(segs).astype(np.int64)
    else:
        pts, hh, ch, sg = np.zeros((0, 2)), np.zeros(0), np.zeros(0, np.int64), np.zeros((0, 2), np.int64)
    # 4. the lines that meet
    if meets:
        lines = {c: np.vstack([raw[c], raw[c][:1]]) if closed_of[c] and not np.array_equal(raw[c][0], raw[c][-1]) else raw[c] for c in meets}
        long_ = {c: float(np.hypot(*np.diff(q, axis=0).T).sum()) for c, q in lines.items()}
        X, E, became = lay(domain, size, lines, sorted(meets, key=lambda c: (-long_[c], c)), nests_of,
                           {c: b or closed_of[c] for c, b in meets.items()}, max(NEAR, collar), boundary_gap, min_points)
        hh, sg, pts = np.r_[hh, np.maximum(size(X), getattr(size, "h0", 0))] if len(X) else hh, np.vstack([sg, E + len(pts)]), np.vstack([pts, X])
        both = make_set(pts, sg, hh, collar)
        sg, ch, ring, nchain = both.segs, both.chain, both.closed, both.stats["chains"]
        for c, (f, what) in became.items():                 # what became of each resampled point: as at the nearest fine one
            i = np.arange(first[c], first[c + 1])
            fate[i] = what[cKDTree(f).query(P[i])[1]]
        i = np.flatnonzero(met[cid] & ((fate == 0) | (fate == 5)))
        fate[i[_to_edges(P[i], pts[sg[:, 0]], pts[sg[:, 1]]) > max(NEAR, collar) * h[i]]] = 2           # (left out in the end)
        count = np.bincount(fate, minlength=len(FATES)).tolist()
        n_boundary, n_conflict, n_short, conflicts = count[1], count[2], count[3], P[fate == 2]
    asked, whose = _asked(P, h, cid, closed_of, first, allowed & (d <= -boundary_gap * h))          # (at the shoreline its own nodes do, and land has none)
    found = _to_edges(asked[0], pts[sg[:, 0]], pts[sg[:, 1]]) <= WITHIN * asked[2]
    length, kept = float(asked[1].sum()), float(asked[1][found].sum())
    stats = {"chains_in": n_in, "points_in": n_pts_in, "near_boundary": n_boundary, "conflicts": n_conflict,
             "short": n_short, "outside_nest": n_outside, "chains": int(nchain), "points": int(len(pts)), "segments": int(len(sg)),
             "shared": int((fate == 5).sum()), "length": length, "length_kept": kept}
    per_layer = []
    for name in dict.fromkeys(layer_of):
        idx = [i for i, x in enumerate(layer_of) if x == name]
        sel, ours = np.isin(cid, idx), np.isin(whose, idx)
        row = {"layer": name, "lines": len(idx), "points": int(sel.sum()), "nests": sorted(int(k) + 1 for k in nests_of[idx[0]])}
        row.update({f: int((fate[sel] == i).sum()) for i, f in enumerate(FATES)})
        row.update(length=float(asked[1][ours].sum()), length_kept=float(asked[1][ours & found].sum()))
        per_layer.append(row)
    return ConstraintSet(pts, sg, ch, hh, collar, conflicts, stats, ring, P, cid, fate, layer_of, list(closed_of), per_layer, asked)


def fate_pieces(cs):
    """The input chains cut into runs of one fate, dropped runs reaching to the neighbouring points so that kept and
    dropped pieces join on the map: [(fate index, layer name, (k, 2) projected points)]."""
    out = []
    P, cid, fate = cs.all_points, cs.all_chain, cs.fate
    first = np.searchsorted(cid, np.arange(len(cs.chain_layer) + 1))
    for c in range(len(cs.chain_layer)):
        idx = np.arange(first[c], first[c + 1])
        if not len(idx):
            continue
        ring = cs.chain_closed[c]
        f = fate[idx]
        if ring and (f == f[0]).all():
            out.append((int(f[0]), cs.chain_layer[c], np.vstack([P[idx], P[idx[:1]]])))
            continue
        if ring:                                  # start at a change of fate, so no run wraps around
            r0 = int(np.flatnonzero(f != np.roll(f, 1))[0])
            idx, f = np.roll(idx, -r0), np.roll(f, -r0)
            idx, f = np.r_[idx, idx[:1]], np.r_[f, f[:1]]
        cuts = np.r_[0, np.flatnonzero(np.diff(f)) + 1, len(f)]
        for a, b in zip(cuts[:-1], cuts[1:]):
            lo, hi = (max(a - 1, 0), min(b + 1, len(f))) if f[a] else (a, b)
            pts = P[idx[lo:hi]]
            if len(pts) == 1:
                pts = np.vstack([pts, pts])
            out.append((int(f[a]), cs.chain_layer[c], pts))
    return out


# ----------------------------------------------------------------------------- edge recovery
def _cross(p, a, b, c, d):
    """True if open segments ab and cd cross properly."""
    def o(u, v, w):
        return (v[0] - u[0]) * (w[1] - u[1]) - (v[1] - u[1]) * (w[0] - u[0])
    A, B, C, D = p[a], p[b], p[c], p[d]
    d1, d2, d3, d4 = o(A, B, C), o(A, B, D), o(C, D, A), o(C, D, B)
    return d1 * d2 < 0 and d3 * d4 < 0


def recover_edges(p, tri, segs, protected=None, max_flips_per_edge=2000):
    """Make every segment of `segs` an edge of the triangulation `tri` (counter-clockwise triangles of points
    `p`) by flipping the edges that cross it (Sloan 1993).  Edges in `protected` (and recovered segments) are
    never flipped.  Returns (tri, recovered, missing) with the segments that could not be recovered."""
    tri = np.asarray(tri).copy()
    n = len(p)
    if len(segs) == 0 or len(tri) == 0:
        return tri, 0, np.zeros((0, 2), np.int64)
    key = lambda u, v: (min(u, v), max(u, v))
    ek = np.sort(np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    have = set(map(tuple, ek.tolist())) if len(tri) < 3_000_000 else None
    sk = np.sort(np.asarray(segs, np.int64), axis=1)
    if have is not None:
        miss = np.array([tuple(s) not in have for s in sk.tolist()], bool)
    else:
        code = ek[:, 0].astype(np.int64) * n + ek[:, 1]
        miss = ~np.isin(sk[:, 0] * n + sk[:, 1], code)
    todo = sk[miss]
    if len(todo) == 0:
        return tri, 0, np.zeros((0, 2), np.int64)
    lock = set(map(tuple, sk.tolist()))
    if protected is not None:
        lock |= set(map(tuple, np.sort(np.asarray(protected), axis=1).tolist()))
    # local edge -> triangles map over the triangles near the missing segments
    cen = p[tri].mean(axis=1)
    tt = cKDTree(cen)
    mid = 0.5 * (p[todo[:, 0]] + p[todo[:, 1]])
    ln = np.hypot(*(p[todo[:, 0]] - p[todo[:, 1]]).T)
    near = tt.query_ball_point(mid, r=1.5 * ln + 1e-12)
    local = sorted(set(j for x in near for j in x))
    E = {}
    for t in local:
        a, b, c = tri[t]
        for u, v in ((a, b), (b, c), (c, a)):
            E.setdefault(key(u, v), []).append(t)
    rec = 0
    missing = []
    for a, b in todo.tolist():
        if key(a, b) in E:
            rec += 1
            continue
        # crossing edges among the local triangles' edges
        cross = [e for e in E if a not in e and b not in e and _cross(p, a, b, e[0], e[1])]
        ok = True
        flips = 0
        while cross:
            if flips > max_flips_per_edge:
                ok = False
                break
            e = cross.pop(0)
            ts = E.get(e, [])
            if len(ts) != 2 or e in lock:
                ok = False
                break
            t1, t2 = ts
            u, v = e
            w1 = [x for x in tri[t1] if x != u and x != v][0]
            w2 = [x for x in tri[t2] if x != u and x != v][0]
            if not _cross(p, u, v, w1, w2):           # quad not strictly convex: try the others first
                cross.append(e)
                flips += 1
                if flips > 4 * (len(cross) + 1) * 50:
                    ok = False
                    break
                continue
            # flip u-v to w1-w2, keeping counter-clockwise order
            T1 = np.array([w1, u, w2]); T2 = np.array([w2, v, w1])
            for T in (T1, T2):
                if (p[T[1], 0] - p[T[0], 0]) * (p[T[2], 1] - p[T[0], 1]) - (p[T[1], 1] - p[T[0], 1]) * (p[T[2], 0] - p[T[0], 0]) < 0:
                    T[[1, 2]] = T[[2, 1]]
            for t in (t1, t2):
                aa, bb, cc = tri[t]
                for x, y in ((aa, bb), (bb, cc), (cc, aa)):
                    lst = E.get(key(x, y))
                    if lst is not None and t in lst:
                        lst.remove(t)
                        if not lst:
                            del E[key(x, y)]
            tri[t1], tri[t2] = T1, T2
            for t in (t1, t2):
                aa, bb, cc = tri[t]
                for x, y in ((aa, bb), (bb, cc), (cc, aa)):
                    E.setdefault(key(x, y), []).append(t)
            flips += 1
            ne = key(w1, w2)
            if a not in ne and b not in ne and _cross(p, a, b, w1, w2):
                cross.append(ne)
        if ok and key(a, b) in E:
            rec += 1
        else:
            missing.append((a, b))
    return tri, rec, np.asarray(missing, np.int64).reshape(-1, 2)


def segments_present(tri, segs):
    """Share of segments that are edges of tri (for checks)."""
    if len(segs) == 0:
        return 1.0
    ek = np.sort(np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    have = set(map(tuple, ek.tolist()))
    sk = np.sort(np.asarray(segs), axis=1)
    return float(np.mean([tuple(s) in have for s in sk.tolist()]))


# ----------------------------------------------------------------------------- constraint sets: per nest, edited by hand
def make_asked(cs):
    """What a set was asked to keep: the lines it was built from or, for one read or edited by hand, its own edges."""
    if cs.asked is not None:
        return cs.asked
    if not len(cs.segs):
        return np.zeros((0, 2)), np.zeros(0), np.zeros(0)
    a, b = cs.points[cs.segs[:, 0]], cs.points[cs.segs[:, 1]]
    L = np.hypot(*(b - a).T)
    return 0.5 * (a + b), L, np.maximum(0.5 * (cs.h[cs.segs[:, 0]] + cs.h[cs.segs[:, 1]]), L)


def _components(n, segs):
    """Chain index of each point: connected components of the segment graph (isolated points get their own)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    if n == 0:
        return np.zeros(0, np.int64)
    if len(segs) == 0:
        return np.arange(n)
    g = coo_matrix((np.ones(len(segs)), (segs[:, 0], segs[:, 1])), shape=(n, n))
    return connected_components(g, directed=False)[1].astype(np.int64)


def make_set(points, segs, h, collar=0.5, stats=None):
    """A ConstraintSet from points (projected), segments and local sizes; chains and rings found from the graph."""
    P = np.asarray(points, float).reshape(-1, 2)
    sg = np.asarray(segs, np.int64).reshape(-1, 2)
    if len(sg):
        sg = np.sort(sg, axis=1)
        sg = sg[sg[:, 0] != sg[:, 1]]
        sg = np.unique(sg, axis=0) if len(sg) else sg
    ch = _components(len(P), sg)
    nch = int(ch.max()) + 1 if len(ch) else 0
    deg = np.bincount(sg.ravel(), minlength=len(P)) if len(sg) else np.zeros(len(P), np.int64)
    many, two = np.bincount(ch, minlength=nch), np.bincount(ch, deg == 2, nch)
    closed = ((many >= 3) & (two == many) & (np.bincount(ch[sg[:, 0]], minlength=nch) == many)).tolist() if len(sg) else [False] * nch
    st = dict(stats or {})
    st.update(chains=nch, points=int(len(P)), segments=int(len(sg)))
    return ConstraintSet(P, sg, ch, np.asarray(h, float).reshape(-1), collar, stats=st, closed=closed)


def subset(cs, keep):
    """The points in boolean mask `keep` and the segments between them."""
    keep = np.asarray(keep, bool)
    ren = np.full(len(cs.points), -1, np.int64)
    ren[keep] = np.arange(int(keep.sum()))
    sg = ren[cs.segs] if len(cs.segs) else cs.segs
    sg = sg[(sg >= 0).all(axis=1)] if len(sg) else np.zeros((0, 2), np.int64)
    return make_set(cs.points[keep], sg, cs.h[keep], cs.collar)


def split_by_nest(cs, domain):
    """[(nest index, ConstraintSet)] for the nests that hold kept points (a point belongs to the nest that decides
    the domain where it lies)."""
    if not len(cs.points):
        return []
    gov = np.asarray(domain.nest_of(cs.points))
    out = []
    for k in np.unique(gov):
        keep = gov == k
        if len(cs.segs):                      # a segment across a nest edge stays in both sets (sharing its ends)
            a, b = keep[cs.segs[:, 0]], keep[cs.segs[:, 1]]
            cross = a ^ b
            keep = keep.copy()
            keep[cs.segs[cross].ravel()] = True
        out.append((int(k), subset(cs, keep)))
    return out


def merge_sets(sets, collar=0.5):
    """One ConstraintSet of several (for generation); points at the same position are joined."""
    sets = [s for s in sets if s is not None and len(s.points)]
    if not sets:
        return make_set(np.zeros((0, 2)), np.zeros((0, 2), np.int64), np.zeros(0), collar)
    P = np.vstack([s.points for s in sets])
    h = np.concatenate([s.h for s in sets])
    off = np.cumsum([0] + [len(s.points) for s in sets[:-1]])
    sg = np.vstack([s.segs + o for s, o in zip(sets, off) if len(s.segs)]) if any(len(s.segs) for s in sets) else np.zeros((0, 2), np.int64)
    # join coincident points (a line drawn to end on another set's node)
    _, first, inv = np.unique(np.round(P, 6), axis=0, return_index=True, return_inverse=True)
    inv = np.asarray(inv).ravel()
    keep = np.sort(first)
    ren = np.empty(len(first), np.int64)
    ren[np.argsort(first)] = np.arange(len(first))
    m = ren[inv]
    return make_set(P[keep], m[sg] if len(sg) else sg, h[keep], collar)


def _with(cs, points=None, segs=None, h=None):
    return make_set(cs.points if points is None else points, cs.segs if segs is None else segs,
                    cs.h if h is None else h, cs.collar, cs.stats)


def move_node(cs, i, xy):
    P = cs.points.copy()
    P[int(i)] = xy
    return _with(cs, points=P)


def insert_node(cs, k, xy, h=None):
    """Split segment k at xy."""
    a, b = cs.segs[int(k)]
    n = len(cs.points)
    P = np.vstack([cs.points, np.asarray(xy, float).reshape(1, 2)])
    hh = np.r_[cs.h, h if h is not None else 0.5 * (cs.h[a] + cs.h[b])]
    sg = np.vstack([np.delete(cs.segs, int(k), axis=0), [[a, n], [n, b]]])
    return _with(cs, P, sg, hh)


def delete_node(cs, i):
    """Remove a node; a node between two others is bridged (its two neighbours are joined)."""
    i = int(i)
    at = np.flatnonzero((cs.segs == i).any(axis=1)) if len(cs.segs) else np.zeros(0, np.int64)
    nb = [int(v) for s in cs.segs[at] for v in s if v != i]
    sg = np.delete(cs.segs, at, axis=0)
    if len(nb) == 2:
        sg = np.vstack([sg, [nb]])
    keep = np.ones(len(cs.points), bool)
    keep[i] = False
    ren = np.cumsum(keep) - 1
    return _with(cs, cs.points[keep], ren[sg] if len(sg) else sg, cs.h[keep])


def add_edge(cs, i, j):
    return _with(cs, segs=np.vstack([cs.segs, [[int(i), int(j)]]]))


def delete_edge(cs, k):
    """Remove segment k (cutting its chain in two); nodes left without a segment are removed."""
    sg = np.delete(cs.segs, int(k), axis=0)
    used = np.zeros(len(cs.points), bool)
    if len(sg):
        used[sg.ravel()] = True
    ren = np.cumsum(used) - 1
    return _with(cs, cs.points[used], ren[sg] if len(sg) else sg, cs.h[used])


def add_line(cs, xy, size, h_floor, snap=None):
    """Add a line (projected points) resampled by the size function; ends within `snap` of an existing node are
    joined to it."""
    q = resample_chain(np.asarray(xy, float), size, h_floor, False)
    if len(q) < 2:
        return cs
    hq = np.maximum(size(q), h_floor)
    n = len(cs.points)
    idx = np.arange(n, n + len(q))
    P, hh = np.vstack([cs.points, q]), np.r_[cs.h, hq]
    sg = np.c_[idx[:-1], idx[1:]]
    if snap and n:
        for end in (0, len(q) - 1):
            d = np.hypot(*(cs.points - q[end]).T)
            j = int(np.argmin(d))
            if d[j] <= snap * hq[end]:
                sg[sg == idx[end]] = j
    out = _with(cs, P, np.vstack([cs.segs, sg]) if len(cs.segs) else sg, hh)
    used = np.zeros(len(out.points), bool)
    used[out.segs.ravel()] = True
    return subset(out, used) if not used.all() else out


def check_set(cs, domain=None, size=None, dense=0.5, sparse=1.5, gap=0.5):
    """Flags for the map: per segment 'dense' (shorter than dense x local size), 'sparse' (longer than sparse x
    local size) and 'cross' (crossing another segment); per point 'near' (closer than gap x local size to the
    meshing boundary, or outside it)."""
    P, sg = cs.points, cs.segs
    n, m = len(P), len(sg)
    out = {"dense": np.zeros(m, bool), "sparse": np.zeros(m, bool), "cross": np.zeros(m, bool), "near": np.zeros(n, bool)}
    if n == 0:
        return out
    h = np.maximum(size(P), getattr(size, "h0", 0)) if size is not None else cs.h
    if m:
        L = np.hypot(*(P[sg[:, 1]] - P[sg[:, 0]]).T)
        hs = 0.5 * (h[sg[:, 0]] + h[sg[:, 1]])
        out["dense"] = L < dense * hs
        out["sparse"] = L > sparse * hs
        if m > 1:
            mids = 0.5 * (P[sg[:, 0]] + P[sg[:, 1]])
            cand = cKDTree(mids).query_pairs(float(L.max()), output_type="ndarray")
            if len(cand):
                u, v = cand[:, 0], cand[:, 1]
                share = (sg[u, 0] == sg[v, 0]) | (sg[u, 0] == sg[v, 1]) | (sg[u, 1] == sg[v, 0]) | (sg[u, 1] == sg[v, 1])
                u, v = u[~share], v[~share]

                def orient(A, B, C):
                    return (B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (B[:, 1] - A[:, 1]) * (C[:, 0] - A[:, 0])
                A, B, C, D = P[sg[u, 0]], P[sg[u, 1]], P[sg[v, 0]], P[sg[v, 1]]
                x = (orient(A, B, C) * orient(A, B, D) < 0) & (orient(C, D, A) * orient(C, D, B) < 0)
                out["cross"][u[x]] = True
                out["cross"][v[x]] = True
    if domain is not None:
        out["near"] = domain.sdf(P) > -gap * h
    return out


def chains_as_lines(cs):
    """The set's segments joined into polylines (index lists): runs between nodes that are not simple (degree other
    than 2), and closed rings."""
    sg = cs.segs
    if not len(sg):
        return []
    n = len(cs.points)
    adj = [[] for _ in range(n)]
    for k, (a, b) in enumerate(sg.tolist()):
        adj[a].append((b, k))
        adj[b].append((a, k))
    used = np.zeros(len(sg), bool)
    lines = []
    starts = [v for v in range(n) if len(adj[v]) not in (0, 2)] + [v for v in range(n) if len(adj[v]) == 2]
    for s in starts:
        for nb, k in adj[s]:
            if used[k]:
                continue
            line = [s]
            used[k] = True
            cur = nb
            while True:
                line.append(cur)
                if len(adj[cur]) != 2 or cur == s:
                    break
                nxt = [(w, kk) for w, kk in adj[cur] if not used[kk]]
                if not nxt:
                    break
                cur2, kk = nxt[0]
                used[kk] = True
                cur = cur2
            lines.append(line)
    return lines


def write_set(path, cs, domain, nest=1, overwrite=False):
    """Write a constraint set as lines in longitude/latitude: an ESRI shapefile or GeoJSON by the extension.  The
    lines' vertices are exactly the set's nodes (closed rings repeat their first node at the end)."""
    from .geodata import write_features
    ll = domain.to_lonlat(cs.points) if len(cs.points) else np.zeros((0, 2))
    feats = [([ll[ln]], {"nest": int(nest), "chain": i}) for i, ln in enumerate(chains_as_lines(cs))]
    return write_features(path, feats, polygons=False, overwrite=overwrite)


def read_set(path, domain, size=None, collar=0.5):
    """A constraint set from a line file written by write_set (or any line layer): every vertex is a node, vertices
    at the same position are one node, and consecutive vertices are joined.  No resampling: hand edits are kept."""
    from .geodata import load_layer
    L = load_layer(path)
    if L.kind != "lines":
        raise ValueError(f"{path} is not a line layer")
    pts, segs, base = [], [], 0
    for part in L.parts:
        q = domain.from_lonlat(np.asarray(part, float))
        if len(q) < 2:
            continue
        pts.append(q)
        segs.append(np.c_[base + np.arange(len(q) - 1), base + np.arange(1, len(q))])
        base += len(q)
    if not pts:
        return make_set(np.zeros((0, 2)), np.zeros((0, 2), np.int64), np.zeros(0), collar)
    P = np.vstack(pts)
    sg = np.vstack(segs)
    _, first, inv = np.unique(np.round(P, 4), axis=0, return_index=True, return_inverse=True)
    inv = np.asarray(inv).ravel()
    order = np.argsort(first)
    ren = np.empty(len(first), np.int64)
    ren[order] = np.arange(len(first))
    P2 = P[np.sort(first)]
    h = np.maximum(size(P2), getattr(size, "h0", 0)) if size is not None else np.zeros(len(P2))
    return make_set(P2, ren[inv][sg], h, collar)
