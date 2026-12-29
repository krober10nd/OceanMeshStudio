"""Make a mesh allow a time step, one place at a time, changing as little as possible round each.

A place is a group of joined nodes whose edges are too short for the water they lie in (timestep.py).  Its region is an outline round it; nothing outside is moved, removed or made
shallower.  Inside, each of these is tried only where the ones before it are not enough:

* **Moving nodes** apart, no farther than needed, without making elements worse than a limit.  Shorelines, weirs and other kept lines stay.
* **Turning edges**: a short edge between two elements gives way to the other diagonal.
* **Removing a node**: a short edge closes up.  On a shoreline only where it is nearly straight.
* **The bed**, only when asked: the water over a short edge is made just as shallow as the time step needs, within a limit, fading out smoothly around.

Depths of nodes that moved are read from the mesh as it was, so depths that were matched to a channel (carry.py) go along.

    from oceanmeshstudio import read_mesh, stepfix, timestep
    m = read_mesh("fort.14")
    r = stepfix.fix_all(m, 2.0)                      # every place in the way of 2 s
    r.mesh, r.info["message"], r.info["left"]
    g = timestep.steps(m).groups(2.0)[0]             # or one of them
    F = stepfix.fit(m, stepfix.outline_of(m, g), 2.0, bed=True)
    F.dt, F.moved, F.removed; m = F.put(m)

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import sparse
from scipy.optimize import minimize

from . import workarea as WA
from .cancel import check as _stop_check
from .domain import inpoly, ring_edges
from .mesh import WORK_ATTR, Mesh
from .operators import OpResult, _Edit, _quality, _resample_attrs, _try_collapse
from .timestep import LIMIT, depth_for, side_for, steps

RINGS = 3                                            # rings of elements round a place that its region takes in
QUALITY = 0.3                                        # no element is made worse than this, or than the worst was
SHALLOWER = 20.0                                     # percent of its depth: no node is made shallower by more
FADE = 2.0                                           # times the usual edge there: the distance over which a change of the bed fades out
GOOD = 0.6                                           # elements better than this are let be
FAR = 0.5                                            # times the usual edge there: nodes are not moved farther unless nothing else does it
SPARE = 1.003                                        # edges are made this much longer than needed: positions are rounded when written
VALENCE = (4, 8)                                     # connections at or below, and above which a node is flagged
ONE_BY_ONE = 24                                      # short edges in a region up to which every way of removing one is compared
MANY = "too many short edges for small changes: larger elements are needed there (remesh the area, or limit the time step when the mesh sizes are built)"
VAIN = 40                                            # short edges in a row that nothing helped, after which a region is left as it is
WORTH = 1.005                                        # times the time step now: the bed is let be for less
SEEN = 0.005                                         # metres: a smaller change of depth is none


# ----------------------------------------------------------------------------- where
class _Plane:
    """Positions of a mesh in metres near a place: east and north, not across 180 degrees."""

    def __init__(self, mesh, at):
        self.geo, self.at = bool(mesh.geographic), np.asarray(at, float)
        self.k = np.array([math.cos(math.radians(float(self.at[1]))), 1.0]) * 111194.93 if self.geo else np.ones(2)

    def __call__(self, xy):
        d = np.asarray(xy, float).reshape(-1, 2) - self.at
        if self.geo:
            d[:, 0] = (d[:, 0] + 180.0) % 360.0 - 180.0
        return d * self.k

    def back(self, p):
        q = np.asarray(p, float) / self.k + self.at
        if self.geo:
            q[:, 0] = np.where(np.abs(q[:, 0]) > 180.0 + 1e-9, (q[:, 0] + 180.0) % 360.0 - 180.0, q[:, 0]) if abs(self.at[0]) <= 180 else q[:, 0]
        return q


class _Grid:
    def __init__(self, X, Y, d):
        self.X, self.Y, self.d = X, Y, d


def outline_of(mesh: Mesh, nodes, rings=RINGS):
    """An outline round some nodes, `rings` rings of elements wide, in the mesh's own coordinates; the last corner joins the first."""
    from .carry import _outline
    es = mesh.ring_elements(np.asarray(nodes, np.int64), max(int(rings), 1))
    to = _Plane(mesh, mesh.xy[int(np.asarray(nodes).ravel()[0])])
    T = to(mesh.xy[mesh.tri[es]].reshape(-1, 2)).reshape(-1, 3, 2)
    lo, hi = T.min(axis=(0, 1)), T.max(axis=(0, 1))
    side = np.hypot(*(T - np.roll(T, 1, axis=1)).reshape(-1, 2).T)
    d = max(float(np.median(side)) / 5, float((hi - lo).max()) / 400)
    X, Y = np.arange(lo[0] - 4 * d, hi[0] + 5 * d, d), np.arange(lo[1] - 4 * d, hi[1] + 5 * d, d)
    mask = np.zeros((len(Y), len(X)), bool)
    for t in T:                                       # the cells in each element, and those under its corners
        i0, j0 = np.floor((t.min(axis=0) - [X[0], Y[0]]) / d).astype(int)
        i1, j1 = np.ceil((t.max(axis=0) - [X[0], Y[0]]) / d).astype(int) + 1
        x, y = np.meshgrid(X[i0:i1], Y[j0:j1])
        w = [(t[(k + 1) % 3, 0] - t[k, 0]) * (y - t[k, 1]) - (t[(k + 1) % 3, 1] - t[k, 1]) * (x - t[k, 0]) for k in range(3)]
        mask[j0:j1, i0:i1] |= (np.minimum(np.minimum(w[0], w[1]), w[2]) >= 0) | (np.maximum(np.maximum(w[0], w[1]), w[2]) <= 0)
        c = np.rint((t - [X[0], Y[0]]) / d).astype(int)
        mask[c[:, 1], c[:, 0]] = True
    return to.back(_outline(_Grid(X, Y, d), mask))


def _within(mesh, outline):
    """The nodes inside an outline."""
    q = np.asarray(outline, float).reshape(-1, 2)
    to = _Plane(mesh, q[0])
    r = to(q)
    lo, hi = r.min(axis=0), r.max(axis=0)
    y = (mesh.xy[:, 1] - to.at[1]) * to.k[1]
    k = np.flatnonzero((y >= lo[1]) & (y <= hi[1]))
    p = to(mesh.xy[k])
    s = (p[:, 0] >= lo[0]) & (p[:, 0] <= hi[0])
    k, p = k[s], p[s]
    return k[inpoly(p, ring_edges([r]))] if len(k) else k


def area_of(mesh, outline):
    """The part of a mesh an outline needs: every element with a node inside it, and two rings that do not change.  (None, no nodes) where it holds no node."""
    ins = _within(mesh, outline)
    core = mesh.ring_elements(ins, 1) if len(ins) else ins
    if not len(core):
        return None, ins
    return WA.take(mesh, core, lambda v: mesh.ring_elements(v, 1)), ins


# ----------------------------------------------------------------------------- what
@dataclass
class Fix:
    """What would be done in a region.  Nothing is changed until put()."""
    outline: np.ndarray
    area: WA.WorkArea
    mesh: Mesh                                        # that part of the mesh as it would be
    target: float                                     # seconds aimed for
    cr: float
    was: float                                        # the largest time step the nodes inside the outline allow, before and after
    dt: float
    turned: int = 0                                   # edges turned
    removed: int = 0                                  # nodes
    coastal: int = 0                                  # of them on a shoreline
    quality: tuple = (1.0, 1.0)                       # the worst element before and after
    left: dict = field(default_factory=dict)          # why nodes are still in the way: {words: how many}
    options: dict = field(default_factory=dict)
    velocity: object = "om2d"

    def __post_init__(self):
        w = self.mesh.node_attrs[WORK_ATTR].astype(np.int64) - 1
        self._row = np.searchsorted(self.area.nodes, w)              # of each node, in the area as it was
        a, b = self.area.mesh, self.mesh
        d = b.xy - a.xy[self._row]
        if a.geographic:
            d = d * [math.cos(math.radians(float(a.xy[:, 1].mean()))), 1.0] * 111194.93
        d = np.hypot(*d.T)
        self.shift = np.where((b.xy == a.xy[self._row]).all(axis=1), 0.0, d)       # metres each node moved
        self.by = np.asarray(b.depth, float) - np.asarray(a.depth, float)[self._row]     # how much deeper; for a node that moved mostly the bed at its new place
        self.moved = int((self.shift > 0).sum())

    @property
    def start(self):
        """The largest time step each node of the area allowed, seconds; of those that were not to change, none."""
        t = steps(self.area.mesh, self.cr, self.velocity).node.copy()
        k = np.ones(len(t), bool)
        k[np.unique(self.area.mesh.tri[~self.area.mesh.frozen])] = False
        t[k] = np.inf
        return t

    def words(self):
        """What it does."""
        s = lambda n, one: f"{n:,} {one}{'s' if n != 1 else ''}"
        bits = [s(self.moved, "node") + " moved"] * (self.moved > 0) + [s(self.turned, "edge") + " turned"] * (self.turned > 0) + [s(self.removed, "node") + " removed"] * (self.removed > 0) + \
               [s(self.shallower, "node") + f" shallower (at most {float(self.bed.max()):.2g} m)" if self.shallower else ""] * (self.shallower > 0)
        return ", ".join(bits)

    bed: np.ndarray | None = None                     # how much shallower the bed was made at each node, metres

    @property
    def shallower(self):
        return int((self.bed > SEEN).sum()) if self.bed is not None else 0

    @property
    def changed(self):
        return self.moved + self.turned + self.removed + self.shallower

    @property
    def done(self):
        return self.dt >= self.target * (1 - 1e-9)

    def put(self, mesh):
        """The mesh with it."""
        return put(mesh, [self])


def put(mesh, fixes):
    """A mesh with several fixes put into it.  They share no element.  No node is ever added, so every node of theirs is one of the mesh's."""
    fixes = [f for f in fixes if f.changed]
    if not fixes:
        return mesh
    xy, attrs = mesh.xy.copy(), {k: v.copy() for k, v in mesh.node_attrs.items()}
    keep = np.ones(mesh.n_elems, bool)
    tri, src, ea, cut = [], [], [], False
    for f in fixes:
        a, m = f.area, f.mesh
        g = m.node_attrs[WORK_ATTR].astype(np.int64) - 1
        go = np.flatnonzero((f.shift > 0) | (np.abs(f.by) > 0))
        p = m.xy[go]
        if a.turned is not None:                      # longitudes as the full mesh has them
            top = 180.0 if mesh.xy[:, 0].min() < 0 else 360.0
            p = np.c_[np.where(p[:, 0] >= top, p[:, 0] - 360.0, p[:, 0]), p[:, 1]]
        s = f.shift[go] > 0
        xy[g[go[s]]] = p[s]
        for k in attrs:
            attrs[k][g[go]] = m.node_attrs[k][go]
        mine = a.elems[~a.mesh.frozen]
        keep[mine] = False
        t = g[m.tri[~m.frozen]]
        tri.append(t)
        src.append(np.full(len(t), mine[0]))
        ea.append({k: v[~m.frozen] for k, v in m.elem_attrs.items()})
        cut |= f.removed > 0
    base = mesh.with_positions(xy, attrs)
    rows = np.flatnonzero(keep)
    T = np.vstack([mesh.tri[rows], *tri])
    if len(T) == mesh.n_elems and all(f.turned == 0 and f.removed == 0 for f in fixes):
        return base                                   # the same elements: they keep their numbers
    out = base.derive(xy, T, np.arange(mesh.n_nodes), np.r_[rows, np.concatenate(src)])
    for k in out.elem_attrs:
        out.elem_attrs[k][len(rows):] = np.concatenate([a[k] for a in ea])
    return out.compact() if cut else out


class _Job:
    """One region: the part of the mesh in a plane, and what is asked of it."""

    def __init__(self, area, inside, dt, cr, velocity, quality, coast, max_turn):
        m = area.mesh.planar()
        self.area, self.first, self.dt, self.cr, self.velocity, self.coast, self.max_turn = area, m, dt, cr, velocity, coast, max_turn
        self.ids = np.sort(np.asarray(inside, np.int64)) + 1
        self.scale = self._scale(area.mesh, m)
        q = _quality(m.xy, m.tri[~m.frozen])
        self.floor = min(float(q.min()), float(quality))
        self.worst = float(q.min())
        e = m.edges[self.inside(m)[m.edges].any(axis=1)]
        self.usual = float(np.median(np.hypot(*(m.xy[e[:, 0]] - m.xy[e[:, 1]]).T)))            # the usual edge here, in the plane

    @staticmethod
    def _scale(mesh, plane):
        """Metres on the ground for one in the plane (as quality.edge_lengths measures them), at every edge's middle one."""
        from .quality import edge_lengths
        e = plane.edges
        L = np.hypot(*(plane.xy[e[:, 0]] - plane.xy[e[:, 1]]).T)
        return float(np.min(edge_lengths(mesh) / np.maximum(L, 1e-300))) if len(e) else 1.0

    def inside(self, m):
        return np.isin(m.node_attrs[WORK_ATTR], self.ids)

    def need(self, m):
        return side_for(np.asarray(m.depth, float), self.dt, self.cr, self.velocity) * SPARE / self.scale

    def short(self, m):
        """Edges at nodes inside that are too short: (rows of m.edges, their length over what they need), the worst first."""
        e, n, ins = m.edges, self.need(m), self.inside(m)
        k = np.flatnonzero(ins[e].any(axis=1))
        a, b = e[k].T
        r = np.hypot(*(m.xy[a] - m.xy[b]).T) / np.maximum(n[a], n[b])
        s = r < 1 / SPARE + (1 - 1 / SPARE) * 0.4
        o = np.argsort(r[s], kind="stable")
        return k[s][o], r[s][o]

    def score(self, m):
        """Less is better: how much is still too short, nodes with too few or too many connections, and how far elements are worse than allowed or good."""
        _, r = self.short(m)
        ins = self.inside(m) & ~m.boundary_nodes
        v = m.valence[ins]
        q = _quality(m.xy, m.tri[~m.frozen])
        return float((1 - r).sum()) + len(r), int(((v <= VALENCE[0]) | (v > VALENCE[1])).sum()), float(np.maximum(GOOD - q, 0).sum())

    def fine(self, m):
        return bool((_quality(m.xy, m.tri[~m.frozen]) >= self.floor - 1e-9).all())

    # -- moving nodes
    def spread(self, m, rounds=4, tidy=False, near=None, far=FAR):
        """Move the free nodes inside apart until no edge is too short, no farther than needed; elements stay above the floor, and new ones are made good (tidy: also when no edge is too short); near: only nodes within RINGS of these; far: how far from where they were at first,
        in usual edges, nodes go at most.
        None where that spoils an element."""
        free = self.inside(m) & ~m.locked_nodes() & ~m.fixed
        if near is not None:
            some = np.zeros(m.n_nodes, bool)
            some[near] = True
            free &= m.grow_nodes(some, RINGS)
        e = m.edges
        e = e[free[e].any(axis=1)]
        t = m.tri[free[m.tri].any(axis=1)]
        idx = np.flatnonzero(free)
        if not len(idx) or not tidy and not len(self.short(m)[0]):
            return m if self.fine(m) else None
        P0, had = m.xy.copy(), self._known(m, t)
        size = np.median(np.hypot(*(P0[e[:, 0]] - P0[e[:, 1]]).T))
        home = self.first.xy[np.searchsorted(self.first.node_attrs[WORK_ATTR], m.node_attrs[WORK_ATTR][idx])]
        good = np.where(had, np.minimum(_quality(P0, t), GOOD), GOOD)
        good = np.maximum(good, min(self.floor + 0.05, GOOD))
        now, left = m, np.inf
        for _ in range(rounds):
            _stop_check()
            n = self.need(now)
            P = _apart(P0, now.xy, idx, e, np.maximum(n[e[:, 0]], n[e[:, 1]]), t, good, size, home, far * self.usual, self.floor + 0.02)
            now = m.with_positions(P)
            moved = idx[(P[idx] != P0[idx]).any(axis=1)]
            now = self._depths(now, moved)
            if not self.fine(now):
                return None
            k = len(self.short(now)[0])
            if not k or k > 0.7 * left:               # done, or going on gains nothing
                break
            left = k
        return now

    def _known(self, m, t):
        """Which elements were there from the start."""
        w = np.sort(m.node_attrs[WORK_ATTR][t], axis=1)
        f = np.sort(self.first.node_attrs[WORK_ATTR][self.first.tri], axis=1)
        return np.isin(w.astype(np.int64).view([("", np.int64)] * 3).ravel(), f.astype(np.int64).view([("", np.int64)] * 3).ravel())

    def _depths(self, m, nodes):
        """Depths (and other values) of moved nodes, from the mesh as it was."""
        m.node_attrs = {k: v.copy() for k, v in m.node_attrs.items()}
        return _resample_attrs(self.first, m, nodes)

    def _afresh(self, m):
        """The same for every node that is not where it was."""
        at = np.searchsorted(self.first.node_attrs[WORK_ATTR], m.node_attrs[WORK_ATTR])
        return self._depths(m, np.flatnonzero((m.xy != self.first.xy[at]).any(axis=1)))

    # -- turning an edge
    def turn(self, m, k):
        """The mesh with edge k turned, or None."""
        t0, t1 = m.edge_elems[k] if m.edge_count[k] == 2 else (-1, -1)
        a, b = m.edges[k]
        if t0 < 0 or t1 < 0 or m.frozen[[t0, t1]].any() or m.is_constraint_edge([a], [b])[0]:
            return None
        c, d = (int(np.setdiff1d(m.tri[t], [a, b])[0]) for t in (t0, t1))
        if (m.adjacency.indices[m.adjacency.indptr[c]:m.adjacency.indptr[c + 1]] == d).any():
            return None
        n = self.need(m)
        if np.hypot(*(m.xy[c] - m.xy[d])) < max(n[c], n[d]) * 0.8:
            return None
        rows = np.array([[c, a, d], [d, b, c]])
        q = _quality(m.xy, rows)
        if (q < 0).all():
            rows = rows[:, ::-1]
            q = -q
        if (q <= 0.02).any():
            return None
        t = m.tri.copy()
        t[[t0, t1]] = rows
        return m.derive(m.xy, t, np.arange(m.n_nodes), np.arange(m.n_elems))

    # -- removing a node
    def close(self, m, k, removable, lock, ed=None):
        """Every way of closing edge k: [(mesh, whether a shoreline node went)].  With ed, the first that works is put into it: whether one did."""
        a, b = (int(v) for v in m.edges[k])
        P, bnd, ways = m.xy, m.boundary_nodes, []
        if not (lock[a] and lock[b]):
            ways = [(a, b, P[b])] if lock[b] else [(b, a, P[a])] if lock[a] else [(a, b, 0.5 * (P[a] + P[b])), (a, b, P[b]), (b, a, P[a])]
        elif self.coast and bnd[a] and bnd[b]:
            ways = [(u, v, P[v]) for u, v in ((a, b), (b, a)) if removable[u]]
        out = []
        for floor in (0.3, 0.02):
            for u, v, at in ways:
                e = _Edit(m) if ed is None else ed
                if _try_collapse(m, e, u, v, at, m.adjacency, q_floor=floor):
                    if ed is not None:
                        return True
                    out.append((e.finish(), bool(bnd[u])))
            if out:
                break
        return out if ed is None else False

    def _locks(self, m):
        from .meshops import along_coast
        ins = self.inside(m)
        return along_coast(m, m.xy, self.max_turn) & ins if self.coast else np.zeros(m.n_nodes, bool), m.locked_nodes() | m.fixed | ~ins

    def work(self, move=True, flip=True, remove=True):
        """(the mesh in the plane, edges turned, nodes removed, of them on a shoreline)."""
        m = self.first
        settle = (lambda q, near: self.spread(q, tidy=True, near=near)) if move else (lambda q, near: q if self.fine(q) else None)
        best = (m, 0, 0, 0)
        if not len(self.short(m)[0]):
            return best
        ways = ([lambda: (self.spread(m), 0, 0, 0)] if move else []) + ([lambda: self._rework(m, settle, True, False)] if flip else []) + ([lambda: self._rework(m, settle, flip, True)] if remove else [])
        for way in ways + ([lambda: (self.spread(m, far=np.inf), 0, 0, 0)] if move else []):        # going far comes last
            got = way()
            if got[0] is not None and self._better(got[0], best[0]):
                best = got
                if not len(self.short(best[0])[0]):
                    break
        return best

    def _better(self, a, b):
        return self.score(a)[0] < self.score(b)[0] - 1e-6

    def _rework(self, m, settle, flip, remove):
        """Turn edges and close others up, letting the nodes round them settle after each, until nothing is too short or nothing helps."""
        turned = removed = coastal = 0
        refused, vain, lot = set(), 0, 1 << 30                 # lot: how many edges are closed at a time where there are many
        row = lambda q, ids: np.flatnonzero(np.isin(q.node_attrs[WORK_ATTR], ids))
        while True:
            _stop_check()
            k, _ = self.short(m)
            names = np.sort(m.node_attrs[WORK_ATTR][m.edges[k]], axis=1)
            todo = [(int(i), tuple(n)) for i, n in zip(k, names.tolist()) if tuple(n) not in refused]
            if not todo:
                break
            removable, lock = self._locks(m)
            if remove and lot > 1 and len(todo) > ONE_BY_ONE:
                ed, taken, c = _Edit(m), [], 0
                for i, n in todo:
                    if len(taken) >= lot:
                        break
                    if self.close(m, i, removable, lock, ed):
                        taken.append(n)
                        c += int(m.boundary_nodes[m.edges[i]].all() and lock[m.edges[i]].all())
                    elif not ed.busy_nodes[m.edges[i]].any():
                        refused.add(n)
                if taken:
                    q = settle(self._afresh(ed.finish()), None)
                    if q is not None and self._better(q, m):
                        m, removed, coastal, lot = q, removed + len(taken), coastal + c, max(lot, 2 * len(taken))
                    else:
                        lot = len(taken) // 4         # something was spoilt: fewer at a time
                continue
            now, pick = self.score(m), None
            i, n = todo[0]
            ends = m.node_attrs[WORK_ATTR][np.unique(m.tri[m.edge_elems[i][m.edge_elems[i] >= 0]])]
            ways = [(self.turn(m, i), 1, 0, 0)] if flip else []
            if remove:
                ways += [(self._afresh(q), 0, 1, int(c)) for q, c in self.close(m, i, removable, lock)]
            for q, *what in ways:
                r = settle(q, row(q, ends)) if q is not None else None
                if r is None:
                    continue
                key = self.score(r)
                if key[0] < now[0] - 1e-6 and (pick is None or key < pick[0]):
                    pick = (key, r, what)
            if pick is None:
                refused.add(n)
                vain += 1
                if vain >= VAIN:                      # a place that wants another mesh, not a small change
                    break
                continue
            m, vain = pick[1], 0
            turned, removed, coastal = turned + pick[2][0], removed + pick[2][1], coastal + pick[2][2]
        return m, turned, removed, coastal

    # -- the bed
    def shoal(self, m, most, fade):
        """(the mesh with the bed made shallower, by how much at each node).  The least rise that every short edge needs, within `most` percent of the depth, spread smoothly over `fade` metres."""
        from .carry import _held
        e, h, ins = m.edges, np.asarray(m.depth, float), self.inside(m)
        L = np.hypot(*(m.xy[e[:, 0]] - m.xy[e[:, 1]]).T) * self.scale
        near = np.full(m.n_nodes, np.inf)
        np.minimum.at(near, e[:, 0], L)
        np.minimum.at(near, e[:, 1], L)
        may = ins & ~_held(m) & (h > 1)
        top = np.maximum(np.minimum(h * (1 - most / 100), h), 1.0)
        # where the limit keeps some node from getting there, the others are raised no more than for what that one allows: more would gain nothing
        can = self.dt * near / (side_for(np.where(may, top, h), self.dt, self.cr, self.velocity) * SPARE)
        aim = min(self.dt, float(can[ins].min(initial=np.inf)))
        if aim < WORTH * float((self.dt * near / (side_for(h, self.dt, self.cr, self.velocity) * SPARE))[ins].min(initial=np.inf)):
            return m, np.zeros(m.n_nodes)
        want = np.maximum(depth_for(near / SPARE, aim, self.cr, self.velocity), 1.0)
        rise = np.where(may & (want < h - 1e-6), h - np.maximum(want, top), 0.0)
        by = _smooth_over(m, L, rise, np.where(may, h - top, 0.0), fade)
        by[by <= SEEN] = 0
        out = m.with_positions(m.xy, {**m.node_attrs, "depth": h - by})
        return out, by

    # -- why not
    def reasons(self, m, coast, remove, bed, most, raised=None):
        k, _ = self.short(m)
        out = {}
        if len(k) >= VAIN and remove and not bed:
            return {MANY: len(k)}
        lock, ins, bnd = m.locked_nodes() | m.fixed, self.inside(m), m.boundary_nodes
        e = m.edges[k]
        n = side_for(1.0, self.dt, self.cr, self.velocity) / self.scale
        L = np.hypot(*(m.xy[e[:, 0]] - m.xy[e[:, 1]]).T)
        for (a, b), l in zip(e, L):
            if bed:
                was = m.depth[[a, b]] + (raised[[a, b]] if raised is not None else 0)
                if l < n * SPARE or (was <= 1).all():
                    w = "too short even in 1 m of water"
                elif raised is None or (raised[[a, b]] >= was * most / 100 - 1e-6).any() or not (raised > 0).any():
                    w = f"it would take more than {most:.3g}% of the depth"
                else:                                 # held back by others only
                    continue
            elif not ins[a] or not ins[b]:
                w = "the edge goes out of the region"
            elif m.fixed[a] and m.fixed[b]:
                w = "both ends lie on a line that is kept"
            elif bnd[a] and bnd[b]:
                w = "both ends lie on the shoreline" + ("" if m.edge_count[k[0]] == 1 or not coast else ", which would change there")
            elif not remove:
                w = "no room to move the nodes apart; removing nodes may do it"
            elif lock[a] or lock[b]:
                w = "the shoreline is too close"
            else:
                w = "elements there would get worse than allowed"
            out[w] = out.get(w, 0) + 1
        return dict(sorted(out.items(), key=lambda q: -q[1]))


def _apart(P0, P, idx, e, need, t, good, size, home, far, floor):
    """New positions: the least of (how much edges are too short) + (how much elements are worse than `good`) + a little of (how far nodes went),
    and no farther than `far` from home."""
    use = np.unique(np.r_[idx, e.ravel(), t.ravel()])            # only what takes part, numbered afresh
    e, t, idx0 = np.searchsorted(use, e), np.searchsorted(use, t), idx
    idx, X, start, first = np.searchsorted(use, idx), P[use], P[idx0], P0[idx0]
    to = np.concatenate([e[:, 0], e[:, 1], t[:, 0], t[:, 1], t[:, 2]])

    def f(x):
        X[idx] = x.reshape(-1, 2) * size + first
        d = X[e[:, 0]] - X[e[:, 1]]
        L = np.maximum(np.hypot(*d.T), 1e-12)
        s = np.maximum(1.001 - L / need, 0)
        F = 60 * float(s @ s)
        w = (-120 * s / need / L)[:, None] * d
        g = [w, -w]
        a, b, c = X[t[:, 0]], X[t[:, 1]], X[t[:, 2]]
        A2 = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
        l2 = np.maximum(((b - a) ** 2).sum(1) + ((c - b) ** 2).sum(1) + ((a - c) ** 2).sum(1), 1e-12)
        q = 2 * math.sqrt(3) * A2 / l2
        u = np.maximum(good - q, 0)
        v = np.maximum(floor - q, 0)                  # the floor weighs more than anything: short edges give way to it
        F += 40 * float(u @ u) + 2000 * float(v @ v)
        k = -80 * u - 4000 * v
        for p, r, o in ((a, b, c), (b, c, a), (c, a, b)):        # the area grows with a corner's distance from the side opposite
            dA = np.c_[r[:, 1] - o[:, 1], o[:, 0] - r[:, 0]]
            dl = 2 * (2 * p - r - o)
            g.append((k * 2 * math.sqrt(3) / l2)[:, None] * dA - (k * q / l2)[:, None] * dl)
        g = np.vstack(g)
        g = np.c_[np.bincount(to, g[:, 0], len(use)), np.bincount(to, g[:, 1], len(use))]
        if np.isfinite(far):
            v = X[idx] - home
            r = np.hypot(*v.T)
            o = np.maximum(r - far, 0) / size
            F += 200 * float(o @ o)
            g[idx] += (400 * o / size / np.maximum(r, 1e-12))[:, None] * v
        y = x * 1e-3
        F += float(x @ y)
        return F, (g[idx] * size).ravel() + 2 * y
    r = minimize(f, ((start - first) / size).ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 200, "maxfun": 300, "ftol": 1e-9, "gtol": 1e-7})
    d = r.x.reshape(-1, 2)
    d[np.hypot(*d.T) < 1e-3] = 0                      # a thousandth of an edge is no move
    out = P0.copy()
    out[idx0] = d * size + first
    return out


def _smooth_over(m, L, least, most, fade):
    """The smoothest rise that is nowhere less than `least` nor more than `most`, and fades out over `fade` metres."""
    idx = np.flatnonzero(most > 0)
    out = np.zeros(m.n_nodes)
    if not len(idx) or not (least > 0).any():
        return out
    e = m.edges
    k = (most[e] > 0).any(axis=1)
    e, w = e[k], 1 / np.maximum(L[k], 1e-9)
    n = m.n_nodes
    K = sparse.csr_matrix((np.r_[w, w, -w, -w], (np.r_[e[:, 0], e[:, 1], e[:, 0], e[:, 1]], np.r_[e[:, 0], e[:, 1], e[:, 1], e[:, 0]])), shape=(n, n))
    near = np.bincount(e.ravel(), np.repeat(L[k], 2), n)
    K = (K + sparse.diags(near / (4 * max(fade / 3, 1e-9) ** 2)))[idx][:, idx].tocsr()
    top = float(least.max())

    def f(x):
        y = K @ x
        return 0.5 * float(x @ y), y
    lo, hi = least[idx] / top, np.maximum(most[idx], least[idx]) / top
    r = minimize(f, np.clip(lo, lo, hi), jac=True, method="L-BFGS-B", bounds=np.c_[lo, hi], options={"maxiter": 2000, "ftol": 1e-12, "gtol": 1e-10})
    out[idx] = r.x * top
    return out


def fit(mesh: Mesh, outline, dt, *, cr=LIMIT, velocity="om2d", move=True, flip=True, remove=True, bed=False, quality=QUALITY, coast=True, max_turn=25.0, most=SHALLOWER, fade=None, area=None):
    """Work out what makes the nodes inside an outline allow the time step dt, without changing the mesh: a Fix, or None where the outline holds no node.

    outline: corners in the mesh's own coordinates (outline_of); move, flip, remove, bed: what may be done; quality: no element is made worse than this, or than the worst already is;
    coast, max_turn: shoreline nodes may be removed where the shoreline turns by less than this (degrees); most: percent of its depth that a node may be made shallower;
    fade: metres over which that fades out (default FADE times the usual edge there); area: area_of(mesh, outline), if there is one already."""
    if mesh.depth is None or not np.any(mesh.depth):
        raise ValueError("the time step depends on the depth: interpolate the depths first")
    if not dt > 0:
        raise ValueError("the time step must be more than zero")
    if not cr > 0:
        raise ValueError("the largest Courant number must be more than zero")
    if not 0 <= most < 100:
        raise ValueError("the bed can be made shallower by 0 to 100 percent")
    if not 0 < quality < 1:
        raise ValueError("the lowest quality lies between 0 and 1")
    if fade is not None and not fade > 0:
        raise ValueError("the distance over which the bed fades out must be more than zero")
    area, inside = area_of(mesh, outline) if area is None else area
    if area is None:
        return None
    job = _Job(area, inside, float(dt), float(cr), velocity, quality, coast, max_turn)
    low = lambda m: float(steps(m, cr, velocity).node[job.inside(m)].min(initial=np.inf))
    m, turned, removed, coastal = job.work(move, flip, remove) if move or flip or remove else (job.first, 0, 0, 0)
    raised = None
    if bed and len(job.short(m)[0]):
        m, raised = job.shoal(m, float(most), float(fade) if fade is not None else FADE * job.usual * job.scale)
    left = job.reasons(m, coast, remove, bed, float(most), raised)
    q = float(_quality(m.xy, m.tri[~m.frozen]).min())
    now = m.native(area.mesh)
    out = Fix(np.asarray(outline, float).reshape(-1, 2), area, now, float(dt), float(cr), low(area.mesh), low(now), turned, removed, coastal, (job.worst, q), left,
              {"move": move, "flip": flip, "remove": remove, "bed": bed, "quality": quality, "coast": coast, "most": most, "fade": fade}, velocity, raised)
    return out


def fix_all(mesh: Mesh, dt, *, cr=LIMIT, velocity="om2d", rings=RINGS, only=None, say=None, **options):
    """Make a mesh allow the time step dt: a fix for every place in its way, put into the mesh.  options: as for fit; only(position): places to work on; say(done, of): progress.

    Returns an OpResult; info: before, after (seconds), places (how many there were), fixed, moved, turned, removed, coastal, shallower (how many), left ([{at, limit, why}]), fits (each Fix), message."""
    was = steps(mesh, cr, velocity)
    groups = was.groups(dt)
    wanted = (lambda g: True) if only is None else (lambda g: bool(only(mesh.xy[g[was.node[g].argmin()]])))
    total = sum(1 for g in groups if wanted(g))
    info = {"before": was.now, "after": was.now, "places": total, "fixed": 0, "moved": 0, "turned": 0, "removed": 0, "coastal": 0, "shallower": 0, "left": [], "fits": []}
    now, gone, why, once, done = mesh, [], [], [], 0           # gone: outlines in which nothing more can be done; once: tried, and tried again with a wider one
    raised = 0.0
    for _ in range(50):
        S = steps(now, cr, velocity)
        fits, used = [], np.zeros(now.n_elems, bool)
        waits = False
        for g in S.groups(dt):
            _stop_check()
            at = now.xy[g[S.node[g].argmin()]]                  # its tightest node
            if only is not None and not only(at) or any(_holds(now, o, at) for o in gone):
                continue
            again = any(_holds(now, o, at) for o in once)
            o = outline_of(now, g, 2 * rings if again else rings)
            area = area_of(now, o)
            if area[0] is None:
                gone.append(o)
                why.append("it goes out of the mesh")
                continue
            if used[area[0].elems].any():
                waits = True
                continue
            used[area[0].elems] = True
            f = fit(now, o, dt, cr=cr, velocity=velocity, area=area, **options)
            if f.changed and f.dt > f.was * (1 + 1e-9):
                fits.append(f)
                info["fits"].append(f)
                raised = max(raised, float(f.bed.max()) if f.bed is not None else 0.0)
                for k in ("moved", "turned", "removed", "coastal", "shallower"):
                    info[k] += getattr(f, k)
            if not f.done and not again and MANY not in f.left:
                once.append(o)
                waits = True
            elif not f.done:                          # it stays as this left it
                gone.append(o)
                why.append(next(iter(f.left), "elements there would get worse than allowed"))
            done += 1
            if say:
                say(min(done, total), total)
        now = put(now, fits)
        if not fits and not waits:
            break
    after = steps(now, cr, velocity)
    for g in after.groups(dt):
        at = now.xy[g[after.node[g].argmin()]]
        if only is None or only(at):
            info["left"].append({"at": at.tolist(), "limit": float(after.node[g].min()), "nodes": len(g), "why": next((w for o, w in zip(gone, why) if _holds(now, o, at)), "elements there would get worse than allowed")})
    n = len(info["left"])
    info.update(after=after.now, fixed=max(total - n, 0), remaining=n)
    changed = info["moved"] + info["turned"] + info["removed"] + info["shallower"]
    s = lambda n, one, many=None: f"{n:,} {one if n == 1 else many or one + 's'}"
    if not total:
        info["message"] = f"Nothing is in the way of {dt:.3g} s."
    elif not changed:
        info["message"] = f"Nothing could be changed: {s(n, 'place')} still in the way of {dt:.3g} s."
    else:
        bits = [s(info["moved"], "node") + " moved"] * (info["moved"] > 0) + [s(info["turned"], "edge") + " turned"] * (info["turned"] > 0) + \
               [s(info["removed"], "node") + " removed" + (f" ({info['coastal']} on the shoreline)" if info["coastal"] else "")] * (info["removed"] > 0) + \
               [s(info["shallower"], "node") + f" shallower (at most {raised:.2g} m)"] * (info["shallower"] > 0)
        info["message"] = f"The mesh allows {after.now:.3g} s now (it was {was.now:.3g} s): " + ", ".join(bits) + (f"; {s(n, 'place')} of {total:,} still in the way of {dt:.3g} s" if n else "") + "."
    return OpResult(now, "stepfix", changed, info)


def _holds(mesh, outline, at):
    to = _Plane(mesh, outline[0])
    return bool(inpoly(to(at), ring_edges([to(outline)]))[0])


# ----------------------------------------------------------------------------- what the change does to the flow
def flow(F, mesh, place=None, level=0.0, widest=2000.0):
    """How the channels through a region carry with a fix, against the mesh as it is (not the elevation model): (sections, percent they lose at most, percent they gain at most), or None
    where no channel of at most `widest` metres goes through it.  mesh: the whole mesh; place(positions): longitude and latitude, for a mesh in another coordinate system."""
    from .carry import TIP
    from .conveyance import Locator, _metres, check
    from .crs import CRS, lonlat_to_merc, merc_to_lonlat
    from .geodata import RasterLayer
    if place is None:
        if not mesh.geographic:
            return None
        place = lambda xy: np.asarray(xy, float)
    ring = lonlat_to_merc(*place(F.outline).T)
    m = float(_metres(ring.mean(axis=0)[None])[0])
    M = lonlat_to_merc(*place(mesh.xy).T)
    lo, hi = ring.min(axis=0) - 0.6 * widest / m, ring.max(axis=0) + 0.6 * widest / m
    k = np.flatnonzero(((M >= lo) & (M <= hi)).all(axis=1))
    es = np.union1d(mesh.ring_elements(k, 1), F.area.elems)
    T = M[mesh.tri[es]]
    where, d = Locator(T), np.asarray(mesh.depth, float)[mesh.tri[es]]
    side = float(np.median(np.hypot(*(T[:, 0] - T[:, 1]).T))) * m
    c = max(side / 6, float((hi - lo).max()) * m / 700)
    corners = lambda a, b: np.sort(merc_to_lonlat(np.array([a[0], b[0]]), np.array([a[1], b[1]])), axis=0)         # south-west, north-east
    A, B = corners(lo, hi)
    dy = c / 111194.93
    dx = dy / max(math.cos(math.radians((A[1] + B[1]) / 2)), 0.05)
    X, Y = np.arange(A[0], B[0], dx), np.arange(B[1], A[1], -dy)
    x, y = np.meshgrid(X, Y)
    e, w = where(lonlat_to_merc(x.ravel(), y.ravel()))
    z = np.where(e >= 0, -(d[np.maximum(e, 0)] * w).sum(axis=1), 5.0).reshape(x.shape).astype(np.float32)      # land where there is no mesh
    L = RasterLayer("the mesh as it is", "", CRS.geographic(), len(X), len(Y), float(X[0]), float(Y[0]), dx, -dy, lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])
    edges = ring_edges([ring])
    inside = lambda q: inpoly(lonlat_to_merc(q[:, 0], q[:, 1]), edges)
    whole = mesh.subset_elements(es) if len(es) < mesh.n_elems else mesh
    box = corners(ring.min(axis=0), ring.max(axis=0)).ravel().tolist()
    how = dict(box=box, level=level, widest=widest, wanted=inside, gap=0, closer=0.5)
    try:
        C = check(whole, [L], lonlat=place(whole.xy), **how)
        if not len(C):
            return None
        new = put(mesh, [F])
        N = lonlat_to_merc(*place(new.xy).T)
        q = np.flatnonzero(((N >= lo) & (N <= hi)).all(axis=1))
        new = new.subset_elements(new.ring_elements(q, 1)) if len(q) < new.n_nodes else new
        D = check(new, [L], lonlat=place(new.xy), **how)
    except ValueError:
        return None
    if len(C) != len(D):
        return None
    k = C.conv_mesh >= TIP * np.median(C.conv_mesh)   # not the head of a creek, where next to nothing flows
    c = 100 * (D.conv_mesh[k] / np.maximum(C.conv_mesh[k], 1e-12) - 1)
    return int(len(c)), float(max(-c.min(), 0)), float(max(c.max(), 0))
