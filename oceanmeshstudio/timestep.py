"""Which places hold the time step down, and what mending them would gain.

The Courant number at a node is the time step times the speed of a long wave there (as OceanMesh2D's CalcCFL) over the shortest edge that meets in
the node.  Turned round, every node has a largest time step at which it stays within a limit, and the smallest of them all is the mesh's.  It is
often held down by a handful of short edges in deep water.

    from oceanmeshstudio import read_mesh, timestep
    m = read_mesh("fort.14")
    S = timestep.steps(m, cr=0.5)
    S.now                                     # seconds: what the whole mesh allows
    S.without(10)                             # and without its 10 tightest nodes
    S.places(2.0)                             # what stands in the way of 2 s, tightest first

Author: Keith Roberts.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .mesh import Mesh
from .quality import GRAVITY, courant_number, node_min_edge

LIMIT = 0.5                                          # largest Courant number, as OceanMesh2D


@dataclass
class Steps:
    mesh: Mesh
    cr: float
    node: np.ndarray                                  # the largest time step at each node, seconds (infinite where no element is)
    edge: np.ndarray                                  # its shortest edge, metres

    def __post_init__(self):
        self.order = np.argsort(self.node, kind="stable")[:int(np.isfinite(self.node).sum())]

    @property
    def now(self):
        """The largest time step of the whole mesh."""
        return float(self.node[self.order[0]]) if len(self.order) else float("nan")

    def without(self, n):
        """The largest time step if the n tightest nodes were mended."""
        return float(self.node[self.order[min(int(n), len(self.order) - 1)]]) if len(self.order) else float("nan")

    def ladder(self):
        """(nodes mended, time step) for 0, 1, 2, 5, 10, 20, 50, ... up to a tenth of the mesh."""
        out, n, k = [(0, self.now)], len(self.order), 1
        while k <= max(n // 10, 1) and k < n:
            out += [(q, self.without(q)) for q in (k, 2 * k, 5 * k) if q <= max(n // 10, 1) and q < n]
            k *= 10
        return out

    def table(self, target=None, more=3):
        """(time step, nodes to fix to reach it): what the mesh allows now, the target, and up to `more` round time steps above it, as long as they take no more than a tenth
        of the mesh (but always one above what it allows)."""
        if not len(self.order):
            return []
        t = self.node[self.order]
        count = lambda dt: int((t < dt * (1 - 1e-9)).sum())
        top = max(self.now, float(target or 0))
        out = [(self.now, 0)] + ([(top, count(top))] if top > self.now * (1 + 1e-9) else [])
        p = 10.0 ** float(np.floor(np.log10(top)))
        for dt in [round(q * p * k, 10) for k in (1, 10) for q in (1, 1.5, 2, 3, 5, 7)]:
            if dt > top * 1.05 and more > 0 and (len(out) == 1 or count(dt) <= max(len(t) // 10, 1)):
                out.append((dt, count(dt)))
                more -= 1
        return out

    def suggest(self):
        """A time step worth aiming for: what is left when one node in a thousand (at least 10) is mended, rounded down to two figures."""
        t = self.without(max(10, len(self.order) // 1000))
        if not np.isfinite(t) or t <= 0:
            return t
        p = 10.0 ** (np.floor(np.log10(t)) - 1)
        return float(max(round(np.floor(t / p * (1 + 1e-9)) * p, 10), self.now))

    def _groups(self, dt):
        """Groups of joined nodes that do not allow dt: (the nodes, the group of each, for every group the row of its tightest node: tightest group first)."""
        bad = np.flatnonzero(self.node < dt * (1 - 1e-9))
        if not len(bad):
            return bad, np.zeros(0, int), np.zeros(0, int)
        at = np.full(self.mesh.n_nodes, -1)
        at[bad] = np.arange(len(bad))
        e = at[self.mesh.edges]
        e = e[(e >= 0).all(axis=1)]
        lab = connected_components(coo_matrix((np.ones(len(e), np.int8), e.T), (len(bad),) * 2), directed=False)[1]
        o = np.argsort(self.node[bad], kind="stable")
        return bad, lab, o[np.sort(np.unique(lab[o], return_index=True)[1])]

    def groups(self, dt):
        """The nodes of every place in the way of dt, in the order of places()."""
        bad, lab, first = self._groups(dt)
        o = np.argsort(lab, kind="stable")
        parts = np.split(bad[o], np.cumsum(np.bincount(lab))[:-1]) if len(bad) else []
        return [parts[lab[i]] for i in first]

    def places(self, dt, most=200):
        """What stands in the way of a time step dt: groups of joined nodes that do not allow it, tightest first.  Each is a dictionary: node (its tightest one,
        from 0), xy, limit (seconds), edge (metres, the shortest there), needs (metres: how long that edge would have to be), depth, nodes (how many).
        Returns (the first `most`, how many there are, how many nodes)."""
        bad, lab, first = self._groups(dt)
        if not len(bad):
            return [], 0, 0
        m, n = self.mesh, len(first)
        many = np.bincount(lab, minlength=n)
        out = []
        for i in first[:most]:
            v = int(bad[i])
            out.append({"node": v, "xy": m.xy[v].tolist(), "limit": float(self.node[v]), "edge": float(self.edge[v]), "needs": float(self.edge[v] * dt / self.node[v]),
                        "depth": float(m.depth[v]) if m.depth is not None else 0.0, "nodes": int(many[lab[i]])})
        return out, int(n), int(len(bad))


def side_for(depth, dt, cr=LIMIT, velocity="om2d"):
    """Metres an edge must have to allow a time step in water of some depth (positive down; under 1 m counts as 1 m)."""
    h = np.maximum(depth, 1.0)
    return dt * (np.sqrt(GRAVITY * h) + (np.sqrt(GRAVITY / h) if velocity == "om2d" else float(velocity))) / cr


def depth_for(side, dt, cr=LIMIT, velocity="om2d"):
    """The other way round: the deepest water in which an edge allows a time step.  Less than 1 where it does not even in 1 m."""
    u = np.asarray(side, float) * cr / dt
    if velocity != "om2d":
        return np.maximum(u - float(velocity), 0) ** 2 / GRAVITY
    u = u / np.sqrt(GRAVITY)                          # sqrt(h) + 1 / sqrt(h), which is 2 at 1 m
    return np.where(u >= 2, ((u + np.sqrt(np.maximum(u * u - 4, 0))) / 2) ** 2, (u / 2) ** 2)


def steps(mesh: Mesh, cr=LIMIT, velocity="om2d"):
    """The largest time step at every node for a Courant number of at most cr.  The mesh needs depths."""
    if mesh.depth is None or not np.any(mesh.depth):
        raise ValueError("the time step depends on the depth: interpolate the depths first")
    if not cr > 0:
        raise ValueError("the largest Courant number must be more than zero")
    L = node_min_edge(mesh)
    with np.errstate(divide="ignore"):
        t = cr / courant_number(mesh, 1.0, velocity)
    return Steps(mesh, float(cr), np.where(np.isfinite(L), t, np.inf), L)


def mend(mesh: Mesh, dt, cr=LIMIT, velocity="om2d", rounds=8, coast=True, max_turn=25.0):
    """Remove nodes on short edges (meshops.bound_courant) until the mesh allows dt, a round at a time, because the smoothing after one can shorten an
    edge again.  It ends when dt is reached, or when a round leaves no fewer nodes in the way.  Kept lines and weirs stay.  Returns an OpResult with the mesh with the fewest
    nodes in the way; info: before, after (seconds), places and nodes left, message."""
    from .meshops import bound_courant
    from .operators import OpResult
    was = steps(mesh, cr, velocity)
    left = was.places(dt, 0)[1:]
    best, at, done, worse = mesh, was, 0, 0
    m, changed = mesh, 0
    for k in range(rounds):
        if at.now >= dt or worse > 1:
            break
        r = bound_courant(m, dt, cr * 0.97 ** k, coast=coast, max_turn=max_turn)
        if not r.changed:
            break
        m, changed = r.mesh, changed + r.changed
        s = steps(m, cr, velocity)
        now = s.places(dt, 0)[1:]
        if now[1] < left[1]:
            best, at, left, done, worse = m, s, now, changed, 0
        else:
            worse += 1
    n = mesh.n_nodes - best.n_nodes
    say = (f"the mesh allows {at.now:.3g} s now (it was {was.now:.3g} s): {n:,} node{'s' if n != 1 else ''} removed" if done else "removing nodes gains nothing here")
    if left[1]:
        say += f"; {left[0]:,} place{'s' if left[0] != 1 else ''} still in the way of {dt:.3g} s, on kept lines, sharp corners or in narrow water"
    return OpResult(best, "timestep", done, {"before": was.now, "after": at.now, "places": left[0], "nodes": left[1], "message": say[:1].upper() + say[1:]})
