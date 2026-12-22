"""Working on part of a large mesh.

A work area is a small mesh of its own: the elements asked for and two rings of locked elements round them.  Every
tool works on it as on any mesh.  Because the rings do not change, putting the area back only replaces the rows of the
full mesh's tables that differ; nothing is checked, sorted or copied for the rest of the mesh.  A Change holds such rows, and
applying one gives the Change that takes it back, which is how undo reaches across areas.

Numbering: nodes and elements that are kept keep their numbers.  New ones take the numbers of removed ones, then follow at the
end; when fewer are left than before, the last ones of the mesh move into the gaps.

Author: Keith Roberts.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .mesh import WORK_ATTR, BoundaryString, Mesh

MOST = 200_000                              # elements asked for in one area


@dataclass
class Change:
    """New values for some rows of a mesh's tables, and its new size."""
    n_nodes: int
    n_elems: int
    nodes: np.ndarray                       # rows written
    xy: np.ndarray
    node_attrs: dict
    fixed: np.ndarray
    elems: np.ndarray
    tri: np.ndarray
    elem_attrs: dict
    frozen: np.ndarray
    boundaries: list
    constraints: np.ndarray
    node_moves: tuple = (np.zeros(0, np.int64), np.zeros(0, np.int64))      # numbers that changed: from, to
    elem_moves: tuple = (np.zeros(0, np.int64), np.zeros(0, np.int64))
    node_of: np.ndarray | None = None       # the full mesh's number of each node and element of the area put back
    elem_of: np.ndarray | None = None

    @property
    def nbytes(self):
        a = [self.nodes, self.xy, self.fixed, self.elems, self.tri, self.frozen, *self.node_attrs.values(), *self.elem_attrs.values()]
        return int(sum(v.nbytes for v in a))


def roomy(a):
    """A copy of a table with spare rows behind it, so that it can grow a little without being copied."""
    n = len(a)
    b = np.empty((n + n // 50 + 1000,) + a.shape[1:], a.dtype)
    b[:n] = a
    return b[:n]


def own_copy(mesh: Mesh):
    """A copy whose tables may be written in place."""
    return Mesh(roomy(mesh.xy), roomy(mesh.tri), {k: roomy(v) for k, v in mesh.node_attrs.items()},
                {k: roomy(v) for k, v in mesh.elem_attrs.items()}, list(mesh.boundaries), roomy(mesh.fixed), roomy(mesh.frozen),
                mesh.geographic, mesh.projection, mesh.title, mesh.constraints)


def sized(a, n):
    """The table with n rows: the same memory where it has room, else a new roomy copy.  Added rows are zero."""
    k = len(a)
    if k >= n:
        return a[:n]
    b = a.base
    if not (isinstance(b, np.ndarray) and b.dtype == a.dtype and b.shape[1:] == a.shape[1:] and b.strides == a.strides
            and b.ctypes.data == a.ctypes.data and len(b) >= n):
        b = np.empty((n + n // 50 + 1000,) + a.shape[1:], a.dtype)
        b[:k] = a
    b[k:n] = 0
    return b[:n]


def apply(mesh: Mesh, c: Change):
    """Write a change into a mesh made by own_copy (its tables are used again).  Returns (the mesh, the change that takes
    it back)."""
    n0, m0 = mesh.n_nodes, mesh.n_elems
    # what is overwritten or cut off
    ni = np.union1d(c.nodes[c.nodes < n0], np.arange(c.n_nodes, n0))
    ei = np.union1d(c.elems[c.elems < m0], np.arange(c.n_elems, m0))
    back = Change(n0, m0, ni, mesh.xy[ni].copy(), {k: v[ni].copy() for k, v in mesh.node_attrs.items()}, mesh.fixed[ni].copy(),
                  ei, mesh.tri[ei].copy(), {k: v[ei].copy() for k, v in mesh.elem_attrs.items()}, mesh.frozen[ei].copy(),
                  mesh.boundaries, mesh.constraints, c.node_moves[::-1], c.elem_moves[::-1])
    xy, tri, fixed, frozen = sized(mesh.xy, c.n_nodes), sized(mesh.tri, c.n_elems), sized(mesh.fixed, c.n_nodes), sized(mesh.frozen, c.n_elems)
    na = {k: sized(v, c.n_nodes) for k, v in mesh.node_attrs.items()}
    ea = {k: sized(v, c.n_elems) for k, v in mesh.elem_attrs.items()}
    xy[c.nodes], fixed[c.nodes] = c.xy, c.fixed
    tri[c.elems], frozen[c.elems] = c.tri, c.frozen
    for k in na:
        na[k][c.nodes] = c.node_attrs[k]
    for k in ea:
        ea[k][c.elems] = c.elem_attrs[k]
    return Mesh(xy, tri, na, ea, c.boundaries, fixed, frozen, mesh.geographic, mesh.projection, mesh.title, c.constraints), back


def _keys(tri, n):
    t = np.sort(tri, axis=1).astype(np.uint64)
    k = np.empty(len(t), [("a", np.uint64), ("b", np.uint64)])
    k["a"], k["b"] = t[:, 0] * np.uint64(n) + t[:, 1], t[:, 2]
    return k


def _way(tri):
    """Which way round each element's node numbers go: whether they rise from the lowest number on."""
    t = np.asarray(tri, np.int64)
    k, i = np.argmin(t, axis=1), np.arange(len(t))
    return t[i, (k + 1) % 3] < t[i, (k + 2) % 3]


@dataclass
class WorkArea:
    """What is needed to put an area back: where its elements and nodes came from."""
    mesh: Mesh                              # as taken
    elems: np.ndarray                       # its elements' numbers in the full mesh
    nodes: np.ndarray                       # its nodes' numbers in the full mesh (WORK_ATTR holds them + 1)
    pieces: list                            # (string, start, stop) of the full mesh's boundary strings, by piece
    rim: np.ndarray                         # which of its nodes also belong to elements outside
    n_full: int
    held: np.ndarray = field(default=None)  # keys of its locked elements
    held_nodes: np.ndarray = field(default=None)
    held_xy: np.ndarray = field(default=None)
    turned: np.ndarray = field(default=None)    # nodes whose longitude was moved a turn, for an area across 180 degrees

    def lock(self, mesh: Mesh):
        """Mark the locked rings on a mesh made from the area.  Returns None, or why the mesh cannot be put back: a locked
        element or node has changed."""
        w = mesh.node_attrs[WORK_ATTR]
        ids = w - 1
        ok = np.flatnonzero(ids >= 0)
        order = ok[np.argsort(ids[ok], kind="stable")]
        at = np.searchsorted(ids[order], self.held_nodes)
        at = np.minimum(at, max(len(order) - 1, 0))
        if not len(order) or (ids[order[at]] != self.held_nodes).any() or (mesh.xy[order[at]] != self.held_xy).any():
            return "it changes the locked elements at the edge of the work area"
        is_held = np.zeros(mesh.n_nodes, bool)
        is_held[order[at]] = True
        cand = np.flatnonzero(is_held[mesh.tri].all(axis=1))
        hit = np.isin(_keys(ids[mesh.tri[cand]], self.n_full), self.held)
        if int(hit.sum()) != len(self.held):
            return "it changes the locked elements at the edge of the work area"
        mesh.frozen = np.zeros(mesh.n_elems, bool)
        mesh.frozen[cand[hit]] = True
        mesh.fixed = mesh.fixed | is_held
        mesh._cache.pop("locked", None)
        return None

    def new_edge(self, mesh: Mesh):
        """Whether elements were added against the outer side of the locked rings (where the full mesh goes on)."""
        w = mesh.node_attrs[WORK_ATTR]
        rim = np.isin(w, self.nodes[self.rim] + 1)
        return bool((rim[mesh.tri].any(axis=1) & ~mesh.frozen).any())


def take(mesh: Mesh, core, touching, loose=()):
    """The work area of the elements `core`.  touching(nodes): every element that has one of these nodes.
    loose: nodes without an element to take along.  Returns a WorkArea, or None when core is empty."""
    core = np.unique(np.asarray(core, np.int64))
    if not len(core):
        return None
    one = np.union1d(core, touching(np.unique(mesh.tri[core])))
    elems = np.union1d(one, touching(np.unique(mesh.tri[one])))
    nodes = np.unique(mesh.tri[elems])
    outside = np.setdiff1d(touching(nodes), elems)
    if len(loose):
        nodes = np.union1d(nodes, np.asarray(loose, np.int64))
    rim = np.isin(nodes, np.unique(mesh.tri[outside])) if len(outside) else np.zeros(len(nodes), bool)
    ren = lambda v: np.searchsorted(nodes, v)
    frozen = ~np.isin(elems, core, assume_unique=True)
    tri = ren(mesh.tri[elems])
    strings, pieces = [], []
    here = np.zeros(mesh.n_nodes, bool)
    here[nodes] = True
    for i, b in enumerate(mesh.boundaries):
        on = here[b.nodes] if b.back is None else here[b.nodes] & here[b.back]
        if not on.any():
            continue
        e = np.flatnonzero(np.diff(np.r_[0, on.astype(np.int8), 0]))
        for s, t in e.reshape(-1, 2):
            strings.append(BoundaryString(b.kind, ren(b.nodes[s:t]), b.ibtype, None if b.extra is None else list(b.extra[s:t]),
                                          None if b.back is None else ren(b.back[s:t]), b.flow, tag=len(pieces)))
            pieces.append((i, int(s), int(t)))
    cs = mesh.constraints
    cs = cs[here[cs].all(axis=1)] if len(cs) else cs
    attrs = {k: v[nodes] for k, v in mesh.node_attrs.items()}
    attrs[WORK_ATTR] = nodes + 1
    held = np.unique(tri[frozen])
    fixed = mesh.fixed[nodes].copy()
    xy, turned = mesh.xy[nodes], None
    if mesh.geographic and len(tri) and np.ptp(xy[:, 0]) > 180 and (np.ptp(xy[tri][:, :, 0], axis=1) > 180).any():
        turned = xy[:, 0] < (0.0 if xy[:, 0].min() < 0 else 180.0)       # laid out without a jump, put back as they were
        xy[turned, 0] += 360.0
    sub = Mesh(xy, tri, attrs, {k: v[elems] for k, v in mesh.elem_attrs.items()}, strings, fixed, frozen,
               mesh.geographic, mesh.projection, mesh.title, ren(cs) if len(cs) else None)
    sub.fixed = sub.fixed.copy()
    sub.fixed[held] = True
    A = WorkArea(sub, elems, nodes, pieces, rim, mesh.n_nodes)
    A.held, A.held_nodes, A.held_xy = np.unique(_keys(mesh.tri[elems[frozen]], mesh.n_nodes)), nodes[held], xy[held]
    A.turned = turned
    return A


def put_back(mesh: Mesh, area: WorkArea, now: Mesh, touching=None) -> Change:
    """The change of the full mesh that puts the edited area `now` back.  touching: as for take (else the whole mesh is
    looked through when nodes have to move into gaps)."""
    n0, m0 = mesh.n_nodes, mesh.n_elems
    if area.turned is not None:                                          # longitudes as the full mesh has them
        w = now.node_attrs[WORK_ATTR].astype(np.int64) - 1
        xy = now.xy.copy()
        had = np.flatnonzero(w >= 0)
        at = np.searchsorted(area.nodes, w[had])
        still = (xy[had] == area.mesh.xy[at]).all(axis=1)
        top = 180.0 if mesh.xy[:, 0].min() < 0 else 360.0
        xy[:, 0] = np.where(xy[:, 0] >= top, xy[:, 0] - 360.0, xy[:, 0])
        xy[had[still]] = mesh.xy[w[had[still]]]
        now = Mesh(xy, now.tri, now.node_attrs, now.elem_attrs, now.boundaries, now.fixed, now.frozen, now.geographic, now.projection,
                   now.title, now.constraints)
    g = now.node_attrs[WORK_ATTR].astype(np.int64) - 1
    # a number may be on one node only: the one that has not moved, else the first
    ok = np.flatnonzero(g >= 0)
    still = (now.xy[ok] == mesh.xy[g[ok]]).all(axis=1)
    order = ok[np.lexsort((~still, g[ok]))]
    first = np.r_[True, np.diff(g[order]) > 0] if len(order) else np.zeros(0, bool)
    g[order[~first]] = -1
    have = np.zeros(len(area.nodes), bool)
    have[np.searchsorted(area.nodes, g[g >= 0])] = True
    gaps = area.nodes[~have]
    new = np.flatnonzero(g < 0)
    k = min(len(gaps), len(new))
    g[new[:k]] = gaps[:k]
    g[new[k:]] = n0 + np.arange(len(new) - k)
    n1 = n0 + len(new) - len(gaps)
    left = gaps[k:]                                                      # numbers nobody has now
    held = np.isin(g, area.held_nodes)
    # a node's row is written when anything in it differs
    fixed_now = np.where(held, mesh.fixed[np.minimum(g, n0 - 1)], now.fixed)
    diff = g >= n0
    s = np.flatnonzero(~diff)
    d = (now.xy[s] != mesh.xy[g[s]]).any(axis=1) | (fixed_now[s] != mesh.fixed[g[s]])
    for name, v in mesh.node_attrs.items():
        a, b = now.node_attrs[name][s], v[g[s]]
        x = ~((a == b) | ((a != a) & (b != b)))
        d |= x.reshape(len(s), -1).any(axis=1)
    diff[s] = d
    w = np.flatnonzero(diff)
    ni = [g[w]]
    rows = {None: [now.xy[w]], "fixed": [fixed_now[w]], **{("a", k): [now.node_attrs[k][w]] for k in mesh.node_attrs}}
    # elements: the same three nodes keep their row
    t_now = g[now.tri]
    old, neu = _keys(mesh.tri[area.elems], max(n0, n1)), _keys(t_now, max(n0, n1))
    so = np.argsort(old, kind="stable")
    at = np.minimum(np.searchsorted(old[so], neu), len(old) - 1)
    same = old[so[at]] == neu
    sn = np.flatnonzero(same)
    _, f = np.unique(so[at[sn]], return_index=True)                       # one each, should an element be there twice
    keep = np.zeros(len(neu), bool)
    keep[sn[f]] = True
    row = np.full(len(neu), -1, np.int64)
    row[keep] = area.elems[so[at[keep]]]
    free = np.setdiff1d(area.elems, row[keep], assume_unique=True)
    fresh = np.flatnonzero(~keep)
    j = min(len(free), len(fresh))
    row[fresh[:j]] = free[:j]
    row[fresh[j:]] = m0 + np.arange(len(fresh) - j)
    m1 = m0 + len(fresh) - len(free)
    holes = free[j:]
    row1 = row.copy()                                                    # the rows in the end
    elem_moves = node_moves = (np.zeros(0, np.int64), np.zeros(0, np.int64))
    we = np.zeros(len(neu), bool)
    we[fresh] = True
    kept = np.flatnonzero(keep)
    # new nodes take the numbers of removed ones, so the same three numbers may by chance be another element, going round the other way
    we[kept] = _way(t_now[kept]) != _way(mesh.tri[row[kept]])
    for name, v in mesh.elem_attrs.items():
        we[kept] |= (now.elem_attrs[name][kept] != v[row[kept]]).reshape(len(kept), -1).any(axis=1)
    e = np.flatnonzero(we)
    ei, et, ea = [row[e]], [t_now[e]], {k: [now.elem_attrs[k][e]] for k in mesh.elem_attrs}
    ef = [np.zeros(len(e), bool)]
    # the last elements move into the holes
    if len(holes):
        last = np.setdiff1d(np.arange(m1, m0), holes, assume_unique=True)
        to = holes[holes < m1]
        elem_moves = (last, to)
        inside = np.full(m0 - m1, -1, np.int64)                           # rows of the area's own that lie past the new end
        mine = np.flatnonzero(row >= m1)
        inside[row[mine] - m1] = mine
        src = inside[last - m1]
        row1[src[src >= 0]] = to[src >= 0]
        T = np.where((src >= 0)[:, None], t_now[np.maximum(src, 0)], mesh.tri[last])
        ei.append(to); et.append(T); ef.append(mesh.frozen[last])
        for name, v in mesh.elem_attrs.items():
            ea[name].append(np.where((src >= 0).reshape((-1,) + (1,) * (v.ndim - 1)), now.elem_attrs[name][np.maximum(src, 0)], v[last]))
    ei, et, ef = np.concatenate(ei), np.concatenate(et), np.concatenate(ef)
    ea = {k: np.concatenate(v) for k, v in ea.items()}
    stay = ei < m1
    ei, et, ef, ea = ei[stay], et[stay], ef[stay], {k: v[stay] for k, v in ea.items()}
    # the last nodes move into the gaps left
    to_new = None
    if len(left):
        last = np.setdiff1d(np.arange(n1, n0), left, assume_unique=True)
        to = left[left < n1]
        node_moves = (last, to)
        to_new = np.arange(n0)
        to_new[last] = to
        mine = np.full(n0 - n1, -1, np.int64)
        q = np.flatnonzero(g >= n1)
        mine[g[q] - n1] = q
        src = mine[last - n1]
        pick = lambda a, b: np.where((src >= 0).reshape((-1,) + (1,) * (b.ndim - 1)), a[np.maximum(src, 0)], b[last])
        ni.append(to)
        rows[None].append(pick(now.xy, mesh.xy)); rows["fixed"].append(pick(fixed_now, mesh.fixed))
        for name, v in mesh.node_attrs.items():
            rows[("a", name)].append(pick(now.node_attrs[name], v))
        moved = np.zeros(n0, bool)
        moved[last] = True
        # elements elsewhere that have a node that moves
        r = np.flatnonzero(moved[mesh.tri].any(axis=1)) if touching is None else touching(last)
        r = np.setdiff1d(r[r < m1], ei, assume_unique=True)
        et = to_new[et]
        ei, et, ef = np.r_[ei, r], np.vstack([et, to_new[mesh.tri[r]]]), np.r_[ef, mesh.frozen[r]]
        ea = {k: np.concatenate([v, mesh.elem_attrs[k][r]]) for k, v in ea.items()}
        g = to_new[g]
    ni = np.concatenate(ni)
    rows = {k: np.concatenate(v) for k, v in rows.items()}
    stay = ni < n1
    renum = (lambda v: v) if to_new is None else (lambda v: to_new[v])
    # boundary strings: each piece put back into its string
    by = {}
    extra = []
    for b in now.boundaries:
        if b.tag is None:
            extra.append(BoundaryString(b.kind, g[b.nodes], b.ibtype, b.extra, None if b.back is None else g[b.back], b.flow))
        else:
            by.setdefault(b.tag, b)
    of = {}
    for p, (i, s, t) in enumerate(area.pieces):
        of.setdefault(i, []).append((s, t, by.get(p)))
    strings = []
    for i, b in enumerate(mesh.boundaries):
        if i not in of:
            if to_new is not None:
                b = BoundaryString(b.kind, renum(b.nodes), b.ibtype, b.extra, None if b.back is None else renum(b.back), b.flow)
            strings.append(b)
            continue
        nn, bb, xx, at = [], [], [], 0
        for s, t, p in sorted(of[i], key=lambda v: v[0]):
            nn.append(renum(b.nodes[at:s]))
            if b.back is not None:
                bb.append(renum(b.back[at:s]))
            if b.extra is not None:
                xx += b.extra[at:s]
            if p is not None:
                nn.append(g[p.nodes])
                if b.back is not None:
                    bb.append(g[p.back])
                if b.extra is not None:
                    xx += p.extra
            at = t
        nn.append(renum(b.nodes[at:]))
        if b.back is not None:
            bb.append(renum(b.back[at:]))
        if b.extra is not None:
            xx += b.extra[at:]
        nn = np.concatenate(nn)
        if len(nn):
            same = to_new is None and len(nn) == len(b.nodes) and (nn == b.nodes).all()
            strings.append(b if same else BoundaryString(b.kind, nn, b.ibtype, xx if b.extra is not None else None,
                                                         np.concatenate(bb) if b.back is not None else None, b.flow))
    cs = mesh.constraints
    if len(cs) or len(now.constraints):
        here = np.zeros(n0, bool)
        here[area.nodes] = True
        rest = cs[~here[cs].all(axis=1)] if len(cs) else np.zeros((0, 2), np.int64)
        cs = np.vstack([renum(rest), g[now.constraints]]) if len(now.constraints) else renum(rest)
        cs = np.unique(np.sort(cs, axis=1), axis=0) if len(cs) else cs
    return Change(n1, m1, ni[stay], rows[None][stay], {k: rows[("a", k)][stay] for k in mesh.node_attrs}, rows["fixed"][stay],
                  ei, et, ea, ef, strings + extra, cs, node_moves, elem_moves, g, row1)


def parts(mesh: Mesh):
    """Label of each element's edge-connected part."""
    from scipy import sparse
    from scipy.sparse import csgraph
    nb = mesh.neighbors
    r = np.repeat(np.arange(mesh.n_elems), 3)
    ok = nb.ravel() >= 0
    return csgraph.connected_components(sparse.coo_matrix((np.ones(int(ok.sum()), np.int8), (r[ok], nb.ravel()[ok])),
                                                          shape=(mesh.n_elems,) * 2), directed=False)[1]


def joined_as_before(area: WorkArea, now: Mesh):
    """Whether the locked elements of an area are connected to one another through it as they were.  If so, no part of the
    full mesh has been cut off or joined, whatever happened inside.  Returns (yes or no, the parts of `now`, those before)."""
    def held(m):
        lab = parts(m)
        f = np.flatnonzero(m.frozen)
        return lab, lab[f][np.argsort(_keys(m.node_attrs[WORK_ATTR][m.tri[f]], area.n_full + 1), kind="stable")]
    (l0, a), (l1, b) = held(area.mesh), held(now)
    if len(a) != len(b):
        return False, l1, l0
    pairs = np.unique(np.c_[a, b], axis=0)
    return len(pairs) == len(np.unique(a)) == len(np.unique(b)), l1, l0
