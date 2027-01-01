"""Mesh improvement operators.

Each operator takes a `Mesh` and returns an `OpResult` (new mesh, number of changes, details); the input is
never modified.  Geographic meshes are worked on in a planar transverse Mercator copy and mapped back, with
unmoved nodes keeping their exact coordinates.  No operator moves, removes or splits a locked node: user-fixed
nodes, boundary nodes, nodes on boundary strings (ADCIRC open/land boundaries, SMS node strings) and nodes of
frozen elements (the halo of a patch).  Operators that delete elements never delete frozen elements, elements
with a fixed node, or elements along a boundary string.

Operators (see OPERATORS for parameters):
  fill_holes                 fill empty holes bounded by few boundary edges (one-element holes by default)
  delete_dangling            delete elements with at most one neighbour, repeatedly   (OceanMesh2D sc_maxit)
  make_traversable           remove elements that pinch the boundary                  (OceanMesh2D djc step)
  keep_largest_piece         delete element groups not connected to the main mesh
  delete_poor_boundary       delete low-quality boundary elements, then tidy           (OceanMesh2D db)
  collapse_thin              collapse the shortest edge of very thin elements          (OceanMesh2D)
  remove_low_valence         remove interior nodes with three or four neighbours
  split_high_valence         split interior nodes with too many neighbours            (OceanMesh2D bound_con_int)
  flip_edges                 edge flips for quality, Delaunay or valence
  direct_smooth              implicit direct smoother, one sparse solve               (OceanMesh2D ds = 1)
  hill_climb_smooth          node-by-node smoothing that only accepts improvements   (in the spirit of ds = 2)
  area_change_smooth         move nodes to reduce neighbour area change               (tri_mesh_repair)
  untangle                   move nodes of inverted elements back to valid positions

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import cg, spsolve

from . import parallel as par
from . import quality as Q
from .mesh import INTERFACE_ATTR, ORIGIN_ATTR, WORK_ATTR, Mesh

SQ3 = math.sqrt(3.0)


@dataclass
class OpResult:
    mesh: Mesh
    name: str
    changed: int = 0
    info: dict = field(default_factory=dict)

    def __repr__(self):
        return f"OpResult({self.name}: {self.changed} changes, {self.mesh!r})"


# ----------------------------------------------------------------------------- shared helpers
def planar_op(fn):
    """Run fn on a planar copy of a geographic mesh and map the result back."""
    def wrapper(mesh: Mesh, *args, **kw):
        if mesh.geographic:
            r = fn(mesh.planar(), *args, **kw)
            r.mesh = r.mesh.native(mesh)
            return r
        return fn(mesh, *args, **kw)
    wrapper.__name__, wrapper.__doc__, wrapper.__wrapped__ = fn.__name__, fn.__doc__, fn
    return wrapper


def _area2(P, t):
    a, b, c = P[t[..., 0]], P[t[..., 1]], P[t[..., 2]]
    return (b[..., 0] - a[..., 0]) * (c[..., 1] - a[..., 1]) - (b[..., 1] - a[..., 1]) * (c[..., 0] - a[..., 0])


def _quality(P, t):
    a, b, c = P[t[..., 0]], P[t[..., 1]], P[t[..., 2]]
    l2 = ((b - a) ** 2).sum(-1) + ((c - b) ** 2).sum(-1) + ((a - c) ** 2).sum(-1)
    return 2.0 * SQ3 * _area2(P, t) / np.maximum(l2, 1e-300)


def _protected_elems(mesh: Mesh):
    """Elements no deleting operator may remove."""
    prot = mesh.frozen.copy()
    if mesh.fixed.any():
        prot |= mesh.fixed[mesh.tri].any(axis=1)
    if mesh.boundaries:
        n = mesh.n_nodes
        keys = []
        for b in mesh.boundaries:
            for seq in ([b.nodes] if b.back is None else [b.nodes, b.back]):
                s = seq[(seq >= 0) & (seq < n)]
                if len(s) > 1:
                    keys.append(np.minimum(s[:-1], s[1:]) * n + np.maximum(s[:-1], s[1:]))
        if keys:
            e = mesh.edges
            on = np.isin(e[:, 0].astype(np.int64) * n + e[:, 1], np.concatenate(keys))
            prot |= on[mesh.elem_edge].any(axis=1)
    return prot


def _ordered_ring(mesh: Mesh, v):
    """Counter-clockwise ring of neighbours of interior node v (element i is (v, ring[i], ring[i+1]))."""
    ptr, el = mesh.node_elems
    es = el[ptr[v]:ptr[v + 1]]
    if len(es) < 3:
        return None
    t = mesh.tri[es]
    pos = np.argmax(t == v, axis=1)
    r = np.arange(len(es))
    a, b = t[r, (pos + 1) % 3], t[r, (pos + 2) % 3]
    nxt = dict(zip(a.tolist(), b.tolist()))
    if len(nxt) != len(es):
        return None
    ring = [int(a[0])]
    for _ in range(len(es) - 1):
        nx = nxt.get(ring[-1])
        if nx is None:
            return None
        ring.append(nx)
    if nxt.get(ring[-1]) != ring[0] or len(set(ring)) != len(ring):
        return None
    return np.array(ring, np.int64)


def _node_elems(mesh, v):
    ptr, el = mesh.node_elems
    return el[ptr[v]:ptr[v + 1]]


def _local_ok(mesh: Mesh, removed, new_rows, P):
    """Check a tentative local edit: new elements valid, no edge on more than two elements, no new element
    with at most one neighbour, no boundary node on more than two boundary edges."""
    new_rows = np.asarray(new_rows, np.int64).reshape(-1, 3)
    if len(new_rows) == 0:
        return True
    if (_area2(P, new_rows) <= 0).any():
        return False
    nodes = np.unique(new_rows)
    nodes = nodes[nodes < mesh.n_nodes]
    ptr, el = mesh.node_elems
    around = np.unique(np.concatenate([el[ptr[v]:ptr[v + 1]] for v in nodes])) if len(nodes) else np.zeros(0, np.int64)
    around = around[~np.isin(around, removed)]
    T = np.vstack([mesh.tri[around], new_rows])
    he = np.concatenate([T[:, [1, 2]], T[:, [2, 0]], T[:, [0, 1]]])
    key = np.minimum(he[:, 0], he[:, 1]) * (1 << 31) + np.maximum(he[:, 0], he[:, 1])
    uk, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    if cnt.max() > 2:
        return False
    k = len(T)
    nn = (cnt[inv].reshape(3, k).T == 2).sum(axis=1)
    if (nn[len(around):] <= 1).any():
        return False
    # boundary edges among edges that touch the new elements' nodes
    bmask = cnt == 1
    be = np.c_[uk[bmask] // (1 << 31), uk[bmask] % (1 << 31)]
    full = np.isin(be, nodes)
    bc = np.bincount(be[full], minlength=max(int(be.max(initial=0)) + 1, 1))
    return not (bc[nodes[nodes < len(bc)]] > 2).any()


LOCATE = 8192                        # places looked up together


def _locate(mesh: Mesh, pts, k=12):
    """Element and barycentric weights of points in a planar mesh (nearest element if outside)."""
    from scipy.spatial import cKDTree
    P, t = mesh.xy, mesh.tri
    tree = mesh._cached("cen_tree", lambda: cKDTree(P[t].mean(axis=1)))
    pts = np.asarray(pts, float)
    if len(pts) > LOCATE:
        return par.rows(lambda s: _locate(mesh, pts[s], k), len(pts), LOCATE)
    k = min(k, len(t))
    _, cand = tree.query(pts, k)
    cand = cand.reshape(len(pts), -1)
    a, b, c = P[t[cand, 0]], P[t[cand, 1]], P[t[cand, 2]]
    v0, v1, v2 = b - a, c - a, pts[:, None, :] - a
    det = v0[..., 0] * v1[..., 1] - v0[..., 1] * v1[..., 0]
    det = np.where(det == 0, 1e-300, det)
    l1 = (v2[..., 0] * v1[..., 1] - v2[..., 1] * v1[..., 0]) / det
    l2 = (v0[..., 0] * v2[..., 1] - v0[..., 1] * v2[..., 0]) / det
    l0 = 1 - l1 - l2
    W = np.stack([l0, l1, l2], -1)
    inside = (W >= -1e-9).all(-1)
    col = np.where(inside.any(1), inside.argmax(1), 0)
    r = np.arange(len(pts))
    w = np.clip(W[r, col], 0, None)
    w /= np.maximum(w.sum(1, keepdims=True), 1e-300)
    return cand[r, col], w


def _resample_attrs(old: Mesh, new: Mesh, nodes):
    """Set float node attributes of new-mesh nodes by linear interpolation on the old mesh at their positions."""
    names = [k for k, v in new.node_attrs.items() if k not in (ORIGIN_ATTR, INTERFACE_ATTR) and v.dtype.kind == "f"]
    nodes = np.asarray(nodes, np.int64)
    if not names or len(nodes) == 0 or old.n_elems == 0:
        return new
    e, w = _locate(old, new.xy[nodes])
    for k in names:
        src = old.node_attrs[k]
        vals = (src[old.tri[e]] * (w if src.ndim == 1 else w[:, :, None])).sum(axis=1)
        new.node_attrs[k] = new.node_attrs[k].copy()
        new.node_attrs[k][nodes] = vals
    return new


class _Edit:
    """Accumulates local topological edits (deleted elements, new elements and nodes, moved nodes)."""

    def __init__(self, mesh: Mesh):
        self.mesh = mesh
        self.xy = mesh.xy.copy()
        self.dead = np.zeros(mesh.n_elems, bool)
        self.busy = np.zeros(mesh.n_elems, bool)        # elements touched in this batch
        self.busy_nodes = np.zeros(mesh.n_nodes, bool)
        self.new_tri, self.new_src = [], []
        self.new_xy, self.new_par = [], []
        self.moved = []
        self.count = 0

    def add_node(self, xy, parents):
        self.new_xy.append(np.asarray(xy, float))
        p = list(parents)[:8]
        self.new_par.append(p + [-1] * (8 - len(p)))
        return self.mesh.n_nodes + len(self.new_xy) - 1

    def finish(self, resample=True):
        m = self.mesh
        n_new = len(self.new_xy)
        xy = np.vstack([self.xy, np.array(self.new_xy).reshape(-1, 2)])
        src = np.full((m.n_nodes + n_new, 8), -1, np.int64)
        src[:m.n_nodes, 0] = np.arange(m.n_nodes)
        if n_new:
            src[m.n_nodes:] = np.array(self.new_par)
        keep = np.flatnonzero(~self.dead)
        tri = np.vstack([m.tri[keep], np.array(self.new_tri, np.int64).reshape(-1, 3)])
        esrc = np.r_[keep, np.array(self.new_src, np.int64)]
        out = m.derive(xy, tri, src, esrc)
        if n_new and ORIGIN_ATTR in out.node_attrs:          # new nodes are not copies of an original node
            out.node_attrs[ORIGIN_ATTR] = out.node_attrs[ORIGIN_ATTR].copy()
            out.node_attrs[ORIGIN_ATTR][m.n_nodes:] = -1
        if n_new and WORK_ATTR in out.node_attrs:
            out.node_attrs[WORK_ATTR] = out.node_attrs[WORK_ATTR].copy()
            out.node_attrs[WORK_ATTR][m.n_nodes:] = 0
        if resample:
            touched = np.r_[np.array(self.moved, np.int64), np.arange(m.n_nodes, m.n_nodes + n_new)]
            out = _resample_attrs(m, out, np.unique(touched))
        return out.compact()


def _vertex_neighbors_mask(mesh, nodes):
    m = np.zeros(mesh.n_nodes, bool)
    m[nodes] = True
    return m


# ----------------------------------------------------------------------------- deletions and tidying
@planar_op
def delete_dangling(mesh: Mesh, max_iter: int = 1000) -> OpResult:
    """Delete elements with at most one edge neighbour, repeatedly (a deletion can expose the next)."""
    if mesh.n_elems and mesh.edge_count.max() > 2:       # an edge of three elements gains a neighbour when one goes
        return _delete_dangling_by_rebuilding(mesh, max_iter)
    # one neighbour table for every pass: after the first, only the neighbours of what was just deleted are looked at
    nbr, prot = mesh.neighbors, _protected_elems(mesh)
    alive = np.ones(mesh.n_elems, bool)
    look, it = np.arange(mesh.n_elems), 0
    while it < max_iter and len(look):
        nb = nbr[look]
        nn = ((nb >= 0) & alive[nb]).sum(axis=1)
        dang = look[(nn <= 1) & ~prot[look]]
        if not len(dang):
            break
        alive[dang] = False
        it += 1
        look = np.unique(nbr[dang])
        look = look[look >= 0]
        look = look[alive[look]]
    total = int((~alive).sum())
    return OpResult(mesh.subset_elements(alive) if total else mesh, "delete_dangling", total, {"passes": it})


def _delete_dangling_by_rebuilding(mesh, max_iter):
    total, it = 0, 0
    while it < max_iter:
        nn = (mesh.neighbors >= 0).sum(axis=1)
        dang = (nn <= 1) & ~_protected_elems(mesh)
        if not dang.any():
            break
        total += int(dang.sum()); it += 1
        mesh = mesh.subset_elements(~dang)
    return OpResult(mesh, "delete_dangling", total, {"passes": it})


@planar_op
def make_traversable(mesh: Mesh, max_iter: int = 50) -> OpResult:
    """Delete elements so that no boundary node lies on more than two boundary edges (OceanMesh2D).

    At a pinched node an element with all three nodes on the boundary is deleted (the worst one if several),
    otherwise the worst element at that node.  Dangling elements are removed after each pass.
    """
    total = 0
    for it in range(max_iter):
        cnt = np.bincount(mesh.boundary_edges.ravel(), minlength=mesh.n_nodes)
        pinched = np.flatnonzero(cnt > 2)
        if len(pinched) == 0:
            break
        q = _quality(mesh.xy, mesh.tri)
        allb = mesh.boundary_nodes[mesh.tri].all(axis=1)
        prot = _protected_elems(mesh)
        kill = np.zeros(mesh.n_elems, bool)
        for v in pinched:
            es = _node_elems(mesh, v)
            es = es[~prot[es]]
            if len(es) == 0:
                continue
            pick = es[allb[es]] if allb[es].any() else es
            kill[pick[np.argmin(q[pick])]] = True
        if not kill.any():
            break
        total += int(kill.sum())
        mesh = mesh.subset_elements(~kill)
        r = delete_dangling.__wrapped__(mesh)
        mesh, total = r.mesh, total + r.changed
    return OpResult(mesh, "make_traversable", total, {})


@planar_op
def keep_largest_piece(mesh: Mesh, min_elems: int = 0) -> OpResult:
    """Delete element groups not connected (through edges) to the largest group.  With min_elems > 0 only
    groups smaller than min_elems are deleted."""
    from scipy.sparse import csgraph
    m = mesh.n_elems
    nbr = mesh.neighbors
    rows = np.repeat(np.arange(m), 3)
    ok = nbr.ravel() >= 0
    g = sparse.coo_matrix((np.ones(ok.sum()), (rows[ok], nbr.ravel()[ok])), shape=(m, m))
    nc, lab = csgraph.connected_components(g, directed=False)
    if nc <= 1:
        return OpResult(mesh, "keep_largest_piece", 0, {"pieces": nc})
    size = np.bincount(lab)
    keep_lab = size >= min_elems if min_elems > 0 else np.arange(nc) == np.argmax(size)
    keep_lab[np.argmax(size)] = True
    iface = mesh.node_attrs.get(INTERFACE_ATTR)
    if iface is not None and iface.any():
        touch = np.zeros(nc, bool)
        touch[lab[iface[mesh.tri].any(axis=1)]] = True
        keep_lab |= touch
    keep = keep_lab[lab] | _protected_elems(mesh)
    return OpResult(mesh.subset_elements(keep), "keep_largest_piece", int((~keep).sum()), {"pieces": nc})


@planar_op
def delete_poor_boundary(mesh: Mesh, min_quality: float = 0.25, touching: str = "edge", max_iter: int = 50) -> OpResult:
    """Delete boundary elements below min_quality, repeatedly, then make the boundary traversable and delete
    dangling elements (OceanMesh2D 'db').  touching='edge': elements with a boundary edge; 'node': elements
    with a boundary node (OceanMesh2D's choice, more aggressive)."""
    total = 0
    for _ in range(max_iter):
        q = _quality(mesh.xy, mesh.tri)
        onb = (mesh.neighbors < 0).any(axis=1) if touching == "edge" else mesh.boundary_nodes[mesh.tri].any(axis=1)
        bad = onb & (q < min_quality) & ~_protected_elems(mesh)
        if not bad.any():
            break
        total += int(bad.sum())
        mesh = mesh.subset_elements(~bad)
    r = make_traversable.__wrapped__(mesh)
    r2 = delete_dangling.__wrapped__(r.mesh)
    return OpResult(r2.mesh, "delete_poor_boundary", total + r.changed + r2.changed, {})


@planar_op
def fill_holes(mesh: Mesh, max_nodes: int = 3) -> OpResult:
    """Fill interior boundary loops (empty holes) with at most max_nodes nodes, by ear clipping.
    max_nodes = 3 fills only one-element holes; larger values also fill tiny islands, so use with care."""
    from .issues import boundary_loops
    hl, bh, nodes, area = boundary_loops(mesh)
    loops = np.flatnonzero((area < 0) & (nodes >= 3) & (nodes <= max_nodes))
    if len(loops) == 0:
        return OpResult(mesh, "fill_holes", 0, {})
    existing = set(map(tuple, np.sort(mesh.tri, axis=1).tolist()))
    # owner element of each boundary half-edge, for the material of the new elements
    t = mesh.tri
    he = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    eidx = np.concatenate([mesh.elem_edge[:, 2], mesh.elem_edge[:, 0], mesh.elem_edge[:, 1]])
    owner_all = np.tile(np.arange(mesh.n_elems), 3)[mesh.edge_count[eidx] == 1]
    ed = _Edit(mesh)
    P = mesh.xy
    filled = 0
    iface = mesh.node_attrs.get(INTERFACE_ATTR)
    for L in loops:
        sel = np.flatnonzero(hl == L)
        if iface is not None and iface[bh[sel, 0]].any():
            continue                                        # edge of a patch, not a hole in the mesh
        nxt = dict(zip(bh[sel, 0].tolist(), bh[sel, 1].tolist()))
        if len(nxt) != len(sel):
            continue                                        # pinched loop, leave it
        start = int(bh[sel[0], 0]); poly = [start]
        while len(poly) <= len(sel):
            nx = nxt[poly[-1]]
            if nx == start:
                break
            poly.append(nx)
        poly = poly[::-1]                                   # hole loops run clockwise; reverse to fill CCW
        if len(poly) == 3 and tuple(sorted(poly)) in existing:
            continue
        tris = _ear_clip(P, poly)
        if tris is None:
            continue
        own = owner_all[sel[0]]
        for tr in tris:
            ed.new_tri.append(tr); ed.new_src.append(own)
        filled += 1
    out = ed.finish(resample=False) if filled else mesh
    return OpResult(out, "fill_holes", filled, {})


def _ear_clip(P, poly):
    poly = list(poly)
    out = []
    guard = 0
    while len(poly) > 3 and guard < 1000:
        guard += 1
        n = len(poly)
        best, bq = None, -1
        for i in range(n):
            a, b, c = poly[i - 1], poly[i], poly[(i + 1) % n]
            if _area2(P, np.array([a, b, c])) <= 0:
                continue
            tri = np.array([a, b, c])
            others = [p for p in poly if p not in (a, b, c)]
            if others and _points_in_tri(P[others], P[tri]).any():
                continue
            q = _quality(P, tri)
            if q > bq:
                best, bq = i, q
        if best is None:
            return None
        a, b, c = poly[best - 1], poly[best], poly[(best + 1) % len(poly)]
        out.append([a, b, c]); poly.pop(best)
    if _area2(P, np.array(poly)) <= 0:
        return None
    out.append(poly)
    return out


def _points_in_tri(pts, T):
    def s(p, a, b):
        return (p[:, 0] - b[0]) * (a[1] - b[1]) - (a[0] - b[0]) * (p[:, 1] - b[1])
    d1, d2, d3 = s(pts, T[0], T[1]), s(pts, T[1], T[2]), s(pts, T[2], T[0])
    neg = (d1 < 0) | (d2 < 0) | (d3 < 0)
    pos = (d1 > 0) | (d2 > 0) | (d3 > 0)
    return ~(neg & pos)


# ----------------------------------------------------------------------------- local topology changes
@planar_op
def collapse_thin(mesh: Mesh, min_quality: float = 0.1, max_iter: int = 20) -> OpResult:
    """Collapse the shortest edge of elements below min_quality (OceanMesh2D collapse_thin_triangles), with
    a validity check: a free end is merged into a locked end, two free ends meet at the midpoint."""
    total = 0
    for _ in range(max_iter):
        P, t = mesh.xy, mesh.tri
        q = _quality(P, t)
        lock = mesh.locked_nodes()
        cand = np.flatnonzero((q < min_quality) & ~mesh.frozen)
        if len(cand) == 0:
            break
        cand = cand[np.argsort(q[cand])]
        ed = _Edit(mesh)
        adj = mesh.adjacency
        for e in cand:
            tt = t[e]
            L = [np.hypot(*(P[tt[(k + 1) % 3]] - P[tt[(k + 2) % 3]])) for k in range(3)]
            for k in np.argsort(L):
                u, v = int(tt[(k + 1) % 3]), int(tt[(k + 2) % 3])
                if lock[u] and lock[v]:
                    continue
                if lock[u]:
                    u, v = v, u                              # u is removed, v kept
                pos = P[v] if lock[v] else 0.5 * (P[u] + P[v])
                ok = _try_collapse(mesh, ed, u, v, pos, adj)
                if ok:
                    total += 1
                    break
        if ed.count == 0:
            break
        mesh = ed.finish()
    return OpResult(mesh, "collapse_thin", total, {})


def _try_collapse(mesh, ed, u, v, pos, adj, q_floor=None):
    eu, ev = _node_elems(mesh, u), _node_elems(mesh, v)
    ring_el = np.union1d(eu, ev)
    if ed.busy[ring_el].any() or ed.busy_nodes[[u, v]].any():
        return False
    # link condition: common neighbours of u and v must be exactly the apexes of the elements on edge u-v
    nu = adj.indices[adj.indptr[u]:adj.indptr[u + 1]]
    nv = adj.indices[adj.indptr[v]:adj.indptr[v + 1]]
    common = np.intersect1d(nu, nv)
    shared = eu[np.isin(eu, ev)]
    apex = np.setdiff1d(mesh.tri[shared].ravel(), [u, v])
    if len(common) != len(apex) or len(shared) == 0:
        return False
    t = mesh.tri[eu[~np.isin(eu, shared)]].copy()
    t[t == u] = v
    P = ed.xy.copy()
    P[v] = pos
    others = mesh.tri[ev[~np.isin(ev, shared)]]
    if (_area2(P, t) <= 0).any() or (_area2(P, others) <= 0).any():
        return False
    if not _local_ok(mesh, np.union1d(eu, ev), np.vstack([t, others]), P):
        return False
    qa = min(_quality(P, t).min(initial=1), _quality(P, others).min(initial=1))
    qb = _quality(mesh.xy, mesh.tri[ring_el]).min()
    if qa < (qb if q_floor is None else min(qb, q_floor)):
        return False
    ed.dead[eu] = True
    for row, src in zip(t, eu[~np.isin(eu, shared)]):
        ed.new_tri.append(row); ed.new_src.append(src)
    ed.xy[v] = pos
    ed.moved.append(v)
    ed.busy[ring_el] = True
    nb = np.r_[nu, nv]
    ed.busy_nodes[nb] = True
    ed.busy[np.concatenate([_node_elems(mesh, w) for w in nb])] = True
    ed.count += 1
    return True


@planar_op
def remove_low_valence(mesh: Mesh, max_valence: int = 4, min_quality_gain: float = 0.0) -> OpResult:
    """Remove interior nodes with three (always) or four (when the best diagonal is valid and does not lower
    the local minimum quality by more than -min_quality_gain) neighbours and retriangulate their ring."""
    total = 0
    for _ in range(10):
        lock = mesh.locked_nodes()
        cand = np.flatnonzero(~lock & mesh.used_nodes & (mesh.valence <= max_valence) & (mesh.valence >= 3))
        if len(cand) == 0:
            break
        cand = cand[np.argsort(mesh.valence[cand])]
        ed = _Edit(mesh)
        P = mesh.xy
        for v in cand:
            es = _node_elems(mesh, v)
            if ed.busy[es].any():
                continue
            ring = _ordered_ring(mesh, v)
            if ring is None or len(ring) not in (3, 4):
                continue
            q_old = _quality(P, mesh.tri[es]).min()
            if len(ring) == 3:
                opts = [np.array([ring])]
            else:
                r = ring
                opts = [np.array([[r[0], r[1], r[2]], [r[0], r[2], r[3]]]), np.array([[r[1], r[2], r[3]], [r[1], r[3], r[0]]])]
            best, bq = None, -np.inf
            for o in opts:
                if (_area2(P, o) <= 0).any() or not _local_ok(mesh, es, o, P):
                    continue
                qq = _quality(P, o).min()
                if qq > bq:
                    best, bq = o, qq
            if best is None or (len(ring) == 4 and bq < q_old + min_quality_gain):
                continue
            # retriangulating must not duplicate an existing edge (ring diagonal already present)
            if len(ring) == 4:
                a_, b_ = int(best[0][0]), int(best[0][2])     # the diagonal of the chosen split
                if b_ in mesh.adjacency.indices[mesh.adjacency.indptr[a_]:mesh.adjacency.indptr[a_ + 1]]:
                    continue
            ed.dead[es] = True
            ed.busy[es] = True
            for w in ring:
                ed.busy[_node_elems(mesh, w)] = True
            for row in best:
                ed.new_tri.append(row); ed.new_src.append(es[0])
            ed.count += 1
        if ed.count == 0:
            break
        total += ed.count
        mesh = ed.finish(resample=False)
    return OpResult(mesh, "remove_low_valence", total, {})


@planar_op
def split_high_valence(mesh: Mesh, max_valence: int = 8, relax_iter: int = 20, max_passes: int = 6,
                       min_quality: float = 0.1) -> OpResult:
    """Split interior nodes with more than max_valence neighbours into two nodes joined by a new edge
    (OceanMesh2D bound_con_int / reduce_con_int by Holladay and Massey).  The ring is cut between the two
    opposite ring nodes with the lowest valence; the two nodes are placed by local Laplacian relaxation, and
    a split is kept only if every new element is valid and of quality above min_quality."""
    total = 0
    for _ in range(max_passes):
        lock = mesh.locked_nodes()
        val = mesh.valence
        cand = np.flatnonzero(~lock & (val > max_valence))
        if len(cand) == 0:
            break
        cand = cand[np.argsort(-val[cand])]
        ed = _Edit(mesh)
        P = mesh.xy
        for v in cand:
            es = _node_elems(mesh, v)
            if ed.busy[es].any():
                continue
            ring = _ordered_ring(mesh, v)
            if ring is None:
                continue
            d = len(ring)
            h = d // 2
            # candidate cuts ordered by the valence the two cut nodes would reach (OceanMesh2D's rule)
            ks = sorted(range(d if d % 2 else h), key=lambda k: (max(val[ring[k]], val[ring[(k + h) % d]]),
                                                                   min(val[ring[k]], val[ring[(k + h) % d]])))
            done = False
            for k in ks:
                A = [ring[(k + i) % d] for i in range(h + 1)]           # v keeps ring[k .. k+h]
                B = [ring[(k + h + i) % d] for i in range(d - h + 1)]   # w takes ring[k+h .. k+d]
                pv, pw = P[A].mean(0), P[B].mean(0)
                for _it in range(relax_iter):                           # Jacobi relaxation (OceanMesh2D)
                    pv_n = (P[A].sum(0) + pw) / (len(A) + 1)
                    pw_n = (P[B].sum(0) + pv) / (len(B) + 1)
                    pv, pw = pv_n, pw_n
                w = -1
                tv = [[v, A[i], A[i + 1]] for i in range(len(A) - 1)]
                tw = [[w, B[i], B[i + 1]] for i in range(len(B) - 1)]
                tn = [[w, ring[k], v], [v, ring[(k + h) % d], w]]
                Pl = np.vstack([P, pv, pw]); iv, iw = len(P), len(P) + 1
                rows = np.array(tv + tw + tn)
                loc = np.where(rows == v, iv, np.where(rows == w, iw, rows))
                if (_area2(Pl, loc) <= 0).any() or _quality(Pl, loc).min() < min_quality:
                    continue
                Pt = P.copy(); Pt[v] = pv
                if not _local_ok(mesh, es, np.array(tv), Pt):
                    continue
                # commit
                wi = ed.add_node(pw, [v])
                ed.xy[v] = pv
                ed.moved.append(v)
                ed.dead[es] = True
                rows = np.where(rows == w, wi, rows)
                for r in rows:
                    ed.new_tri.append(r); ed.new_src.append(es[0])
                ed.busy[es] = True
                for x in ring:
                    ed.busy[_node_elems(mesh, x)] = True
                ed.count += 1
                done = True
                break
        if ed.count == 0:
            break
        total += ed.count
        mesh = ed.finish()
    return OpResult(mesh, "split_high_valence", total, {})


def valence_target(mesh: Mesh):
    """Ideal valence: 6 for interior nodes; for boundary nodes round(interior angle / 60) + 1."""
    target = np.full(mesh.n_nodes, 6)
    b = mesh.boundary_nodes
    if b.any():
        ang = Q.element_angles(mesh, mesh.xy)
        s = np.bincount(mesh.tri.ravel(), weights=ang.ravel(), minlength=mesh.n_nodes)
        target[b] = np.maximum(np.round(s[b] / 60.0).astype(int) + 1, 2)
    return target


@planar_op
def flip_edges(mesh: Mesh, criterion: str = "quality", max_iter: int = 30, min_gain: float = 1e-6,
               valence_quality_floor: float = 0.5) -> OpResult:
    """Flip interior edges, in batches of independent flips, while the criterion improves.

    criterion='quality':  raise the smaller quality of the two elements;
              'delaunay': flip non-Delaunay edges (opposite angles summing to more than 180 degrees);
              'valence':  bring node valences toward 6 (interior) and 4 (boundary), keeping both new
                          elements above valence_quality_floor or above the old minimum.
    """
    total = 0
    for _ in range(max_iter):
        P, t = mesh.xy, mesh.tri
        ee = mesh.edge_elems
        inner = np.flatnonzero((mesh.edge_count == 2) & ~mesh.frozen[ee[:, 0]] & ~mesh.frozen[np.maximum(ee[:, 1], 0)])
        if len(inner) == 0:
            break
        f, g = ee[inner, 0], ee[inner, 1]
        kf = np.argmax(mesh.elem_edge[f] == inner[:, None], axis=1)
        kg = np.argmax(mesh.elem_edge[g] == inner[:, None], axis=1)
        c = t[f, kf]; a = t[f, (kf + 1) % 3]; b = t[f, (kf + 2) % 3]
        d = t[g, kg]
        old = np.stack([np.c_[c, a, b], np.c_[d, b, a]], 1)
        new = np.stack([np.c_[c, a, d], np.c_[d, b, c]], 1)
        valid = (_area2(P, new) > 0).all(1)
        qo, qn = _quality(P, old).min(1), _quality(P, new).min(1)
        if criterion == "quality":
            gain = qn - qo
        elif criterion == "delaunay":
            def ang(p, q, r):
                u, w = P[q] - p, P[r] - p
                return np.arctan2(np.abs(u[:, 0] * w[:, 1] - u[:, 1] * w[:, 0]), (u * w).sum(1))
            gain = ang(P[c], a, b) + ang(P[d], a, b) - np.pi
        elif criterion == "valence":
            val = mesh.valence
            target = valence_target(mesh)
            def dev(nodes, delta):
                return ((val[nodes] + delta - target[nodes]) ** 2)
            before = dev(a, 0) + dev(b, 0) + dev(c, 0) + dev(d, 0)
            after = dev(a, -1) + dev(b, -1) + dev(c, 1) + dev(d, 1)
            gain = (before - after).astype(float)
            valid &= qn >= np.minimum(qo, valence_quality_floor)
            min_gain = max(min_gain, 1.0)
        else:
            raise ValueError("criterion must be 'quality', 'delaunay' or 'valence'")
        # an edge c-d must not already exist, and no new element may hang on by one edge (two boundary edges);
        # a recorded constraint segment (high-fidelity feature) is never flipped; other edges between fixed nodes may be
        ok = valid & (gain > min_gain)
        if len(mesh.constraints):
            ok &= ~mesh.is_constraint_edge(a, b)
        if ok.any():
            n = mesh.n_nodes
            key = lambda u, v: np.minimum(u, v).astype(np.int64) * n + np.maximum(u, v)
            ek = mesh.edges[:, 0].astype(np.int64) * n + mesh.edges[:, 1]
            ok &= ~np.isin(key(c, d), ek)
            bk = ek[mesh.edge_count == 1]
            onb = lambda u, v: np.isin(key(u, v), bk)
            ok &= ~((onb(c, a) & onb(a, d)) | (onb(d, b) & onb(b, c)))
        sel = np.flatnonzero(ok)
        if len(sel) == 0:
            break
        sel = sel[np.argsort(-gain[sel])]
        used = np.zeros(mesh.n_elems, bool)
        usedn = np.zeros(mesh.n_nodes, bool)
        by_node = criterion == "valence"
        take = []
        for s in sel:                                   # independent set: no element (or node) in two flips
            if used[f[s]] or used[g[s]]:
                continue
            if by_node and (usedn[a[s]] or usedn[b[s]] or usedn[c[s]] or usedn[d[s]]):
                continue
            used[f[s]] = used[g[s]] = True
            if by_node:
                usedn[[a[s], b[s], c[s], d[s]]] = True
            take.append(s)
        take = np.array(take)
        tri = t.copy()
        tri[f[take]] = new[take, 0]
        tri[g[take]] = new[take, 1]
        total += len(take)
        mesh = mesh.derive(P, tri, np.arange(mesh.n_nodes), np.arange(mesh.n_elems))
    return OpResult(mesh, "flip_edges", total, {"criterion": criterion})


# ----------------------------------------------------------------------------- smoothing
def _guarded_update(mesh: Mesh, P_new, free, q_floor=None, passes=8):
    """Accept new positions node by node: revert free nodes whose elements invert or whose worst element
    quality falls below min(old worst, q_floor).  Returns positions and the moved-node mask."""
    P0, t = mesh.xy, mesh.tri
    P = P0.copy()
    P[free] = P_new[free]
    q0 = _quality(P0, t)
    worst0 = np.full(mesh.n_nodes, np.inf)
    np.minimum.at(worst0, t.ravel(), np.repeat(q0, 3))
    lim = worst0 if q_floor is None else np.minimum(worst0, q_floor)
    moved = free & np.any(P != P0, axis=1)
    for _ in range(passes):
        q = _quality(P, t)
        worst = np.full(mesh.n_nodes, np.inf)
        np.minimum.at(worst, t.ravel(), np.repeat(q, 3))
        bad_el = q <= 0
        bad_node = moved & ((worst < lim - 1e-12) | np.isin(np.arange(mesh.n_nodes), t[bad_el].ravel()))
        if not bad_node.any():
            break
        P[bad_node] = P0[bad_node]
        moved &= ~bad_node
    if (_quality(P, t) <= 0).sum() > (q0 <= 0).sum():   # last resort
        P, moved = P0.copy(), np.zeros(mesh.n_nodes, bool)
    return P, moved


def _finish_move(mesh: Mesh, P, moved, name, info, resample=True):
    out = mesh.derive(P, mesh.tri, np.arange(mesh.n_nodes), np.arange(mesh.n_elems))
    if resample and moved.any():
        out = _resample_attrs(mesh, out, np.flatnonzero(moved))
    return OpResult(out, name, int(moved.sum()), info)


def direct_smoother_matrix(P, tri):
    """Global stiffness of the direct smoother assembled element by element, exactly as OceanMesh2D's
    direct_smoother_lur does (Balendran 1999).  Kept as the reference for direct_smoother_blocks."""
    n = len(P)
    D = 2.0 * np.eye(2)
    T = np.array([[-1.0, -SQ3], [SQ3, -1.0]])
    ke = np.block([[D, T, T.T], [T.T, D, T], [T, T.T, D]])
    dof = 2 * tri[:, [0, 0, 1, 1, 2, 2]] + np.array([0, 1, 0, 1, 0, 1])
    rows = np.repeat(dof, 6, axis=1).ravel()
    cols = np.tile(dof, (1, 6)).ravel()
    return sparse.csr_matrix((np.tile(ke.ravel(), len(tri)), (rows, cols)), shape=(2 * n, 2 * n))


def direct_smoother_blocks(tri, n):
    """The same operator as direct_smoother_matrix, written K = L (x) I + A (x) J with J the 90-degree rotation:
    L is a scalar graph Laplacian (2 x element count on the diagonal, -1 per element on each edge) and
    A = sqrt(3) (H - H^T) with H the counter-clockwise half-edge incidence.  On an interior edge the two
    half-edges cancel in A, so A lives only on boundary edges: with every boundary node held fixed the direct
    smoother is a simultaneous Laplacian solve.  This form needs about a sixth of the memory."""
    a = tri.ravel()
    b = tri[:, [1, 2, 0]].ravel()
    one = np.ones(len(a), np.float64)
    H = sparse.csr_matrix((one, (a, b)), shape=(n, n))
    deg = np.bincount(tri.ravel(), minlength=n) * 2.0
    L = (sparse.diags(deg) - H - H.T).tocsr()
    A = (SQ3 * (H - H.T)).tocsr()
    A.eliminate_zeros()
    return L, A


def _cg(A, b, x0, tol, maxiter, M):
    """scipy's conjugate gradients to a relative tolerance, which scipy 1.12 renamed from tol to rtol (Debian 12
    and Ubuntu 24.04 come with older versions)."""
    try:
        return cg(A, b, x0=x0, rtol=tol, atol=0.0, maxiter=maxiter, M=M)
    except TypeError:                              # scipy before 1.12
        return cg(A, b, x0=x0, tol=tol, atol=0.0, maxiter=maxiter, M=M)


@planar_op
def direct_smooth(mesh: Mesh, guard: bool = True, q_floor: float = 0.75, step: float = 1.0, max_move: float = 0.5,
                  direct_limit: int = 300000, tol: float = 1e-8, maxiter: int = 3000) -> OpResult:
    """Implicit direct smoother (OceanMesh2D direct_smoother_lur): one sparse linear solve with the locked
    nodes held.  With the boundary held (the default) this is a simultaneous Laplacian solve: every free node
    goes to the mean of its neighbours.  Direct solve up to direct_limit unknowns, otherwise conjugate
    gradients (Jacobi preconditioned, started from the current positions).

    The smoother ignores the size function, so: max_move limits each node's move to that fraction of its mean
    edge length (keeps the resolution where it was); guard=True keeps a node's move only if none of its
    elements inverts and its worst element stays at or above min(old worst, q_floor); step < 1 moves part
    of the way.
    """
    lock = mesh.locked_nodes() | ~mesh.used_nodes
    free = ~lock
    if not free.any():
        return OpResult(mesh, "direct_smooth", 0, {})
    n = mesh.n_nodes
    L, A = direct_smoother_blocks(mesh.tri, n)
    f, c = np.flatnonzero(free), np.flatnonzero(lock)
    X, Y = mesh.xy[:, 0], mesh.xy[:, 1]
    Lff, Lfc = L[f][:, f], L[f][:, c]
    Aff, Afc = A[f][:, f], A[f][:, c]
    rx = -(Lfc @ X[c] - Afc @ Y[c])
    ry = -(Afc @ X[c] + Lfc @ Y[c])
    if Aff.nnz == 0:                               # usual case: two independent scalar Laplacian solves
        mats, rhs, x0 = [Lff, Lff], [rx, ry], [X[f], Y[f]]
    else:
        mats = [sparse.bmat([[Lff, -Aff], [Aff, Lff]]).tocsr()]
        rhs, x0 = [np.r_[rx, ry]], [np.r_[X[f], Y[f]]]
    sols, how = [], []
    for M, r, g in zip(mats, rhs, x0):
        if M.shape[0] <= direct_limit:
            sols.append(spsolve(M.tocsc(), r)); how.append("direct")
        else:
            pre = sparse.diags(1.0 / M.diagonal())
            s_, info = _cg(M, r, x0=g, tol=tol, maxiter=maxiter, M=pre)
            sols.append(s_); how.append("cg" + ("" if info == 0 else " (not converged)"))
    sol = np.c_[sols[0], sols[1]] if len(sols) == 2 else sols[0].reshape(2, -1).T
    Pn = mesh.xy.copy()
    d = step * (sol - mesh.xy[f])
    if max_move is not None and max_move > 0:
        ml = _mean_edge(mesh)[f]
        mag = np.hypot(d[:, 0], d[:, 1])
        d *= np.minimum(1.0, max_move * ml / np.maximum(mag, 1e-300))[:, None]
    Pn[f] = mesh.xy[f] + d
    if guard:
        P, moved = _guarded_update(mesh, Pn, free, q_floor)
    else:
        P, moved = Pn, free.copy()
    return _finish_move(mesh, P, moved, "direct_smooth", {"solver": ", ".join(how), "free_nodes": int(free.sum())})


def _mean_edge(mesh: Mesh):
    e = mesh.edges
    L = np.hypot(*(mesh.xy[e[:, 0]] - mesh.xy[e[:, 1]]).T)
    s = np.bincount(e.ravel(), weights=np.r_[L, L], minlength=mesh.n_nodes)
    return s / np.maximum(mesh.valence, 1)


def _color(free_idx, adj):
    col = np.zeros(adj.shape[0], dtype=np.int32)
    ip, ind = adj.indptr, adj.indices
    for node in free_idx:
        used = col[ind[ip[node]:ip[node + 1]]]
        used = used[used > 0]
        c = 1
        if used.size:
            s = set(used.tolist())
            while c in s:
                c += 1
        col[node] = c
    return col


class _Movers:
    """The nodes S of one colour, with the elements round them: no two share an element, so each element belongs to one of them and
    all can try places at the same time.  Only these elements are looked at, whatever the size of the mesh."""

    def __init__(self, S, col, c, t, tb, adj, deg):
        self.S = S
        at = col[t[tb]] == c
        on = at.any(axis=1)
        self.e = tb[on]                                          # the elements, the corner that moves, and whose it is
        self.t = t[self.e]
        self.k = np.argmax(at[on], axis=1)
        self.r = np.arange(len(self.e))
        loc = np.searchsorted(S, self.t[self.r, self.k])
        self.own = loc
        self.adj, self.deg = adj[S], deg[S][:, None]
        self.count = np.bincount(loc, minlength=len(S))
        o = np.argsort(loc, kind="stable")                       # the elements node by node
        self.o, self.first = o, np.r_[0, np.cumsum(self.count)[:-1]]

    def mean(self, P):
        """The mean of each node's neighbours."""
        return (self.adj @ P) / self.deg

    def corners(self, P, places):
        """(places, elements, 3, 2) corners with the nodes at each of some places (each (len(S), 2))."""
        X = np.repeat(P[self.t][None], len(places), axis=0)
        for i, q in enumerate(places):
            X[i, self.r, self.k] = q[self.own]
        return X

    def least(self, q):
        """The smallest value of each node's elements: q (places, elements) -> (places, nodes)."""
        return np.minimum.reduceat(q[:, self.o], self.first, axis=1)

    def total(self, v):
        """The sum over each node's elements, for each place."""
        n = len(self.S)
        i = np.arange(len(v))[:, None] * n + self.own
        return np.bincount(i.ravel(), weights=v.ravel(), minlength=len(v) * n).reshape(len(v), n)


def _corner_area2(X):
    a, b, c = X[..., 0, :], X[..., 1, :], X[..., 2, :]
    return (b[..., 0] - a[..., 0]) * (c[..., 1] - a[..., 1]) - (b[..., 1] - a[..., 1]) * (c[..., 0] - a[..., 0])


def _corner_quality(X, area2=None):
    a, b, c = X[..., 0, :], X[..., 1, :], X[..., 2, :]
    l2 = ((b - a) ** 2).sum(-1) + ((c - b) ** 2).sum(-1) + ((a - c) ** 2).sum(-1)
    return 2.0 * SQ3 * (_corner_area2(X) if area2 is None else area2) / np.maximum(l2, 1e-300)


def _movers(free, t, adj, deg):
    """The free nodes by colour (_Movers), in order."""
    col = _color(np.flatnonzero(free), adj)
    tb = np.flatnonzero(free[t].any(axis=1))
    return [_Movers(S, col, c, t, tb, adj, deg) for c in range(1, int(col.max()) + 1) for S in [np.flatnonzero(col == c)] if S.size]


def _few(places, n_elems, most=2_000_000):
    """Places in lots that together fill no more than some hundred megabytes."""
    k = max(1, most // max(n_elems, 1))
    return [places[i:i + k] for i in range(0, len(places), k)]


@planar_op
def hill_climb_smooth(mesh: Mesh, passes: int = 6, region=None, max_move: float = 0.5) -> OpResult:
    """Node-by-node smoothing that only accepts improvements.

    Every free node (in colour classes, so that nodes moved together share no element) tries the Laplacian
    centroid of its neighbours and the mean of the equilateral apex positions of its elements (the local
    direct-smoother target), at full, half and quarter step, and keeps the candidate that most raises its
    worst element quality (mean quality breaks ties).  A move can never lower a node's worst element.
    max_move limits a node's total move to that fraction of its mean edge length (keeps the resolution).
    region: optional node mask limiting the moving nodes.
    """
    lock = mesh.locked_nodes() | ~mesh.used_nodes
    free = ~lock if region is None else (~lock & np.asarray(region, bool))
    if not free.any():
        return OpResult(mesh, "hill_climb_smooth", 0, {})
    P = mesh.xy.copy()
    t = mesh.tri
    n = mesh.n_nodes
    adj = mesh.adjacency
    groups = _movers(free, t, adj, np.asarray(adj.sum(axis=1)).ravel())
    moved = np.zeros(n, bool)
    P0 = P.copy()
    reach = (max_move if max_move and max_move > 0 else np.inf) * _mean_edge(mesh)
    R = np.array([[0.5, -SQ3 / 2], [SQ3 / 2, 0.5]])           # rotation by +60 degrees
    for g in groups:
        g.by_corner = np.argsort(g.k, kind="stable")

    def measures(g, places):
        w, m = [], []
        for lot in _few(places, len(g.e)):
            q = _corner_quality(g.corners(P, lot))
            w.append(g.least(q)); m.append(g.total(q) / np.maximum(g.count, 1))
        return np.vstack(w), np.vstack(m)
    for _ in range(passes):
        any_move = False
        for g in groups:
            S, x = g.S, P[g.S]
            # equilateral apex target of each element for its moving vertex
            j, k = g.by_corner, g.k[g.by_corner]
            a, b = P[g.t[j, (k + 1) % 3]], P[g.t[j, (k + 2) % 3]]
            tgt = a + (R @ (b - a).T).T                        # apex left of a->b, i.e. where the vertex should sit
            apex = np.c_[np.bincount(g.own[j], tgt[:, 0], len(S)), np.bincount(g.own[j], tgt[:, 1], len(S))] / np.maximum(g.count, 1)[:, None]
            places = [x]
            for tgt in (apex, g.mean(P)):
                for s in (1.0, 0.5, 0.25):
                    cand = x + s * (tgt - x)
                    off = cand - P0[S]
                    mag = np.hypot(off[:, 0], off[:, 1])
                    places.append(P0[S] + off * np.minimum(1.0, reach[S] / np.maximum(mag, 1e-300))[:, None])
            w, m = measures(g, places)
            bestw, bestm, bestP = w[0].copy(), m[0].copy(), x.copy()
            for cand, w1, m1 in zip(places[1:], w[1:], m[1:]):
                better = (w1 > bestw + 1e-9) | ((w1 >= bestw - 1e-12) & (m1 > bestm + 1e-9))
                better &= w1 > 0
                bestw[better], bestm[better], bestP[better] = w1[better], m1[better], cand[better]
            take = np.any(bestP != x, axis=1)
            if take.any():
                P[S[take]] = bestP[take]
                moved[S[take]] = True
                any_move = True
        if not any_move:
            break
    return _finish_move(mesh, P, moved, "hill_climb_smooth", {})


@planar_op
def area_change_smooth(mesh: Mesh, change_limit: float = 0.5, change_target: float = 0.47, change_soft: float = 0.45,
                       q_floor: float = 0.75, rings: int = 3, max_rings: int = 11, max_outer: int = 60,
                       passes: int = 4) -> OpResult:
    """Move interior nodes so that no pair of edge-sharing elements has an area change above change_limit
    (the SMS check), keeping the worst element quality around every moved node at or above
    min(old, q_floor).  This is the smoothing step of tri_mesh_repair.py, unchanged in method."""
    P = mesh.xy.copy()
    t = mesh.tri
    n = mesh.n_nodes
    nbr = mesh.neighbors
    adj = mesh.adjacency
    fixed = mesh.locked_nodes() | ~mesh.used_nodes
    rings_now, last, stall, rounds = rings, np.inf, 0, 0
    moved = np.zeros(n, bool)

    def pair_change(A):
        Af = np.where(nbr >= 0, A[np.maximum(nbr, 0)], np.nan)
        return np.nan_to_num(np.abs(A[:, None] - Af) / np.maximum(A[:, None], Af), nan=0.0)

    for rounds in range(1, max_outer + 1):
        A = np.abs(_area2(P, t)) / 2.0
        flag = (pair_change(A) > change_target).any(axis=1)
        nflag = int(flag.sum())
        if nflag == 0:
            break
        if nflag >= last:
            stall += 1
            if rings_now >= max_rings and stall >= 3:
                break
            if stall >= 2:
                rings_now = min(rings_now + 2, max_rings)
        else:
            stall = 0
        last = nflag
        band = np.zeros(n, bool); band[t[flag].ravel()] = True
        band = mesh.grow_nodes(band, rings_now)
        P, mv = _area_round(P, t, nbr, adj, band & ~fixed, A, change_soft, q_floor, passes)
        moved |= mv
    return _finish_move(mesh, P, moved, "area_change_smooth", {"rounds": rounds})


def _area_round(P, tri, nbr, adj, free, A, soft, q_floor, passes):
    n = len(P)
    deg = np.asarray(adj.sum(axis=1)).ravel()
    e = np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    el = np.hypot(*(P[e[:, 0]] - P[e[:, 1]]).T)
    ml = (np.bincount(e[:, 0], el, n) + np.bincount(e[:, 1], el, n)) / np.maximum(np.bincount(e.ravel(), minlength=n), 1)
    ml = np.maximum(ml, 1e-12)
    groups = _movers(free, tri, adj, deg)
    moved = np.zeros(n, bool)
    row = np.full(len(tri), -1, np.int64)
    for g in groups:                                             # the neighbours of each element: which of them change as well
        row[g.e] = g.r
        ne = nbr[g.e]
        g.nbr, g.gap = np.maximum(ne, 0), ne < 0
        inside = np.where(ne >= 0, row[g.nbr], -1)
        g.at, g.changing = np.maximum(inside, 0), inside >= 0
        row[g.e] = -1

    def measures(g, places):
        """For each place of the nodes: how far the steps in area round each exceed `soft`, and its worst quality."""
        Js, qs = [], []
        for lot in _few(places, len(g.e)):
            X = g.corners(P, lot)
            a2 = _corner_area2(X)
            Ac = np.abs(a2) / 2.0
            Af = np.where(g.changing, Ac[:, g.at], A[g.nbr])
            Ae = Ac[:, :, None]
            C = np.abs(Ae - Af) / np.maximum(Ae, Af)
            C[np.broadcast_to(g.gap, C.shape) | np.isnan(C)] = 0.0
            Js.append(g.total((np.maximum(0.0, C - soft) ** 2).sum(axis=2)))
            qs.append(g.least(_corner_quality(X, a2)))
        return np.vstack(Js), np.vstack(qs)

    for _ in range(passes):
        for g in groups:
            S, x = g.S, P[g.S]
            tgt = g.mean(P)
            places = [x + w * (tgt - x) for w in (1.0, 0.5, 0.25)]
            h = 0.02 * ml[S]
            for k in range(2):
                for sign in (1, -1):
                    q = x.copy()
                    q[:, k] = q[:, k] + h if sign > 0 else q[:, k] - h
                    places.append(q)
            J, Q = measures(g, [x] + places)
            J0, qlim = J[0], np.minimum(Q[0], q_floor) - 1e-9
            slope = np.stack([(J[4] - J[5]) / (2.0 * h), (J[6] - J[7]) / (2.0 * h)], axis=1)
            gn = np.hypot(slope[:, 0], slope[:, 1])
            direction = -slope / np.maximum(gn, 1e-300)[:, None]
            down = [x + (s * ml[S] * (gn > 0))[:, None] * direction for s in (0.3, 0.15, 0.07)]
            J1, Q1 = measures(g, down)
            bestJ, bestP = J0.copy(), x.copy()
            for cand, j1, q1 in [*zip(places[:3], J[1:4], Q[1:4]), *zip(down, J1, Q1)]:
                acc = (j1 < bestJ - 1e-12) & (q1 >= qlim) & (q1 > 0)
                bestJ[acc], bestP[acc] = j1[acc], cand[acc]
            take = bestJ < J0 - 1e-12
            P[S[take]] = bestP[take]
            moved[S[take]] = True
            A[g.e] = np.abs(_area2(P, g.t)) / 2.0
    return P, moved


@planar_op
def untangle(mesh: Mesh, max_iter: int = 30, rings: int = 1) -> OpResult:
    """Move free nodes of inverted elements (and `rings` rings around them) toward the centroid of their
    neighbours until no element is inverted or nothing more helps.  Moves that raise the number of inverted
    elements around a node are rejected."""
    P = mesh.xy.copy()
    t = mesh.tri
    n = mesh.n_nodes
    lock = mesh.locked_nodes() | ~mesh.used_nodes
    adj = mesh.adjacency
    deg = np.maximum(np.asarray(adj.sum(axis=1)).ravel(), 1)
    moved = np.zeros(n, bool)
    for _ in range(max_iter):
        inv = _area2(P, t) <= 0
        if not inv.any():
            break
        band = np.zeros(n, bool); band[t[inv].ravel()] = True
        band = mesh.grow_nodes(band, rings) & ~lock
        S = np.flatnonzero(band)
        if len(S) == 0:
            break
        before = np.bincount(t.ravel(), weights=np.repeat(inv, 3).astype(float), minlength=n)
        changed = False
        for s in (1.0, 0.5):
            tgt = (adj[S] @ P) / deg[S][:, None]
            Pn = P.copy(); Pn[S] = P[S] + s * (tgt - P[S])
            inv_n = _area2(Pn, t) <= 0
            after = np.bincount(t.ravel(), weights=np.repeat(inv_n, 3).astype(float), minlength=n)
            ok = after[S] < before[S]
            if ok.any():
                P[S[ok]] = Pn[S[ok]]
                moved[S[ok]] = True
                changed = True
                break
        if not changed:
            break
    return _finish_move(mesh, P, moved, "untangle", {"inverted_left": int((_area2(P, t) <= 0).sum())})


@planar_op
def regularize(mesh: Mesh, rounds: int = 60, ratio=None, seed: int = 0, say=None, short: float = 0.0) -> OpResult:
    """Give interior nodes six neighbours nearly everywhere: many small trials at once (a node more or less, or a shake, then flips
    and smoothing), each kept only where its surroundings come out better.  Boundary nodes, fixed nodes and constraint edges stay.
    More rounds bring more, each less than the one before.  short: no edge is made shorter than this part of its size."""
    from .regular import regularize_mesh
    return regularize_mesh(mesh, rounds, ratio, seed, say, short)


# ----------------------------------------------------------------------------- registry
OPERATORS = {
    "untangle": (untangle, "Untangle inverted elements", {"max_iter": 30}),
    "fill_holes": (fill_holes, "Fill one-element holes", {"max_nodes": 3}),
    "delete_dangling": (delete_dangling, "Delete dangling elements", {}),
    "make_traversable": (make_traversable, "Make boundary traversable", {}),
    "keep_largest_piece": (keep_largest_piece, "Keep the largest connected piece", {"min_elems": 0}),
    "delete_poor_boundary": (delete_poor_boundary, "Delete poor boundary elements", {"min_quality": 0.25, "touching": "edge"}),
    "collapse_thin": (collapse_thin, "Collapse thin elements", {"min_quality": 0.1}),
    "remove_low_valence": (remove_low_valence, "Remove low-valence nodes", {"max_valence": 4}),
    "split_high_valence": (split_high_valence, "Split high-valence nodes", {"max_valence": 8}),
    "flip_quality": (flip_edges, "Edge flips for quality", {"criterion": "quality"}),
    "flip_delaunay": (flip_edges, "Edge flips toward Delaunay", {"criterion": "delaunay"}),
    "flip_valence": (flip_edges, "Edge flips toward valence 6", {"criterion": "valence"}),
    "direct_smooth": (direct_smooth, "Direct smoother (implicit)", {"guard": True, "q_floor": 0.75, "max_move": 0.5}),
    "hill_climb_smooth": (hill_climb_smooth, "Hill-climbing smoother", {"passes": 6, "max_move": 0.5}),
    "area_change_smooth": (area_change_smooth, "Area-change smoother", {"change_limit": 0.5}),
    "regularize": (regularize, "Even out the connections (six neighbours)", {"rounds": 60}),
}


def apply(mesh: Mesh, name: str, **params) -> OpResult:
    fn, _label, defaults = OPERATORS[name]
    return fn(mesh, **{**defaults, **params})


# ----------------------------------------------------------------------------- direct node moves
def move_nodes(mesh: Mesh, nodes, targets, min_quality: float = 0.0, allow_boundary: bool = False,
               resample: bool = True, iterations: int = 30, require_improvement: bool = False):
    """Move nodes toward target positions while keeping a valid triangulation.

    Each node moves along the straight line from where it is to its target, as far as it can (t in [0, 1])
    with every element around it keeping a positive area and a quality of at least
    min(min_quality, the node's current worst element).  Nodes that share an element are moved one after the
    other (colour classes), so the guarantee holds for the whole set.  Only the elements around the moved
    nodes are touched, so this is cheap on meshes of any size; the result shares the input's topology.

    nodes, targets: node indices and (k, 2) targets in the mesh's own coordinates.
    allow_boundary: also move boundary and boundary-string nodes (user-fixed nodes and frozen elements
    still never move); the coastline changes with them.
    resample: float node attributes (depth) are interpolated at the new position from the elements around
    the node before the move.
    require_improvement: refuse a move (the node stays) unless the worst element quality around the node
    rises, or stays equal while the mean rises.
    Returns (new mesh, dict(t=fraction of the way each node moved, moved=count, skipped=locked nodes,
    refused=nodes whose move would not improve quality, before/after = worst and mean quality per node)).
    """
    from .mesh import TransverseMercator
    nodes = np.atleast_1d(np.asarray(nodes, np.int64))
    targets = np.asarray(targets, float).reshape(-1, 2)
    if allow_boundary:
        lock = mesh.fixed.copy()
        if mesh.frozen.any():
            lock[mesh.tri[mesh.frozen].ravel()] = True
    else:
        lock = mesh.locked_nodes()
    ok = ~lock[nodes] & mesh.used_nodes[nodes]
    t_out = np.zeros(len(nodes))
    skipped = nodes[~ok].tolist()
    nodes_ok, targets_ok, slot = nodes[ok], targets[ok], np.flatnonzero(ok)
    if len(nodes_ok) == 0:
        return mesh, {"t": t_out, "moved": 0, "skipped": skipped, "refused": []}
    # local planar frame around the involved nodes
    es_all = mesh.ring_elements(nodes_ok, 1)
    local = np.unique(np.r_[mesh.tri[es_all].ravel(), nodes_ok])
    if mesh.geographic:
        proj = TransverseMercator.centred_on(mesh.xy[local, 0])
        fwd = lambda xy: proj.forward(xy[:, 0], xy[:, 1])
        inv = lambda P, ref: proj.inverse(P[:, 0], P[:, 1], lon_ref=ref)
    else:
        fwd = lambda xy: np.array(xy, float)
        inv = lambda P, ref: P
    loc_of = np.full(mesh.n_nodes, -1, np.int64)
    loc_of[local] = np.arange(len(local))
    PL = fwd(mesh.xy[local])                     # planar positions of the local nodes (updated as we go)
    PL0 = PL.copy()
    TG = fwd(targets_ok)
    # colour classes among the moved nodes (no two in one class share an element)
    col = np.zeros(len(nodes_ok), np.int64)
    which = {int(v): i for i, v in enumerate(nodes_ok)}
    for i, v in enumerate(nodes_ok):
        nb = np.unique(mesh.tri[mesh.ring_elements([v], 1)].ravel()) if len(nodes_ok) > 1 else np.zeros(0, np.int64)
        used = {int(col[which[int(u)]]) for u in nb if int(u) in which and which[int(u)] < i}
        c = 0
        while c in used:
            c += 1
        col[i] = c
    ptr, el = mesh.node_elems
    refused, before_after = [], {}
    xy = mesh.xy.copy()
    attrs = {k: (v.copy() if (resample and v.dtype.kind == "f" and k not in (ORIGIN_ATTR, INTERFACE_ATTR)) else v)
             for k, v in mesh.node_attrs.items()}
    for c in range(int(col.max()) + 1):
        idx = np.flatnonzero(col == c)
        S = nodes_ok[idx]
        lens = ptr[S + 1] - ptr[S]
        es = el[np.arange(int(lens.sum())) + np.repeat(ptr[S] - np.r_[0, np.cumsum(lens)[:-1]], lens)]
        owner = np.repeat(np.arange(len(S)), lens)
        T = loc_of[mesh.tri[es]]
        pos = np.argmax(mesh.tri[es] == S[owner][:, None], axis=1)
        p0 = PL[loc_of[S]]
        d = TG[idx] - p0

        def quality_at(t, with_mean=False):
            Pt = PL.copy()
            Pt[loc_of[S]] = p0 + t[:, None] * d
            q = _quality(Pt, T)
            w = np.full(len(S), np.inf)
            np.minimum.at(w, owner, q)
            if with_mean:
                return w, np.bincount(owner, weights=q, minlength=len(S)) / np.maximum(np.bincount(owner, minlength=len(S)), 1)
            return w
        q_now = quality_at(np.zeros(len(S)))
        # never stop at a degenerate element: keep at least min(0.01, half the current worst quality)
        margin = np.minimum(0.01, 0.5 * np.maximum(q_now, 0.0))
        floor = np.maximum(np.minimum(min_quality, q_now) if min_quality > 0 else 0.0, margin)
        valid = lambda w: (w > 0) & (w >= floor)
        t = np.ones(len(S))
        good = valid(quality_at(t))
        lo, hi = np.zeros(len(S)), np.ones(len(S))
        todo = ~good
        for _ in range(iterations):
            if not todo.any():
                break
            mid = 0.5 * (lo + hi)
            vm = valid(quality_at(np.where(todo, mid, t)))
            lo = np.where(todo & vm, mid, lo)
            hi = np.where(todo & ~vm, mid, hi)
        t = np.where(good, 1.0, lo)
        w0, m0 = quality_at(np.zeros(len(S)), True)
        w1, m1 = quality_at(t, True)
        if require_improvement:
            better = (w1 > w0 + 1e-9) | ((np.abs(w1 - w0) <= 1e-9) & (m1 > m0 + 1e-9))
            refused.extend(S[~better & (t > 0)].tolist())
            t = np.where(better, t, 0.0)
            w1, m1 = quality_at(t, True)
        for i, v in enumerate(S):
            before_after[int(v)] = (float(w0[i]), float(m0[i]), float(w1[i]), float(m1[i]))
        newP = p0 + t[:, None] * d
        # attributes: interpolate in the old star (the new position lies in it)
        if resample and attrs:
            a, b, cc = PL[T[:, 0]], PL[T[:, 1]], PL[T[:, 2]]
            q = newP[owner]
            v0, v1, v2 = b - a, cc - a, q - a
            det = v0[:, 0] * v1[:, 1] - v0[:, 1] * v1[:, 0]
            det = np.where(det == 0, 1e-300, det)
            l1 = (v2[:, 0] * v1[:, 1] - v2[:, 1] * v1[:, 0]) / det
            l2 = (v0[:, 0] * v2[:, 1] - v0[:, 1] * v2[:, 0]) / det
            W = np.c_[1 - l1 - l2, l1, l2]
            inside = (W >= -1e-9).all(1)
            first = np.full(len(S), -1, np.int64)
            hit = np.flatnonzero(inside)
            first[owner[hit][::-1]] = hit[::-1]
            for k, v in attrs.items():
                if v.dtype.kind != "f" or k in (ORIGIN_ATTR, INTERFACE_ATTR) or v.ndim != 1:
                    continue
                has = first >= 0
                f = first[has]
                v[S[has]] = (v[mesh.tri[es[f]]] * W[f]).sum(axis=1)
        PL[loc_of[S]] = newP
        t_out[slot[idx]] = t
    moved_nodes = nodes_ok[t_out[slot] > 0]
    if len(moved_nodes):
        xy[moved_nodes] = inv(PL[loc_of[moved_nodes]], mesh.xy[moved_nodes, 0] if mesh.geographic else None)
    out = mesh.with_positions(xy, attrs) if len(moved_nodes) else mesh
    return out, {"t": t_out, "moved": int(len(moved_nodes)), "skipped": skipped, "refused": refused,
                 "quality": before_after}


# ----------------------------------------------------------------------------- single, local edge flips
def edge_flip_info(mesh: Mesh, a, b):
    """What flipping the interior edge a-b would do.  Returns a dict with the two elements, the four nodes,
    the qualities now and after, and whether the flip is allowed (and why not)."""
    a, b = int(a), int(b)
    ea, eb = mesh.ring_elements([a], 1), mesh.ring_elements([b], 1)
    pair = np.intersect1d(ea, eb)
    out = {"a": a, "b": b, "elements": pair.tolist(), "ok": False}
    if len(pair) != 2:
        out["reason"] = "boundary edge" if len(pair) == 1 else "not an edge of the mesh"
        return out
    f, g = int(pair[0]), int(pair[1])
    if mesh.frozen[f] or mesh.frozen[g]:
        out["reason"] = "frozen element"
        return out
    if len(mesh.constraints) and bool(mesh.is_constraint_edge(a, b)):
        out["reason"] = "constraint edge (kept as a mesh edge)"
        return out
    tf = mesh.tri[f]
    k = [i for i in range(3) if tf[i] not in (a, b)][0]
    c, a2, b2 = int(tf[k]), int(tf[(k + 1) % 3]), int(tf[(k + 2) % 3])
    d = int([v for v in mesh.tri[g] if v not in (a, b)][0])
    old = np.array([[c, a2, b2], [d, b2, a2]])
    new = np.array([[c, a2, d], [d, b2, c]])
    local = np.unique(np.r_[old.ravel()])
    P = mesh.P() if not mesh.geographic else None
    if mesh.geographic:      # local planar frame (no whole-mesh projection)
        from .mesh import TransverseMercator
        proj = TransverseMercator.centred_on(mesh.xy[local, 0])
        Pl = proj.forward(mesh.xy[local, 0], mesh.xy[local, 1])
    else:
        Pl = mesh.xy[local]
    ren = {int(v): i for i, v in enumerate(local)}
    lo, ln = np.vectorize(ren.get)(old), np.vectorize(ren.get)(new)
    q_old, q_new = _quality(Pl, lo), _quality(Pl, ln)
    out.update(elements=[f, g], nodes=[c, a2, d, b2], old_rows=old.tolist(), new_rows=new.tolist(),
               q_now=q_old.tolist(), q_flip=q_new.tolist())
    nb_c = np.unique(mesh.tri[mesh.ring_elements([c], 1)].ravel())
    if d in nb_c:
        out["reason"] = "the other diagonal is already an edge"
    elif (_area2(Pl, ln) <= 0).any():
        out["reason"] = "the two elements do not form a convex quadrilateral"
    elif _hangs(mesh, c, a2, d) or _hangs(mesh, d, b2, c):
        out["reason"] = "a new element would hang on by one edge (two boundary edges)"
    else:
        out["ok"] = True
    return out


def _hangs(mesh: Mesh, c, a, d):
    """Whether element (c, a, d) created by a flip would have two boundary edges (c-a and a-d)."""
    bn = mesh.boundary_nodes
    if not (bn[c] and bn[a] and bn[d]):
        return False
    t = mesh.tri[mesh.ring_elements([a], 1)]
    has = lambda v: int((t == v).any(axis=1).sum()) == 1
    return has(c) and has(d)


def flip_improves(info):
    """A flip improves quality if the worse of its two elements gets better (or ties and the mean rises)."""
    w0, w1 = min(info["q_now"]), min(info["q_flip"])
    return w1 > w0 + 1e-9 or (abs(w1 - w0) <= 1e-9 and sum(info["q_flip"]) > sum(info["q_now"]) + 1e-9)


def flip_edge(mesh: Mesh, a, b, require_improvement: bool = False):
    """Flip the interior edge a-b if allowed (and, with require_improvement, only if it raises quality).
    Returns (new mesh, info); the mesh is unchanged if the flip is not made."""
    info = edge_flip_info(mesh, a, b)
    if info["ok"]:
        info["improves"] = flip_improves(info)
    if info["ok"] and require_improvement and not info["improves"]:
        info["ok"] = False
        info["reason"] = (f"it would not raise quality (worst {min(info['q_now']):.3f} -> {min(info['q_flip']):.3f}); "
                          "untick 'accept only improvements' to flip anyway")
    if not info["ok"]:
        return mesh, info
    return mesh.with_elements(info["elements"], info["new_rows"]), info


def flip_around(mesh: Mesh, nodes, max_iter: int = 10):
    """Quality flips among the elements around the given nodes only (one ring), done on a small submesh and
    written back with Mesh.with_elements.  Returns (new mesh, number of flips, the elements changed)."""
    E1 = mesh.ring_elements(nodes, 1)
    sub, es, nidx = mesh.local_submesh(E1)
    sub.frozen = ~np.isin(es, E1)
    r = flip_edges(sub, criterion="quality", max_iter=max_iter)
    if r.changed == 0:
        return mesh, 0, np.zeros(0, np.int64)
    rows = nidx[r.mesh.tri]
    diff = np.flatnonzero((rows != mesh.tri[es]).any(axis=1))
    return mesh.with_elements(es[diff], rows[diff]), int(r.changed), es[diff]


# ----------------------------------------------------------------------------- deletion and renumbering
def delete_elements(mesh: Mesh, elems, remove_dangling: bool = False):
    """Delete the given elements and every node left without an element.  With remove_dangling, elements
    left with at most one neighbour are deleted too (repeatedly).  Returns (new mesh, node_map, elem_map, info)
    where the maps give the new index of each old node and element (-1 if deleted)."""
    elems = np.unique(np.asarray(elems, np.int64))
    keep = np.ones(mesh.n_elems, bool)
    keep[elems] = False
    n_dang = 0
    if remove_dangling:
        sub = mesh.subset_elements(keep)
        while True:
            nn = (sub.neighbors >= 0).sum(axis=1)
            dang = (nn <= 1) & ~sub.frozen
            if not dang.any():
                break
            # map the dangling elements of `sub` back to the original numbering
            kept_idx = np.flatnonzero(keep)
            keep[kept_idx[dang]] = False
            n_dang += int(dang.sum())
            sub = mesh.subset_elements(keep)
    kept = np.flatnonzero(keep)
    elem_map = np.full(mesh.n_elems, -1, np.int64)
    elem_map[kept] = np.arange(len(kept))
    used = np.zeros(mesh.n_nodes, bool)
    used[mesh.tri[kept].ravel()] = True
    node_map = np.where(used, np.cumsum(used) - 1, -1)
    new = mesh.derive(mesh.xy[used], node_map[mesh.tri[kept]], np.flatnonzero(used), kept)
    info = {"deleted_elements": int(len(elems)), "dangling_deleted": n_dang, "nodes_removed": int((~used).sum())}
    return new, node_map, elem_map, info


def bandwidth(mesh: Mesh):
    """Largest difference between the numbers of two connected nodes."""
    t = mesh.tri
    return int(max(np.abs(t[:, 0] - t[:, 1]).max(), np.abs(t[:, 1] - t[:, 2]).max(), np.abs(t[:, 2] - t[:, 0]).max())) if len(t) else 0


def renumber(mesh: Mesh):
    """Renumber nodes by reverse Cuthill-McKee (as OceanMesh2D msh.renum) to minimise the bandwidth, and order
    elements by their lowest node.  Returns (new mesh, node_map, elem_map, info)."""
    from scipy.sparse.csgraph import reverse_cuthill_mckee
    before = bandwidth(mesh)
    perm = np.asarray(reverse_cuthill_mckee(mesh.adjacency.tocsr(), symmetric_mode=True), np.int64)
    node_map = np.empty(mesh.n_nodes, np.int64)
    node_map[perm] = np.arange(mesh.n_nodes)
    tri = node_map[mesh.tri]
    eorder = np.lexsort((tri.max(axis=1), tri.min(axis=1)))
    elem_map = np.empty(mesh.n_elems, np.int64)
    elem_map[eorder] = np.arange(mesh.n_elems)
    new = mesh.derive(mesh.xy[perm], tri[eorder], perm, eorder)
    return new, node_map, elem_map, {"bandwidth_before": before, "bandwidth_after": bandwidth(new)}


# ----------------------------------------------------------------------------- creating nodes and elements
def add_node(mesh: Mesh, xy, depth=None):
    """Insert a node (not yet used by any element).  Its depth is `depth`, or the nearest node's."""
    xy = np.asarray(xy, float).reshape(1, 2)
    attrs = {}
    if mesh.depth is not None:
        if depth is None:
            d2 = ((mesh.xy - xy) ** 2).sum(axis=1)
            depth = float(mesh.depth[int(np.argmin(d2))])
        attrs["depth"] = np.array([depth])
    return mesh.with_added(xy_new=xy, node_attrs_new=attrs), mesh.n_nodes


def plan_insert(mesh: Mesh, xy, elem=None, flip=True, snap_m=None):
    """What adding a joined node at xy would do, worked out on the elements around it only.

    Inside an element: it becomes three.  On an edge between two elements: they become four.  On the mesh's edge: the
    element becomes two.  A point within snap_m metres of an edge (never more than a quarter of the element's height;
    default a tenth of it) goes on that edge.  With flip, edges nearby are then flipped where that raises quality; no
    node moves.  elem: the element at xy, or a near one when xy is just outside the mesh (found if not given).
    Returns a dict: ok, reason; kind ('inside', 'edge' or 'mesh edge'), xy, parents and weights (what the node's values
    are interpolated from), split (the edge), rows (index, or -1 for an added element; new nodes; the new node is
    mesh.n_nodes), source (the element each row takes its attributes from), quality and flips."""
    from dataclasses import replace
    p = np.asarray(xy, float).reshape(2)
    k = np.array([math.cos(math.radians(p[1])), 1.0]) * 111194.93 if mesh.geographic else np.ones(2)     # metres near p
    if elem is None:
        elem = int(_locate(replace(mesh, xy=mesh.xy * k, geographic=False), (p * k)[None])[0][0])
    no = lambda why: {"ok": False, "reason": why}

    def weights(e):
        A, B, C = mesh.xy[mesh.tri[e]] * k
        M = np.array([B - A, C - A]).T
        w = np.linalg.solve(M, p * k - A) if abs(np.linalg.det(M)) > 1e-300 else np.array([-1.0, -1.0])
        return np.array([1 - w.sum(), *w])
    if weights(elem).min() < -1e-9:                 # outside: the nearest place on the edge of the mesh around here
        near = mesh.ring_elements(mesh.tri[elem], 1)
        sides = mesh.tri[near][:, [[1, 2], [2, 0], [0, 1]]].reshape(-1, 2)
        A, B = mesh.xy[sides[:, 0]] * k, mesh.xy[sides[:, 1]] * k
        s = np.clip(((p * k - A) * (B - A)).sum(1) / np.maximum(((B - A) ** 2).sum(1), 1e-300), 0, 1)
        d = np.hypot(*(A + s[:, None] * (B - A) - p * k).T)
        j = int(np.argmin(d))
        elem = int(near[j // 3])
        if weights(elem).min() < -1e-9 and d[j] > (snap_m if snap_m is not None else 0.1 * np.hypot(*(B - A)[j])):
            return no("outside the mesh: click on an element or on the mesh's edge")
    t, w = mesh.tri[elem], weights(elem)
    Q = mesh.xy[t] * k
    L = np.hypot(*(Q[[2, 0, 1]] - Q[[1, 2, 0]]).T)                  # the side opposite each corner
    area2 = abs((Q[1, 0] - Q[0, 0]) * (Q[2, 1] - Q[0, 1]) - (Q[1, 1] - Q[0, 1]) * (Q[2, 0] - Q[0, 0]))
    height = area2 / np.maximum(L, 1e-300)
    tol = min(0.1 * height.min() if snap_m is None else float(snap_m), 0.25 * height.min())
    i = int(np.argmin(w * height))
    on_edge = w[i] * height[i] <= tol
    if on_edge:
        a, b = int(t[(i + 1) % 3]), int(t[(i + 2) % 3])
        A, B = mesh.xy[a] * k, mesh.xy[b] * k
        s = float(np.dot(p * k - A, B - A) / np.dot(B - A, B - A))
        if min(s, 1 - s) * L[i] <= max(tol, 0.02 * L[i]):
            return no("a node is already there")
        parents, w = np.array([a, b]), np.array([1 - s, s])
        E0 = np.intersect1d(mesh.ring_elements([a], 1), mesh.ring_elements([b], 1))
        for q in mesh.boundaries:
            if q.back is not None and any(_side_index(f, a, b) is not None for f in (q.nodes, q.back)):
                return no("a weir's face: its nodes are in pairs (edit the weir's line and build again)")
        if len(E0) > 2:
            return no("more than two elements share this edge")
    else:
        parents, E0 = t.copy(), np.array([elem])
    if mesh.frozen[E0].any():
        return no("the element is locked")
    v, pos = mesh.n_nodes, w @ mesh.xy[parents]
    rows, src = [], []
    for e in E0:
        r = mesh.tri[e]
        if on_edge:
            c = int([q for q in range(3) if r[q] not in (a, b)][0])
            c, u1, u2 = int(r[c]), int(r[(c + 1) % 3]), int(r[(c + 2) % 3])
            new = [[c, u1, v], [c, v, u2]]
        else:
            new = [[int(r[0]), int(r[1]), v], [int(r[1]), int(r[2]), v], [int(r[2]), int(r[0]), v]]
        rows += [(int(e), new[0])] + [(-1, q) for q in new[1:]]
        src += [int(e)] * len(new)
    # the elements around, with the split made: checks and flips are done there
    E1 = mesh.ring_elements(np.unique(mesh.tri[E0].ravel()), 1)
    sub, es, nidx = mesh.local_submesh(E1)
    ren = {int(q): j for j, q in enumerate(nidx)}
    ren[v] = len(nidx)
    tri = sub.tri.copy()
    at = {int(e): j for j, e in enumerate(es)}
    ids, sources = es.tolist(), es.tolist()
    for (e, r), s0 in zip(rows, src):
        r = [ren[q] for q in r]
        if e >= 0:
            tri[at[e]] = r
        else:
            tri = np.vstack([tri, r])
            ids.append(-1)
            sources.append(s0)
    cs = sub.constraints
    if on_edge and len(cs):
        cs = _split_segments(cs, ren[a], ren[b], ren[v])
    xy_loc = np.vstack([sub.xy, pos]) * k
    work = Mesh(xy_loc, tri, {}, {}, [], None, None, False, constraints=cs if len(cs) else None)
    ids = np.array(ids)
    if (_area2(work.xy, work.tri[np.isin(np.arange(len(tri)), [at[int(e)] for e in E0]) | (ids < 0)]) <= 0).any():
        return no("an element would be turned over")
    n_flips = 0
    if flip:
        work.frozen = ~(np.isin(ids, E1) | (ids < 0)) | np.r_[mesh.frozen[es], np.zeros(len(tri) - len(es), bool)]
        r = flip_edges(work, criterion="quality")
        n_flips, work = int(r.changed), r.mesh
    back = np.r_[nidx, v]
    full = back[work.tri]
    same = np.zeros(len(tri), bool)
    same[:len(es)] = (full[:len(es)] == mesh.tri[es]).all(axis=1)
    ch = np.flatnonzero(~same)
    return {"ok": True, "kind": ("edge" if len(E0) == 2 else "mesh edge") if on_edge else "inside", "xy": pos,
            "parents": parents, "weights": w, "split": (a, b) if on_edge else None, "index": ids[ch], "rows": full[ch],
            "source": np.array(sources)[ch], "quality": _quality(work.xy, work.tri[ch]), "flips": n_flips,
            "quality_before": _quality(np.vstack([sub.xy, pos]) * k, sub.tri[ch[ch < len(es)]])}


def _side_index(nodes, a, b):
    """Where a-b (either way) is a step of an ordered node list: i for nodes[i], nodes[i + 1]; None if it is not."""
    n = np.asarray(nodes)
    hit = np.flatnonzero(((n[:-1] == a) & (n[1:] == b)) | ((n[:-1] == b) & (n[1:] == a)))
    return int(hit[0]) if len(hit) else None


def _split_segments(cs, a, b, v):
    hit = ((cs[:, 0] == a) & (cs[:, 1] == b)) | ((cs[:, 0] == b) & (cs[:, 1] == a))
    return np.vstack([cs[~hit], [[a, v], [v, b]]]) if hit.any() else cs


def _mid_text(x, y, s):
    """Trailing columns of a boundary node (barrier height, coefficients) between two nodes' columns."""
    try:
        q = [(1 - s) * float(i) + s * float(j) for i, j in zip(str(x).split(), str(y).split())]
    except ValueError:
        return x
    return " ".join(f"{i:.6g}" for i in q)


def insert_node(mesh: Mesh, xy, elem=None, flip=True, snap_m=None):
    """Add a node at xy and join it to the mesh (see plan_insert).  Depths and nodal attributes are interpolated; a
    boundary or constraint line running along a split edge gains the node.  Returns (new mesh, plan); the mesh is
    unchanged when the node is refused (plan['reason'])."""
    p = plan_insert(mesh, xy, elem, flip, snap_m)
    if not p["ok"]:
        return mesh, p
    v, par, w = mesh.n_nodes, p["parents"], p["weights"]
    attrs = {}
    for name, A in mesh.node_attrs.items():
        if name == ORIGIN_ATTR:
            new = np.full((1,) + A.shape[1:], -1, A.dtype)
        elif name == WORK_ATTR:
            new = np.zeros(1, A.dtype)
        elif A.dtype.kind == "f":
            new = np.tensordot(w, A[par], axes=1)[None]
        else:
            new = A[[par[int(np.argmax(w))]]]
        attrs[name] = np.concatenate([A, np.asarray(new, A.dtype).reshape((1,) + A.shape[1:])])
    old, add = p["index"] >= 0, p["index"] < 0
    tri = np.vstack([mesh.tri, p["rows"][add]])
    tri[p["index"][old]] = p["rows"][old]
    eattrs = {name: np.concatenate([A, A[p["source"][add]]]) for name, A in mesh.elem_attrs.items()}
    bnds, cs = mesh.boundaries, mesh.constraints
    if p["split"] is not None:
        a, b = p["split"]
        cs = _split_segments(cs, a, b, v) if len(cs) else cs
        bnds = []
        for q in mesh.boundaries:
            i = _side_index(q.nodes, a, b)
            if i is None and p["kind"] == "mesh edge" and q.kind == "land" and q.ibtype in (1, 11, 21) and len(q.nodes) > 2 \
                    and {int(q.nodes[0]), int(q.nodes[-1])} == {a, b}:
                i = len(q.nodes) - 1                     # an island whose closing side is not written out
            if i is not None:
                q = q.copy()
                j = (i + 1) % len(q.nodes)
                s = w[1] if q.nodes[i] == a else w[0]
                if q.extra is not None:
                    q.extra.insert(i + 1, _mid_text(q.extra[i], q.extra[j], s))
                q.nodes = np.insert(q.nodes, i + 1, v)
            bnds.append(q)
    out = Mesh(np.vstack([mesh.xy, p["xy"]]), tri, attrs, eattrs, bnds, np.r_[mesh.fixed, False],
               np.r_[mesh.frozen, np.zeros(int(add.sum()), bool)], mesh.geographic, mesh.projection, mesh.title,
               cs if len(cs) else None)
    return out, p


def _tri_overlap(A, B, eps):
    """True if two triangles (3, 2) overlap with positive area (touching edges or vertices do not count)."""
    for T in (A, B):
        for i in range(3):
            e = T[(i + 1) % 3] - T[i]
            nrm = np.array([-e[1], e[0]])
            pa, pb = A @ nrm, B @ nrm
            if pa.max() <= pb.min() + eps * np.abs(nrm).sum() or pb.max() <= pa.min() + eps * np.abs(nrm).sum():
                return False
    return True


def add_element(mesh: Mesh, nodes, min_quality: float = 0.0):
    """Add an element on three existing nodes if it is valid: a proper triangle (quality above min_quality),
    not a copy of an existing element, and not overlapping any element (sharing edges or vertices is fine).
    Returns (new mesh, info); the mesh is unchanged when the element is refused (info['reason'])."""
    a, b, c = (int(v) for v in nodes)
    info = {"ok": False, "nodes": [a, b, c]}
    if len({a, b, c}) < 3:
        info["reason"] = "three different nodes are needed"
        return mesh, info
    from .mesh import TransverseMercator
    pts = mesh.xy[[a, b, c]]
    proj = TransverseMercator.centred_on(pts[:, 0]) if mesh.geographic else None
    fwd = (lambda q: proj.forward(q[:, 0], q[:, 1])) if proj else (lambda q: np.asarray(q, float))
    P = fwd(pts)
    if _area2(P, np.array([[0, 1, 2]]))[0] < 0:
        b, c = c, b
        P = P[[0, 2, 1]]
    q = float(_quality(P, np.array([[0, 1, 2]]))[0])
    info.update(nodes=[a, b, c], quality=q)
    if q <= max(min_quality, 1e-6):
        info["reason"] = f"the triangle is degenerate or too poor (quality {q:.3f})"
        return mesh, info
    used = mesh.used_nodes
    if used[[a, b, c]].all():
        common = np.intersect1d(np.intersect1d(mesh.ring_elements([a], 1), mesh.ring_elements([b], 1)), mesh.ring_elements([c], 1))
        if len(common):
            info["reason"] = "that element already exists"
            return mesh, info
    # elements whose bounding boxes meet the new triangle (vectorized over the mesh, exact test on the few)
    lo, hi = pts.min(axis=0), pts.max(axis=0)
    X, Y = mesh.xy[:, 0], mesh.xy[:, 1]
    t = mesh.tri
    ex0 = np.minimum(np.minimum(X[t[:, 0]], X[t[:, 1]]), X[t[:, 2]]); ex1 = np.maximum(np.maximum(X[t[:, 0]], X[t[:, 1]]), X[t[:, 2]])
    ey0 = np.minimum(np.minimum(Y[t[:, 0]], Y[t[:, 1]]), Y[t[:, 2]]); ey1 = np.maximum(np.maximum(Y[t[:, 0]], Y[t[:, 1]]), Y[t[:, 2]])
    cand = np.flatnonzero((ex1 >= lo[0]) & (ex0 <= hi[0]) & (ey1 >= lo[1]) & (ey0 <= hi[1]))
    scale = float(np.abs(P - P.mean(axis=0)).max())
    for e in cand:
        Q = fwd(mesh.xy[t[e]])
        if _tri_overlap(P, Q, 1e-9 * scale):
            info["reason"] = f"it would overlap element {e + 1}"
            return mesh, info
    # no existing node strictly inside the triangle
    near = np.flatnonzero((X >= lo[0]) & (X <= hi[0]) & (Y >= lo[1]) & (Y <= hi[1]))
    near = near[~np.isin(near, [a, b, c])]
    if len(near):
        Qn = fwd(mesh.xy[near])
        inside = _points_in_tri(Qn, P)
        def strict(pp):
            d = [(P[(i + 1) % 3, 0] - P[i, 0]) * (pp[:, 1] - P[i, 1]) - (P[(i + 1) % 3, 1] - P[i, 1]) * (pp[:, 0] - P[i, 0]) for i in range(3)]
            return (np.stack(d, 1) > 1e-9 * scale * scale).all(axis=1)
        if strict(Qn).any():
            info["reason"] = f"node {int(near[strict(Qn)][0]) + 1} lies inside it"
            return mesh, info
    # no edge of the mesh may end up shared by more than two elements
    for u, v in ((a, b), (b, c), (c, a)):
        shared = np.intersect1d(mesh.ring_elements([u], 1), mesh.ring_elements([v], 1)) if used[u] and used[v] else []
        if len(shared) >= 2:
            info["reason"] = f"edge {u + 1}-{v + 1} already has elements on both sides"
            return mesh, info
    info["ok"] = True
    src = {}
    return mesh.with_added(tri_new=np.array([[a, b, c]])), info
