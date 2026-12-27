"""Operations on whole meshes (OceanMesh2D msh methods): extract a region, remesh a patch, merge two meshes
(the second takes precedence where they overlap) and limit the Courant number by removing nodes
(CheckTimestep / bound_courant_number).

Remeshing and merging cut a hole, then fill it with a small force-balance mesh whose boundary nodes are the
existing nodes around the hole, held fixed, so the new elements join the old ones edge to edge.

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import Delaunay, cKDTree

from . import parallel as par
from .domain import inpoly, ring_edges
from .mesh import Mesh, TransverseMercator, plane_for
from .operators import _quality, delete_elements, OpResult
from .patch import points_in_polygon


def _keep_bc(new, olds):
    """Boundary strings of the new mesh following those of the meshes it came from (if they had any)."""
    from .boundary import transfer_boundaries
    if not any(m.boundaries for m in olds):
        return new
    out, _ = transfer_boundaries(new, olds)
    return out


def same_edge(a: Mesh, b: Mesh):
    """Whether two meshes have the same boundary edges, by the positions of their nodes."""
    def rows(m):
        e = m.xy[m.boundary_edges]
        swap = (e[:, 0, 0] > e[:, 1, 0]) | ((e[:, 0, 0] == e[:, 1, 0]) & (e[:, 0, 1] > e[:, 1, 1]))
        e = np.where(swap[:, None, None], e[:, ::-1], e).reshape(-1, 4)
        return e[np.lexsort(e.T)]
    x, y = rows(a), rows(b)
    return x.shape == y.shape and bool((x == y).all())


def _patch_bc(new, old, labels):
    """Boundary strings after a patch: as they were when the mesh's edge is, else made again from their labels (left to
    the caller when labels is False)."""
    if not labels or not old.boundaries or same_edge(old, new):
        return new
    return _keep_bc(new, [old])


# ----------------------------------------------------------------------------- planar helpers
def _cross2(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def _elem_size(P, t):
    return np.sqrt(np.abs(_cross2(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])) * 2 / math.sqrt(3))


def boundary_graded_size(base_size, pfix, bedges, g=0.2):
    """Sizes that equal the hole's own edge lengths along its boundary and grade (rate g) to base_size
    inside, so the new mesh can follow the existing boundary edges."""
    if len(bedges) == 0:
        return base_size
    a, b = pfix[bedges[:, 0]], pfix[bedges[:, 1]]
    mid = 0.5 * (a + b)
    Lb = np.hypot(*(b - a).T)
    tree = cKDTree(mid)

    def size(Q):
        d, i = tree.query(Q, workers=par.workers())
        h = base_size(Q)
        lb = Lb[i]
        w = np.clip(1 - g * d / np.maximum(np.abs(h - lb), 1e-9), 0, 1)
        return h + (lb - h) * w
    return size


def _frame(mesh: Mesh):
    if mesh.geographic:
        proj = plane_for(mesh.xy)
        return proj, proj.forward(mesh.xy[:, 0], mesh.xy[:, 1])
    return None, mesh.xy.copy()


def _back(proj, P):
    return proj.inverse(P[:, 0], P[:, 1]) if proj is not None else P


def _loops_of(tri):
    """Ordered boundary loops (node index arrays) of a set of triangles (consistently oriented)."""
    he = np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    key = np.minimum(he[:, 0], he[:, 1]).astype(np.int64) * (he.max() + 1) + np.maximum(he[:, 0], he[:, 1])
    u, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    b = he[cnt[inv] == 1]
    nxt = {}
    for a, c in b.tolist():
        nxt.setdefault(a, []).append(c)
    loops, seen = [], set()
    for a0, c0 in b.tolist():
        if (a0, c0) in seen:
            continue
        seq, a, c = [a0], a0, c0
        while (a, c) not in seen:
            seen.add((a, c))
            seq.append(c)
            cand = [x for x in nxt.get(c, []) if (c, x) not in seen]
            if not cand:
                break
            a, c = c, cand[0]
        if seq[-1] == seq[0]:
            seq = seq[:-1]
        loops.append(np.array(seq))
    return loops


class PolyRegion:
    """A planar region: inside the `include` rings and outside the `exclude` rings (each even-odd)."""

    def __init__(self, include, exclude=(), h=1.0):
        self.inc = ring_edges(include)
        self.exc = ring_edges(list(exclude))
        segs = np.concatenate([e for e in (self.inc, self.exc) if len(e)])
        A, B = segs[:, 0], segs[:, 1]
        L = np.hypot(*(B - A).T)
        ok = L > 1e-12
        A, B, L = A[ok], B[ok], L[ok]
        M = 0.5 * (A + B)
        nrm = np.c_[-(B - A)[:, 1], (B - A)[:, 0]] / L[:, None]
        eps = np.minimum(0.25 * L, 0.01 * h)[:, None]
        s1, s2 = self.inside(M + eps * nrm), self.inside(M - eps * nrm)
        on = s1 != s2
        self.A, self.B = A[on], B[on]
        self.tree = cKDTree(0.5 * (self.A + self.B))

    def inside(self, P):
        ins = inpoly(P, self.inc)
        if len(self.exc):
            ins &= ~inpoly(P, self.exc)
        return ins

    def sdf(self, P):
        from .domain import segment_project
        _, d = segment_project(P, self.A, self.B, self.tree)
        return np.where(self.inside(P), -d, d)

    def project(self, P):
        from .domain import segment_project
        q, _ = segment_project(P, self.A, self.B, self.tree)
        return q


PATCH_POINTS = 1.2       # (measured on 48 patches: 1.0 gave elements 6% too large, and in the worst patch 39% within 25% of the size; now 2% and 66%)


def fill_region(region: PolyRegion, size, pfix, itmax=60, seed=0, bedges=None, clearance=1.05, oversample=4.0):
    """Small DistMesh: a triangulation of `region` with sizes size(P) whose fixed points pfix (the hole's
    boundary nodes) stay put.  Returns (points, triangles) with pfix first.  oversample: initial points per
    node of an equilateral mesh of the sizes (PATCH_POINTS: element sizes follow size(P), as points near the edge are left out; the merge
    gap filler uses 4)."""
    rng = np.random.default_rng(seed)
    lo = np.r_[region.A, region.B].min(axis=0)
    hi = np.r_[region.A, region.B].max(axis=0)
    h_min = max(float(np.min(size(pfix))) if len(pfix) else 1.0, 1e-9)
    # initial points by rejection sampling against the size
    area = (hi - lo).prod()
    n_try = int(min(4e6, max(100, oversample * area / (h_min ** 2 * math.sqrt(3) / 2))))
    P = lo + rng.random((n_try, 2)) * (hi - lo)
    P = P[region.sdf(P) < -0.3 * h_min]
    if len(P):
        h = size(P)
        P = P[rng.random(len(P)) < (h_min / h) ** 2]
    if len(pfix) and len(P):
        dd, _ = cKDTree(pfix).query(P)
        P = P[dd > 0.6 * size(P)]
    nfix = len(pfix)
    p = np.vstack([pfix, P])
    Fscale, deltat = 1.2, 0.2
    for it in range(itmax):
        tri = Delaunay(p)
        t = tri.simplices
        t = t[region.inside(p[t].mean(axis=1))]
        if len(t) == 0:
            break
        e = np.sort(np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
        bars = np.unique(e, axis=0)
        v = p[bars[:, 0]] - p[bars[:, 1]]
        L = np.hypot(*v.T)
        hb = size(0.5 * (p[bars[:, 0]] + p[bars[:, 1]]))
        L0 = hb * Fscale * math.sqrt(np.sum(L ** 2) / np.sum(hb ** 2))
        F = np.maximum(L0 - L, 0)
        Fv = (F / np.maximum(L, 1e-12))[:, None] * v
        n = len(p)
        Ft = np.c_[np.bincount(bars[:, 0], Fv[:, 0], n) - np.bincount(bars[:, 1], Fv[:, 0], n),
                   np.bincount(bars[:, 0], Fv[:, 1], n) - np.bincount(bars[:, 1], Fv[:, 1], n)]
        Ft[:nfix] = 0
        p = p + deltat * Ft
        if n > nfix:
            free = np.arange(nfix, n)
            d = region.sdf(p[free])
            out = free[d > -0.2 * size(p[free])]
            if len(out):
                # free points must stay well inside, away from the fixed boundary nodes
                q = region.project(p[out])
                nrm = p[out] - q
                ln = np.maximum(np.hypot(*nrm.T), 1e-12)
                ins = region.inside(p[out])
                sgn = np.where(ins, 1.0, -1.0)
                p[out] = q + (sgn / ln)[:, None] * nrm * 0.25 * size(q)[:, None]
    if bedges is not None and len(bedges) and len(p) > nfix:
        # no free point may sit in the diametral circle of a boundary edge (so Delaunay keeps the edge)
        a, b = p[bedges[:, 0]], p[bedges[:, 1]]
        mid, rad = 0.5 * (a + b), 0.5 * np.hypot(*(b - a).T)
        tr = cKDTree(p[nfix:])
        bad = set()
        for k, lst in enumerate(tr.query_ball_point(mid, rad * clearance + 1e-12)):
            bad.update(lst)
        if bad:
            keepf = np.ones(len(p) - nfix, bool)
            keepf[list(bad)] = False
            p = np.vstack([p[:nfix], p[nfix:][keepf]])
    tri = Delaunay(p)
    t = tri.simplices
    t = t[region.inside(p[t].mean(axis=1))]
    q = _quality(p, t)
    t[q < 0] = t[q < 0][:, [0, 2, 1]]
    return p, t


def _missing_edges(t, loops_global):
    """Boundary edges of the hole (pairs of fixed node indices) not present in triangles t."""
    e = np.sort(np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    have = set(map(tuple, e.tolist()))
    miss = 0
    for a, b in loops_global:
        if (min(a, b), max(a, b)) not in have:
            miss += 1
    return miss


def _stitch(mesh: Mesh, P_plan, proj, keep_elems, hole_nodes_global, p, t, nfix, name):
    """Join the fill (p, t) whose first nfix points are hole_nodes_global to the kept part of the mesh."""
    n_old = mesh.n_nodes
    new_idx = np.r_[hole_nodes_global, n_old + np.arange(len(p) - nfix)]
    tri_new = new_idx[t]
    xy_new = _back(proj, p[nfix:])
    from .operators import _locate
    base = Mesh(mesh.xy, mesh.tri[keep_elems], dict(mesh.node_attrs), {k: v[keep_elems] for k, v in mesh.elem_attrs.items()},
                mesh.boundaries, mesh.fixed, mesh.frozen[keep_elems], mesh.geographic, mesh.projection, mesh.title,
                mesh.constraints)
    # depths of new nodes: barycentric in the old mesh
    attrs = {}
    if len(xy_new):
        el, bc = _locate(mesh, xy_new)
        for k, v in mesh.node_attrs.items():
            if k.startswith("_"):
                attrs[k] = np.full((len(xy_new),) + v.shape[1:], np.nan if v.dtype.kind == "f" else 0, dtype=v.dtype)
                continue
            w = bc.reshape(bc.shape + (1,) * (v.ndim - 1))               # attributes with several values a node too
            col = lambda x: x.reshape((-1,) + (1,) * (v.ndim - 1))
            val = np.where(col(el >= 0), (v[mesh.tri[np.maximum(el, 0)]] * w).sum(1), np.nan)
            bad = np.isnan(val).reshape(len(val), -1).any(axis=1)
            if bad.any():
                _, nn = cKDTree(mesh.xy).query(xy_new[bad])
                val[bad] = v[nn]
            attrs[k] = val.astype(v.dtype)
    out = base.with_added(xy_new, tri_new, attrs, None)
    from .operators import delete_dangling
    out = out.compact() if hasattr(out, "compact") else out
    return out


def _hole(mesh, P, elems):
    """Ordered boundary loops (global node ids) of the union of elements `elems`."""
    loops = _loops_of(mesh.tri[elems])
    rings = [P[l] for l in loops]
    return loops, rings


def _weir_nodes(mesh: Mesh):
    w = [b.nodes for b in mesh.boundaries if b.back is not None] + [b.back for b in mesh.boundaries if b.back is not None]
    return np.unique(np.concatenate(w)) if w else np.zeros(0, np.int64)


def remesh_patch(mesh: Mesh, polygon_lonlat=None, elements=None, h=None, itmax=60, size_fn=None, oversample=PATCH_POINTS,
                 labels=True) -> OpResult:
    """Replace the elements inside a polygon (or the given elements) by a new mesh with size h (metres;
    None: the sizes of the elements removed, interpolated), joined to the rest edge to edge.  size_fn: element
    size (metres) at longitude/latitude points (the size function), used where it is finite.  Elements touching a
    weir are left alone; constraint segments inside the area stay element edges."""
    proj, P = _frame(mesh)
    if elements is None:
        cen = mesh.centroids()
        elements = np.flatnonzero(points_in_polygon(cen, np.asarray(polygon_lonlat, float)))
    elements = np.asarray(elements)
    wn = _weir_nodes(mesh)
    if len(wn) and len(elements):
        elements = elements[~np.isin(mesh.tri[elements], wn).any(axis=1)]
    if len(elements) == 0:
        return OpResult(mesh, "remesh_patch", 0, {"message": "no elements in the polygon"})
    loops, rings = _hole(mesh, P, elements)
    hole_nodes = np.unique(np.concatenate(loops))
    # constraint segments among the removed elements stay edges: their nodes are fixed points too
    cons = np.asarray(mesh.constraints, np.int64).reshape(-1, 2) if len(mesh.constraints) else np.zeros((0, 2), np.int64)
    if len(cons):
        en = np.unique(mesh.tri[elements].ravel())
        cons = cons[np.isin(cons, en).all(axis=1)]
        hole_nodes = np.union1d(hole_nodes, cons.ravel())
    region = PolyRegion(rings, (), h=float(np.median(np.hypot(*np.diff(P[loops[0]], axis=0).T))) if len(loops[0]) > 1 else 1.0)
    if size_fn is not None:
        cen = P[mesh.tri[elements]].mean(axis=1)
        sz = _elem_size(P, mesh.tri[elements])
        tree = cKDTree(cen)
        kk = min(4, len(sz))
        near = lambda Q: sz[tree.query(Q, k=kk)[1]].reshape(len(Q), -1).mean(axis=-1)
        def size0(Q):
            v = np.asarray(size_fn(_back(proj, Q)), float)
            bad = ~np.isfinite(v) | (v <= 0)
            if bad.any():
                v[bad] = near(Q[bad])
            return v
    elif h is None:
        cen = P[mesh.tri[elements]].mean(axis=1)
        sz = _elem_size(P, mesh.tri[elements])
        tree = cKDTree(cen)
        kk = min(4, len(sz))
        size0 = lambda Q: sz[tree.query(Q, k=kk)[1]].reshape(len(Q), -1).mean(axis=-1)
    else:
        size0 = lambda Q: np.full(len(Q), float(h))
    pairs = np.array([(np.searchsorted(hole_nodes, a), np.searchsorted(hole_nodes, b))
                      for l in loops for a, b in zip(l, np.roll(l, -1))]
                     + [(np.searchsorted(hole_nodes, a), np.searchsorted(hole_nodes, b)) for a, b in cons.tolist()])
    size = boundary_graded_size(size0, P[hole_nodes], pairs)
    for attempt in range(4):                   # another seed and more clearance if an edge was lost
        p, t = fill_region(region, size, P[hole_nodes], itmax=itmax, bedges=pairs, seed=attempt,
                           clearance=1.05 + 0.25 * attempt, oversample=oversample)
        miss = _missing_edges(t, pairs.tolist())
        if not miss:
            break
    if miss:
        return OpResult(mesh, "remesh_patch", 0, {"message": f"the new mesh did not follow {miss} edge(s) of the hole; "
                                                             "try a larger polygon or another size"})
    keep = np.ones(mesh.n_elems, bool)
    keep[elements] = False
    out = _stitch(mesh, P, proj, keep, hole_nodes, p, t, len(hole_nodes), "remesh")
    out = _patch_bc(out, mesh, labels)
    return OpResult(out, "remesh_patch", len(t), {"removed": int(len(elements)), "added": int(len(t)),
                                                  "message": f"remeshed {len(elements):,} elements as {len(t):,}"})


# ----------------------------------------------------------------------------- patches (Edit by hand)
PATCH_LIMIT = 20000


def _tri_locator(P, tri):
    """inside(Q): whether points lie in any of the triangles (k nearest centroids tested)."""
    if len(tri) == 0:
        return lambda Q: np.zeros(len(Q), bool)
    tree = cKDTree(P[tri].mean(axis=1))
    k = min(10, len(tri))

    def inside(Q):
        Q = np.asarray(Q, float).reshape(-1, 2)
        if not len(Q):
            return np.zeros(0, bool)
        _, cand = tree.query(Q, k)
        cand = cand.reshape(len(Q), -1)
        a, b, c = P[tri[cand, 0]], P[tri[cand, 1]], P[tri[cand, 2]]
        v0, v1, v2 = b - a, c - a, Q[:, None, :] - a
        det = v0[..., 0] * v1[..., 1] - v0[..., 1] * v1[..., 0]
        det = np.where(det == 0, 1e-300, det)
        l1 = (v2[..., 0] * v1[..., 1] - v2[..., 1] * v1[..., 0]) / det
        l2 = (v0[..., 0] * v2[..., 1] - v0[..., 1] * v2[..., 0]) / det
        return ((l1 >= 1e-9) & (l2 >= 1e-9) & (1 - l1 - l2 >= 1e-9)).any(axis=1)
    return inside


class _FillRegion:
    """The region a patch fills, given by an inside test and the candidate segments of its edge (those where the
    test changes sides are kept), with the same queries as PolyRegion."""

    def __init__(self, inside, A, B, h):
        self.inside = inside
        L = np.hypot(*(B - A).T)
        ok = L > 1e-9
        A, B, L = A[ok], B[ok], L[ok]
        M = 0.5 * (A + B)
        nrm = np.c_[-(B - A)[:, 1], (B - A)[:, 0]] / L[:, None]
        eps = np.minimum(0.25 * L, 0.01 * h)[:, None]
        on = inside(M + eps * nrm) != inside(M - eps * nrm)
        self.A, self.B = A[on], B[on]
        self.on = on
        if not len(self.A):
            raise ValueError("nothing to fill")
        self.tree = cKDTree(0.5 * (self.A + self.B))

    def sdf(self, P):
        from .domain import segment_project
        _, d = segment_project(P, self.A, self.B, self.tree)
        return np.where(self.inside(P), -d, d)

    def project(self, P):
        from .domain import segment_project
        q, _ = segment_project(P, self.A, self.B, self.tree)
        return q


def _subdivide(A, B, step):
    """Segments split into pieces no longer than step (step: per segment)."""
    L = np.hypot(*(B - A).T)
    n = np.maximum(1, np.ceil(L / np.maximum(step, 1e-9)).astype(int))
    k = np.repeat(np.arange(len(A)), n)
    j = np.concatenate([np.arange(m) for m in n]) if len(n) else np.zeros(0, int)
    t0, t1 = (j / n[k])[:, None], ((j + 1) / n[k])[:, None]
    return A[k] + t0 * (B[k] - A[k]), A[k] + t1 * (B[k] - A[k])


def patch(mesh: Mesh, polygon_lonlat, mode="both", size=None, size_fn=None, domain=None, max_elems=PATCH_LIMIT,
          itmax=60, allow_large=False, mesh_to_ll=None, ll_to_mesh=None, labels=True) -> OpResult:
    """A patch of new elements in a drawn polygon (longitude/latitude for a geographic mesh, else mesh
    coordinates), joined to the mesh edge to edge:
      'remesh'  the elements whose centres are inside are replaced (OceanMesh2D remesh_patch);
      'fill'    the part of the polygon inside the meshing region (domain, if given) that holds no elements is meshed;
      'both'    both at once.
    Sizes: size_fn (the size function, metres at longitude/latitude points) where finite, else `size` (metres),
    else the sizes of the neighbouring elements.  Elements touching a weir are not removed; constraint segments
    stay edges; depths and attributes of new nodes come from the old mesh (barycentric, else nearest node).
    More than max_elems removed or added (estimated first) is refused unless allow_large (info 'large': N).
    labels=False leaves boundary strings of a changed edge to the caller (gui/localedit.py).
    For a mesh in planar coordinates, mesh_to_ll and ll_to_mesh convert (n, 2) points for size_fn and domain."""
    if mode not in ("remesh", "fill", "both"):
        raise ValueError(f"unknown patch mode {mode!r}")
    poly_ll = np.asarray(polygon_lonlat, float)
    if len(poly_ll) > 1 and np.allclose(poly_ll[0], poly_ll[-1]):
        poly_ll = poly_ll[:-1]
    if len(poly_ll) < 3:
        return OpResult(mesh, "patch", 0, {"message": "draw an area of at least three corners"})
    proj, P = _frame(mesh)
    poly = proj.forward(poly_ll[:, 0], poly_ll[:, 1]) if proj is not None else poly_ll.copy()
    cen = P[mesh.tri].mean(axis=1)
    es = _elem_size(P, mesh.tri)
    removed = np.flatnonzero(points_in_polygon(cen, poly)) if mode != "fill" else np.zeros(0, np.int64)
    wn = _weir_nodes(mesh)
    if len(wn) and len(removed):
        removed = removed[~np.isin(mesh.tri[removed], wn).any(axis=1)]
    lo, hi = poly.min(axis=0), poly.max(axis=0)
    # sizes: the size function, else typed, else the neighbours
    nb = np.flatnonzero(((cen >= lo - (hi - lo)) & (cen <= hi + (hi - lo))).all(axis=1))
    if not len(nb):
        _, nb = cKDTree(cen).query(0.5 * (lo + hi), k=min(20, len(cen)))
        nb = np.atleast_1d(nb)
    ntree = cKDTree(cen[nb])
    kk = min(4, len(nb))
    neigh = lambda Q: es[nb][ntree.query(Q, k=kk)[1]].reshape(len(Q), -1).mean(axis=-1)
    if proj is not None:
        to_ll = lambda Q: proj.inverse(Q[:, 0], Q[:, 1])
        fwd = lambda ll: proj.forward(ll[:, 0], ll[:, 1])
    else:
        to_ll = mesh_to_ll or (lambda Q: Q)
        fwd = ll_to_mesh or (lambda ll: ll)
    if proj is None and (mesh_to_ll is None or ll_to_mesh is None):
        domain = None if mesh_to_ll is None else domain
    def size0(Q):
        Q = np.asarray(Q, float).reshape(-1, 2)
        v = np.full(len(Q), np.nan)
        if size_fn is not None and len(Q):
            v = np.asarray(size_fn(to_ll(Q)), float).reshape(-1)
        if size is not None:
            v = np.where(np.isfinite(v) & (v > 0), v, float(size))
        bad = ~np.isfinite(v) | (v <= 0)
        if bad.any():
            v[bad] = neigh(Q[bad])
        return v
    if mode == "remesh":
        if max_elems is not None and len(removed) > max_elems and not allow_large:
            return OpResult(mesh, "patch", 0, {"large": int(len(removed)), "message": f"This patch is large ({len(removed):,} elements)"})
        r = remesh_patch(mesh, None, elements=removed, h=size, itmax=itmax, labels=labels,
                         size_fn=None if size_fn is None else (lambda ll: size_fn(ll)) if proj is not None else
                         (lambda xy: size_fn(to_ll(np.asarray(xy, float)))))
        r.info["mode"] = "remesh"
        return r
    keep = np.ones(mesh.n_elems, bool)
    keep[removed] = False
    # the mesh near the polygon (a margin of a few elements), and its boundary edges
    margin = 3 * float(np.max(es[nb])) if len(nb) else 0.0
    near = np.flatnonzero((P[mesh.tri].min(axis=1) <= hi + margin).all(axis=1) & (P[mesh.tri].max(axis=1) >= lo - margin).all(axis=1))
    kept_near = near[keep[near]]
    big = mesh.ring_elements(np.unique(mesh.tri[near].ravel()), 1) if len(near) else near
    big = big[keep[big]]
    def bedges_of(tris):
        e = np.sort(np.vstack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1) if len(tris) else np.zeros((0, 2), np.int64)
        u, c = np.unique(e, axis=0, return_counts=True)
        return u[c == 1], u
    kb_all, _ = bedges_of(mesh.tri[big])
    _, near_edges = bedges_of(mesh.tri[kept_near])
    nk = set(map(tuple, near_edges.tolist()))
    kept_b = np.array([e for e in kb_all.tolist() if tuple(e) in nk], np.int64).reshape(-1, 2)
    hole_b, _ = bedges_of(mesh.tri[removed])
    in_kept = _tri_locator(P, mesh.tri[kept_near])
    in_hole = _tri_locator(P, mesh.tri[removed])
    if domain is not None:
        dom_in = lambda Q: domain.inside(domain.from_lonlat(to_ll(Q)))
    else:
        dom_in = lambda Q: np.ones(len(Q), bool)
    def inside(Q):
        Q = np.asarray(Q, float).reshape(-1, 2)
        ins = points_in_polygon(Q, poly)
        if ins.any():
            ins[ins] = dom_in(Q[ins])
        ins |= in_hole(Q)
        if ins.any():
            ins[ins] = ~in_kept(Q[ins])
        return ins
    # estimate the size of the job before filling
    g = np.linspace(0, 1, 60)
    G = lo + np.stack(np.meshgrid(g, g), -1).reshape(-1, 2) * (hi - lo)
    frac = float(inside(G).mean())
    area = frac * float(np.prod(hi - lo))
    hs = size0(G[inside(G)]) if frac > 0 else size0(0.5 * (lo + hi)[None])
    est = int(area / max(float(np.mean(hs ** 2)) * math.sqrt(3) / 4, 1e-9)) + len(removed)
    if frac == 0:
        return OpResult(mesh, "patch", 0, {"message": "nothing to fill: the area is already meshed or outside the meshing region"})
    if max_elems is not None and est > max_elems and not allow_large:
        return OpResult(mesh, "patch", 0, {"large": est, "message": f"This patch is large (about {est:,} elements)"})
    # the region's edge: the drawn polygon, the meshing boundary, the mesh's edges there
    h_typ = float(np.median(hs))
    pa, pb = poly, np.roll(poly, -1, axis=0)
    cand_A, cand_B, kind = [], [], []
    sa, sb = _subdivide(pa, pb, 0.5 * size0(0.5 * (pa + pb)))
    cand_A.append(sa); cand_B.append(sb); kind.append(np.zeros(len(sa), int))
    if domain is not None and domain.tree is not None:
        dA, dB = domain.to_lonlat(domain.A), domain.to_lonlat(domain.B)
        fa, fb = fwd(dA), fwd(dB)
        sel = ((np.minimum(fa, fb) <= hi + margin).all(axis=1) & (np.maximum(fa, fb) >= lo - margin).all(axis=1))
        if sel.any():
            sa, sb = _subdivide(fa[sel], fb[sel], 0.5 * size0(0.5 * (fa[sel] + fb[sel])))
            cand_A.append(sa); cand_B.append(sb); kind.append(np.ones(len(sa), int))
    mesh_e = np.unique(np.vstack([kept_b, hole_b]), axis=0) if len(kept_b) or len(hole_b) else np.zeros((0, 2), np.int64)
    cand_A.append(P[mesh_e[:, 0]]); cand_B.append(P[mesh_e[:, 1]]); kind.append(np.full(len(mesh_e), 2))
    A, B, K = np.vstack(cand_A), np.vstack(cand_B), np.concatenate(kind)
    try:
        region = _FillRegion(inside, A, B, h_typ)
    except ValueError:
        return OpResult(mesh, "patch", 0, {"message": "nothing to fill: the area is already meshed or outside the meshing region"})
    onK = K[np.hypot(*(B - A).T) > 1e-9][region.on]
    n_mesh_on = int((onK == 2).sum())
    iface = mesh_e[region.on[-len(mesh_e):]] if len(mesh_e) else mesh_e      # mesh edges on the patch's edge
    cons = np.asarray(mesh.constraints, np.int64).reshape(-1, 2) if len(mesh.constraints) else np.zeros((0, 2), np.int64)
    if len(cons) and len(removed):
        en = np.unique(mesh.tri[removed].ravel())
        cons = cons[np.isin(cons, en).all(axis=1)]
    else:
        cons = np.zeros((0, 2), np.int64)
    fixed_g = np.unique(np.r_[iface.ravel(), cons.ravel()]).astype(np.int64)
    # points along the free edge (drawn polygon, meshing boundary), spaced by the size
    fA, fB = region.A[onK != 2], region.B[onK != 2]
    samples = np.zeros((0, 2))
    if len(fA):
        hm = size0(0.5 * (fA + fB))
        sa, sb = _subdivide(fA, fB, hm)
        samples = np.vstack([sa, fB])
        samples = np.unique(np.round(samples, 6), axis=0)
        keep_s = np.ones(len(samples), bool)
        hs_s = size0(samples)
        if len(fixed_g):
            d, _ = cKDTree(P[fixed_g]).query(samples)
            keep_s &= d > 0.6 * hs_s
        samples, hs_s = samples[keep_s], hs_s[keep_s]
        # no edge point inside the circle on a mesh edge of the patch's edge (Delaunay would then not keep that edge)
        if len(samples) and len(iface):
            ea, eb = P[iface[:, 0]], P[iface[:, 1]]
            mid, rad = 0.5 * (ea + eb), 0.5 * np.hypot(*(eb - ea).T)
            tr = cKDTree(samples)
            bad = set()
            for lst in tr.query_ball_point(mid, rad * 1.3 + 1e-12):
                bad.update(lst)
            if bad:
                ok = np.ones(len(samples), bool); ok[list(bad)] = False
                samples, hs_s = samples[ok], hs_s[ok]
        # thin to about one point per size along the edge (greedy, in order of x then y)
        if len(samples):
            tr = cKDTree(samples)
            alive = np.ones(len(samples), bool)
            for i in range(len(samples)):
                if alive[i]:
                    for j in tr.query_ball_point(samples[i], 0.7 * hs_s[i]):
                        if j != i:
                            alive[j] = False
            samples = samples[alive]
    pfix = np.vstack([P[fixed_g], samples]) if len(samples) else P[fixed_g]
    gid = {int(v): k for k, v in enumerate(fixed_g)}
    pairs = np.array([(gid[int(a)], gid[int(b)]) for a, b in np.vstack([iface, cons]).tolist()], np.int64).reshape(-1, 2)
    sz = boundary_graded_size(size0, P[fixed_g], pairs[:len(iface)]) if len(iface) else size0
    miss = None
    for attempt in range(4):
        p, t = fill_region(region, sz, pfix, itmax=itmax, bedges=pairs if len(pairs) else None, seed=attempt,
                           clearance=1.05 + 0.25 * attempt, oversample=PATCH_POINTS)
        miss = _missing_edges(t, pairs.tolist()) if len(pairs) else 0
        if not miss and len(t):
            break
    if not len(t):
        return OpResult(mesh, "patch", 0, {"message": "nothing to fill: the area is too small for an element of this size"})
    if miss:
        return OpResult(mesh, "patch", 0, {"message": f"the new elements did not follow {miss} edge(s) of the mesh; "
                                                      "try a larger area or another size"})
    # flat elements along a free edge of the patch (three points of the drawn line in a row) are left out
    held = pairs[:len(iface)]
    held = np.sort(held, axis=1) @ np.r_[len(p), 1] if len(held) else np.zeros(0, np.int64)
    for _ in range(20):
        e = np.sort(np.stack([t[:, [1, 2]], t[:, [2, 0]], t[:, [0, 1]]], axis=1), axis=2) @ np.r_[len(p), 1]
        u, inv, cnt = np.unique(e, return_inverse=True, return_counts=True)
        free = ((cnt[inv.reshape(e.shape)] == 1) & ~np.isin(e, held)).any(axis=1)
        flat = free & (_quality(p, t) < 0.1)
        if not flat.any() or flat.all():
            break
        t = t[~flat]
    # no new element may overlap the mesh kept: an element with a point of its edges inside a kept element is
    # dropped (where the drawn area meets the mesh at a sharp corner), leaving that corner as it was
    tt = np.r_[0.25, 0.5, 0.75]
    probes = np.concatenate([p[t[:, i]][:, None, :] * (1 - tt)[None, :, None] + p[t[:, j]][:, None, :] * tt[None, :, None]
                             for i, j in ((0, 1), (1, 2), (2, 0))], axis=1)
    over = in_kept(probes.reshape(-1, 2)).reshape(len(t), -1).any(axis=1)
    dropped = int(over.sum())
    if dropped:
        t = t[~over]
        if not len(t):
            return OpResult(mesh, "patch", 0, {"message": "the new elements would overlap the mesh here; draw the area "
                                                          "a little differently"})
    out = _stitch_fill(mesh, proj, keep, fixed_g, p, t)
    # improve the new elements only: flips and node moves inside the patch (its edge stays put)
    from .operators import flip_around, hill_climb_smooth
    new_nodes = np.arange(mesh.n_nodes, out.n_nodes)
    if len(new_nodes):
        try:
            out, _, _ = flip_around(out, new_nodes)
            region_mask = np.zeros(out.n_nodes, bool)
            region_mask[new_nodes] = True
            out = hill_climb_smooth(out, passes=4, region=region_mask).mesh
            now = _values_at(mesh, out.xy[new_nodes])             # the nodes have moved: values where they are now
            for k in out.node_attrs:
                if not k.startswith("_"):
                    out.node_attrs[k] = np.r_[out.node_attrs[k][:mesh.n_nodes], now[k]]
        except Exception:                          # an improvement that fails leaves the fill as it is
            pass
    out = out.compact() if hasattr(out, "compact") else out
    out = _patch_bc(out, mesh, labels)
    added = int(out.n_elems - (mesh.n_elems - len(removed)))
    q = _quality(*(_frame(out)[1], out.tri[mesh.n_elems - len(removed):]))
    msg = (f"patch: {len(removed):,} elements replaced and " if len(removed) else "patch: ") + \
          f"{added:,} new elements (smallest quality {float(q.min()):.2f})"
    if dropped:
        msg += f"; {dropped} element{'s' if dropped != 1 else ''} at sharp corners against the mesh left out"
    if mesh.boundaries and n_mesh_on < len(region.A):
        msg += "; boundaries changed near the patch: check them (Boundaries) or make them again"
    return OpResult(out, "patch", added, {"removed": int(len(removed)), "added": added, "mode": mode, "message": msg,
                                          "q_min": float(q.min()), "estimate": est})


def _values_at(mesh: Mesh, xy_new):
    """Depths and attributes of a mesh at points: interpolated inside it, the nearest node's outside."""
    from .operators import _locate
    attrs = {}
    if len(xy_new):
        el, bc = _locate(mesh, xy_new)
        inside = np.zeros(len(xy_new), bool)
        if len(el):
            a, b, c = (mesh.xy[mesh.tri[el, j]] for j in range(3))
            back = (bc[:, :1] * a + bc[:, 1:2] * b + bc[:, 2:3] * c)
            inside = np.hypot(*(back - xy_new).T) < 1e-9 * (1 + np.abs(xy_new).max())
        _, nn = cKDTree(mesh.xy).query(xy_new)
        for k, v in mesh.node_attrs.items():
            if k.startswith("_"):
                attrs[k] = np.full((len(xy_new),) + v.shape[1:], np.nan if v.dtype.kind == "f" else 0, dtype=v.dtype)
                continue
            w = bc.reshape(bc.shape + (1,) * (v.ndim - 1))               # attributes with several values a node too
            col = lambda x: x.reshape((-1,) + (1,) * (v.ndim - 1))
            val = np.where(col(inside), (v[mesh.tri[np.maximum(el, 0)]] * w).sum(1), v[nn])
            attrs[k] = val.astype(v.dtype)
    return attrs


def _stitch_fill(mesh: Mesh, proj, keep_elems, fixed_g, p, t):
    """Join a fill (p, t) whose first len(fixed_g) points are mesh nodes fixed_g to the kept part of the mesh;
    new nodes get depths and attributes from the old mesh (barycentric, else nearest)."""
    n_old, nf = mesh.n_nodes, len(fixed_g)
    new_idx = np.r_[fixed_g, n_old + np.arange(len(p) - nf)].astype(np.int64)
    tri_new = new_idx[t]
    xy_new = _back(proj, p[nf:])
    base = Mesh(mesh.xy, mesh.tri[keep_elems], dict(mesh.node_attrs), {k: v[keep_elems] for k, v in mesh.elem_attrs.items()},
                mesh.boundaries, mesh.fixed, mesh.frozen[keep_elems], mesh.geographic, mesh.projection, mesh.title,
                mesh.constraints)
    return base.with_added(xy_new, tri_new, _values_at(mesh, xy_new), None)


def extract(mesh: Mesh, polygon_lonlat, keep="inside") -> OpResult:
    """Keep only the elements whose centres are inside (or outside) the polygon."""
    cen = mesh.centroids()
    ins = points_in_polygon(cen, np.asarray(polygon_lonlat, float))
    drop = np.flatnonzero(~ins if keep == "inside" else ins)
    if len(drop) == 0:
        return OpResult(mesh, "extract", 0, {"message": "nothing to remove"})
    new, *_ = delete_elements(mesh, drop, remove_dangling=True)
    new = _keep_bc(new, [mesh])
    return OpResult(new, "extract", len(drop), {"message": f"kept {new.n_elems:,} elements ({len(drop):,} removed)"})


MERGE_DEFAULTS = {"gap": 3.0, "width_m": None, "lock": 2.0, "lock_m": None, "grade": 0.15, "smooth": 6}


def _merge_frame(base, insert):
    proj = plane_for(np.vstack([base.xy, insert.xy])) if base.geographic else None
    fwd = (lambda xy: proj.forward(xy[:, 0], xy[:, 1])) if proj else (lambda xy: np.asarray(xy, float).copy())
    return proj, fwd


def _merge_zone(base, insert, fwd, gap=3.0, width_m=None, zone=None, lock=2.0, lock_m=None):
    """Where a nest goes into its parent: the parent elements removed (under the nest, or within the blend zone:
    `gap` parent elements of the nest's boundary, `width_m` metres, or inside the `zone` polygon given in mesh
    coordinates), and the lock distance (beyond it nothing is smoothed): `lock_m` metres, else `lock` times the
    nest's largest boundary edge (OceanMesh2D plus: twice its largest edge)."""
    if base.geographic != insert.geographic:
        raise ValueError("the parent and the nest must both be in longitude/latitude, or both in the same projection")
    Pb, Pi = fwd(base.xy), fwd(insert.xy)
    iloops = _loops_of(insert.tri)
    iedges_poly = ring_edges([Pi[l] for l in iloops])
    ibn = np.unique(np.concatenate(iloops))
    # edge lengths within each closed loop (no edge from the end of one loop to the start of the next)
    li = np.concatenate([np.hypot(*np.diff(np.vstack([Pi[l], Pi[l[:1]]]), axis=0).T) for l in iloops]) if iloops else np.zeros(0)
    hloc = float(np.median(li)) if len(li) else 1.0
    hmax = float(li.max()) if len(li) else hloc
    d_node, _ = cKDTree(Pi[ibn]).query(Pb, workers=par.workers())
    bad = inpoly(Pb, iedges_poly)
    if zone is not None and len(zone) >= 3:
        zq = fwd(np.asarray(zone, float)[:, :2])
        bad |= inpoly(Pb, ring_edges([zq]))
        how = "the drawn zone"
    elif width_m is not None and float(width_m) > 0:
        bad |= d_node < float(width_m)
        how = f"{float(width_m):g} m"
    else:
        he = _elem_size(Pb, base.tri)
        cnt = np.maximum(np.bincount(base.tri.ravel(), minlength=base.n_nodes), 1)
        hn = np.bincount(base.tri.ravel(), np.repeat(he, 3), base.n_nodes) / cnt
        bad |= d_node < float(gap) * np.maximum(hn, hloc)          # the zone is measured in parent elements
        how = f"{float(gap):g} parent elements"
    drop = np.flatnonzero(bad[base.tri].any(axis=1))
    lock_dist = float(lock_m) if lock_m not in (None, "") and float(lock_m) > 0 else float(lock) * hmax
    return {"Pb": Pb, "Pi": Pi, "iloops": iloops, "iedges_poly": iedges_poly, "ibn": ibn, "hloc": hloc, "hmax": hmax,
            "drop": drop, "lock": lock_dist, "how": how}


def merge_zone(base: Mesh, insert: Mesh, gap=3.0, width_m=None, zone=None, lock=2.0, lock_m=None):
    """The outlines to draw for a merge before it is made, in mesh coordinates: the nest's footprint, the blend
    zone's outer edge (the parent elements removed) and the lock line (parent elements beyond it stay as they are)."""
    proj, fwd = _merge_frame(base, insert)
    Z = _merge_zone(base, insert, fwd, gap, width_m, zone, lock, lock_m)
    back = (lambda P: _back(proj, P)) if proj else (lambda P: P)
    out = {"footprint": [back(Z["Pi"][l]) for l in Z["iloops"]], "zone": [], "lock": [], "removed": int(len(Z["drop"])),
           "lock_m": Z["lock"], "how": Z["how"], "nest_edge_m": Z["hloc"]}
    if len(Z["drop"]):
        Pb = Z["Pb"]
        out["zone"] = [back(Pb[l]) for l in _loops_of(base.tri[Z["drop"]])]
        hole_nodes = np.unique(base.tri[Z["drop"]].ravel())
        d, _ = cKDTree(Pb[hole_nodes]).query(Pb[base.tri].mean(axis=1), workers=par.workers())
        near = np.flatnonzero(d <= Z["lock"])
        near = np.union1d(near, Z["drop"])
        out["lock"] = [back(Pb[l]) for l in _loops_of(base.tri[near])]
    return out


def merge(base: Mesh, insert: Mesh, gap=3.0, itmax=40, width_m=None, zone=None, lock=2.0, lock_m=None, grade=0.15,
          smooth=6) -> OpResult:
    """Merge a nest mesh `insert` into a parent `base` (OceanMesh2D msh.plus, with the inset on top).

    Parent elements under the nest or within the blend zone are removed: the zone is `gap` parent elements wide
    (default 3), or `width_m` metres, or the `zone` polygon (mesh coordinates).  The gap is seeded with points at
    sizes graded from both meshes at rate `grade` and everything is triangulated together; elements are kept where
    their centre and edge midpoints lie inside either footprint.  Then nodes within the lock distance of the zone
    (`lock_m` metres, else `lock` times the nest's largest boundary edge) are smoothed for `smooth` passes (moves
    that only improve quality); nodes beyond it stay where they are.  Depths and nodal attributes go to every
    node from the nearest node of the inputs, the nest winning ties; boundary strings and weirs are carried over."""
    proj, fwd = _merge_frame(base, insert)
    Z = _merge_zone(base, insert, fwd, gap, width_m, zone, lock, lock_m)
    Pb, Pi, iloops, iedges_poly, ibn, hloc, drop = (Z[k] for k in ("Pb", "Pi", "iloops", "iedges_poly", "ibn", "hloc", "drop"))
    if len(drop) == 0:
        return OpResult(base, "merge", 0, {"message": "the meshes do not overlap: nothing merged"})
    bedges_poly = ring_edges([Pb[l] for l in _loops_of(base.tri)])
    keep_el = np.ones(base.n_elems, bool)
    keep_el[drop] = False
    if not keep_el.any():
        return OpResult(base, "merge", 0, {"message": "the blend zone covers the whole parent mesh: make it narrower"})
    used_b = np.zeros(base.n_nodes, bool)
    used_b[base.tri[keep_el].ravel()] = True
    # seed the gap (hole minus the nest's footprint) with points at sizes graded from both meshes
    hloops = _loops_of(base.tri[drop])
    region = PolyRegion([Pb[l] for l in hloops], [Pi[l] for l in iloops], h=hloc)
    src = np.vstack([Pb[base.tri[keep_el]].mean(axis=1), Pi[insert.tri].mean(axis=1)])
    val = np.r_[_elem_size(Pb, base.tri)[keep_el], _elem_size(Pi, insert.tri)]
    tr = cKDTree(src)
    kk = min(16, len(val))
    g = max(float(grade), 1e-3)

    def size(Q):
        d, i = tr.query(Q, k=kk, workers=par.workers())
        d, i = d.reshape(len(Q), -1), i.reshape(len(Q), -1)
        return (val[i] + g * d).min(axis=1)                    # graded: no faster than `grade` from any element
    # only the nodes on the gap's edges hold the filling in place (the rest of the parent is far away; giving
    # every parent node made each iteration triangulate the whole parent)
    edge_b = np.unique(np.concatenate(hloops))
    edge_b = edge_b[used_b[edge_b]]
    anchors = np.vstack([Pb[edge_b], Pi[ibn]])
    p, _ = fill_region(region, size, anchors, itmax=itmax)
    gapP = p[len(anchors):]
    # triangulate everything together
    Pall = np.vstack([Pb[used_b], Pi, gapP])
    tri = Delaunay(Pall).simplices
    cen = Pall[tri].mean(axis=1)
    inside_fp = lambda Q: inpoly(Q, bedges_poly) | inpoly(Q, iedges_poly)
    ok = inside_fp(cen)
    for i, j in ((0, 1), (1, 2), (2, 0)):
        # just inside each edge: a boundary edge's own midpoint lies on the footprint, where inside is a coin toss
        mid = 0.5 * (Pall[tri[:, i]] + Pall[tri[:, j]])
        ok &= inside_fp(mid + 0.05 * (cen - mid))
    tri = tri[ok]
    q = _quality(Pall, tri)
    tri = tri[np.abs(q) > 1e-6]
    q = _quality(Pall, tri)
    tri[q < 0] = tri[q < 0][:, [0, 2, 1]]
    xy = _back(proj, Pall) if proj else Pall
    out = Mesh(xy, tri, {}, {}, [], geographic=base.geographic, title=base.title)
    # constraint segments (and their fixed nodes) of both meshes held from the start, so cleaning and smoothing
    # leave them where they are
    out = out.with_constraints_from(base).with_constraints_from(insert)
    from .operators import delete_dangling, fill_holes, hill_climb_smooth, keep_largest_piece, make_traversable
    out = make_traversable(delete_dangling(out.compact()).mesh).mesh
    out = keep_largest_piece(fill_holes(out).mesh).mesh
    out = _keep_bc(out, [base, insert])
    # smoothing within the lock distance of the zone; everything beyond it stays
    zone_pts = np.vstack([gapP, Pb[np.unique(np.concatenate(hloops))]]) if len(gapP) else Pb[np.unique(np.concatenate(hloops))]
    dz, _ = cKDTree(zone_pts).query(fwd(out.xy), workers=par.workers())
    region_nodes = dz <= Z["lock"]
    moved = 0
    if smooth and int(smooth) > 0 and region_nodes.any():
        if out.geographic:
            pl = out.planar()
            r = hill_climb_smooth(pl, passes=int(smooth), region=region_nodes)
            moved = r.changed
            out = r.mesh.native(out)
        else:
            r = hill_climb_smooth(out, passes=int(smooth), region=region_nodes)
            moved, out = r.changed, r.mesh
    # depths and nodal attributes (after smoothing): from the nearest input node, the nest winning ties
    Po = fwd(out.xy)
    keys = [k for k in dict.fromkeys(list(insert.node_attrs) + list(base.node_attrs)) if not k.startswith("_")]
    if keys:
        di, ii = cKDTree(Pi).query(Po, workers=par.workers())
        kb = np.flatnonzero(used_b)
        db, ib = cKDTree(Pb[kb]).query(Po, workers=par.workers()) if len(kb) else (np.full(len(Po), np.inf), np.zeros(len(Po), int))
        from_nest = di <= db * (1 + 1e-9) + 1e-9
        for k in keys:
            a, b = base.node_attrs.get(k), insert.node_attrs.get(k)
            if a is not None and b is not None and np.ndim(a) == np.ndim(b) and (np.ndim(a) == 1 or a.shape[1] == b.shape[1]):
                v = np.where(from_nest[:, None] if np.ndim(a) > 1 else from_nest, b[ii], a[kb][ib])
            elif b is not None:
                v = b[ii]
            elif a is not None:
                v = a[kb][ib] if len(kb) else None
            else:
                v = None
            if v is not None:
                out.node_attrs[k] = np.asarray(v)
    # constraint segments of both meshes whose nodes are kept where they were
    out = out.with_constraints_from(base).with_constraints_from(insert)
    # quality where the meshes were stitched
    zone_el = np.flatnonzero(region_nodes[out.tri].any(axis=1)) if len(region_nodes) == out.n_nodes else np.zeros(0, int)
    Pq = fwd(out.xy)
    qz = np.abs(_quality(Pq, out.tri[zone_el])) if len(zone_el) else np.zeros(0)
    nb = len(out.boundaries)
    tail = f"; {nb} boundary strings carried over" if nb else ""
    info = {"removed": int(len(drop)), "added_nodes": int(len(gapP)), "zone": Z["how"], "lock_m": Z["lock"],
            "smoothed": int(moved), "zone_elements": int(len(zone_el)),
            "zone_min_quality": float(qz.min()) if len(qz) else None, "zone_mean_quality": float(qz.mean()) if len(qz) else None,
            "message": f"merged: {len(drop):,} parent elements replaced (zone {Z['how']}, lock {Z['lock']:,.0f} m); "
                       f"{out.n_nodes:,} nodes, {out.n_elems:,} elements"
                       + (f"; smallest quality in the zone {qz.min():.2f}" if len(qz) else "") + tail}
    return OpResult(out, "merge", len(drop), info)


def merge_all(parent: Mesh, nests, progress=None):
    """Merge nests into a parent in order, each on top of the result so far: nests is a list of (mesh, settings)
    with settings as merge's keywords.  Returns (mesh, list of per-step info)."""
    out, steps = parent, []
    for k, (m, opts) in enumerate(nests):
        r = merge(out, m, **{**MERGE_DEFAULTS, **(opts or {})})
        steps.append(r.info)
        out = r.mesh
        if progress:
            progress(k + 1, len(nests))
    return out, steps


# ----------------------------------------------------------------------------- Courant number limit
SMOOTHED = 3                                         # rings of nodes round a removed one that are smoothed
_TOUCHED = "_touched"


def along_coast(m, P, max_turn):
    """Boundary nodes that may be removed: two boundary neighbours, small turn, not fixed, not a weir or string end."""
    bn = m.boundary_nodes
    be = m.edges[m.edge_count == 1]
    deg = np.bincount(be.ravel(), minlength=m.n_nodes)
    nbr = np.full((m.n_nodes, 2), -1)
    fill = np.zeros(m.n_nodes, int)
    for a, b in be:
        for x, y in ((a, b), (b, a)):
            if fill[x] < 2:
                nbr[x, fill[x]] = y
            fill[x] += 1
    ok = bn & (deg == 2) & ~m.fixed
    idx = np.flatnonzero(ok)
    u = P[idx] - P[nbr[idx, 0]]
    w = P[nbr[idx, 1]] - P[idx]
    cosang = (u * w).sum(1) / np.maximum(np.hypot(*u.T) * np.hypot(*w.T), 1e-300)
    straight = cosang > np.cos(np.radians(max_turn))
    ok[idx[~straight]] = False
    for b in m.boundaries:
        if b.back is not None:
            ok[b.all_nodes()] = False
        elif len(b.nodes) and b.nodes[0] != b.nodes[-1]:
            ok[b.nodes[[0, -1]]] = False                  # ends of open and land strings stay
    return ok


def bound_courant(mesh: Mesh, dt: float, cr_max: float = 0.5, max_iter: int = 20, min_quality: float = 0.2,
                  coast: bool = True, max_turn: float = 25.0) -> OpResult:
    """Remove nodes on edges whose Courant number dt (sqrt(g h) + sqrt(g / h)) / L exceeds cr_max (as
    OceanMesh2D CheckTimestep).  An interior edge collapses to its midpoint (or onto its boundary or fixed
    end).  With coast=True an edge along the boundary may also collapse: one of its ends is removed where the
    boundary turns by less than max_turn degrees there, so the shoreline moves very little.  Every element
    stays valid and at least min_quality; boundary strings are carried over; the nodes within SMOOTHED rings
    of a removed one are smoothed, and nothing else moves."""
    from .operators import _Edit, _try_collapse, hill_climb_smooth, planar_op

    @planar_op
    def run(m: Mesh):
        total = coastal = 0
        m = m.with_positions(m.xy, {**m.node_attrs, _TOUCHED: np.zeros(m.n_nodes, np.int8)})
        for _ in range(max_iter):
            P, t = m.xy, m.tri
            dep = m.depth if m.depth is not None else np.ones(m.n_nodes)
            h = np.maximum(dep, 1.0)
            u = np.sqrt(9.81 * h) + np.sqrt(9.81 / h)
            e = m.edges
            L = np.hypot(*(P[e[:, 0]] - P[e[:, 1]]).T)
            cr = dt * 0.5 * (u[e[:, 0]] + u[e[:, 1]]) / np.maximum(L, 1e-9)
            bad = np.flatnonzero(cr > cr_max)
            if len(bad) == 0:
                break
            bad = bad[np.argsort(-cr[bad])]
            lock = m.locked_nodes()
            removable = along_coast(m, P, max_turn) if coast else np.zeros(m.n_nodes, bool)
            bnd = m.boundary_nodes
            ed = _Edit(m)
            adj = m.adjacency
            for k in bad:
                a, b = int(e[k, 0]), int(e[k, 1])
                if lock[a] and lock[b]:
                    # both locked: along the coast, remove an end where the shoreline is nearly straight
                    if not (coast and bnd[a] and bnd[b] and (removable[a] or removable[b])):
                        continue
                    if not removable[a]:
                        a, b = b, a
                    if _try_collapse(m, ed, a, b, P[b], adj, q_floor=min_quality):
                        total += 1
                        coastal += 1
                    continue
                if lock[a]:
                    a, b = b, a
                pos = P[b] if lock[b] else 0.5 * (P[a] + P[b])
                if _try_collapse(m, ed, a, b, pos, adj, q_floor=min_quality):
                    total += 1
            if ed.count == 0:
                break
            m.node_attrs[_TOUCHED][np.array(ed.moved, np.int64)] = 1
            m = ed.finish()
        near = m.node_attrs.pop(_TOUCHED) > 0
        if total:
            m = hill_climb_smooth(m, region=m.grow_nodes(near, SMOOTHED)).mesh
        return OpResult(m, "bound_courant", total, {"coastal": coastal})
    res = run(mesh)
    res.mesh = _keep_bc(res.mesh, [mesh])
    return res


def reproject(mesh, src, dst):
    """The mesh in another coordinate system: node positions converted through longitude/latitude, connectivity,
    depths, attributes and boundaries kept.  `src` and `dst` are crs.CRS objects (or anything CRS.parse reads);
    a geographic `dst` gives a geographic mesh."""
    from .crs import CRS
    from .mesh import Mesh
    src, dst = CRS.parse(src), CRS.parse(dst)
    if src is None or dst is None:
        raise ValueError("both the mesh's coordinate system and the target are needed")
    ll = src.to_lonlat(mesh.xy[:, 0], mesh.xy[:, 1])
    if not np.isfinite(ll).all():
        raise ValueError("some nodes fall outside the mesh's stated coordinate system; check it")
    xy = dst.from_lonlat(ll[:, 0], ll[:, 1])
    if not np.isfinite(xy).all():
        raise ValueError(f"some nodes cannot be shown in {dst.label} (for example beyond a pole or the antimeridian)")
    out = Mesh(np.ascontiguousarray(xy, float), mesh.tri.copy(), {k: v.copy() for k, v in mesh.node_attrs.items()},
               {k: v.copy() for k, v in mesh.elem_attrs.items()}, [b.copy() for b in mesh.boundaries],
               mesh.fixed.copy(), mesh.frozen.copy(), dst.kind == "geographic", None, mesh.title, mesh.constraints.copy())
    return out
