"""Patches: work on part of a large mesh and put the result back.

A patch is the selected elements (the core) plus a halo of frozen elements around them.  The halo keeps the
patch's outer edge fixed: halo elements are never changed and their nodes never move, so the improved patch
fits back into the mesh exactly.  Patches are worked on in planar coordinates and returned to the mesh's own
coordinates on reinsertion; nodes that did not move keep their exact original coordinates.

Author: Keith Roberts.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph

from .mesh import INTERFACE_ATTR, ORIGIN_ATTR, Mesh


def points_in_polygon(pts, poly):
    """Even-odd test of points (k, 2) against one polygon (p, 2) (closed or open ring)."""
    pts = np.asarray(pts, float)
    poly = np.asarray(poly, float)
    if np.allclose(poly[0], poly[-1]):
        poly = poly[:-1]
    x, y = pts[:, 0], pts[:, 1]
    inside = np.zeros(len(pts), bool)
    lo, hi = poly.min(0), poly.max(0)
    cand = np.flatnonzero((x >= lo[0]) & (x <= hi[0]) & (y >= lo[1]) & (y <= hi[1]))
    xc, yc = x[cand], y[cand]
    ins = np.zeros(len(cand), bool)
    j = len(poly) - 1
    for i in range(len(poly)):
        xi, yi = poly[i]; xj, yj = poly[j]
        crosses = (yi > yc) != (yj > yc)
        xint = (xj - xi) * (yc - yi) / ((yj - yi) if yj != yi else 1e-300) + xi
        ins ^= crosses & (xc < xint)
        j = i
    inside[cand] = ins
    return inside


def select_elements(mesh: Mesh, polygon=None, bbox=None, elements=None, nodes=None, rings=0):
    """Element mask from a polygon or box (element centroid inside, in the mesh's own coordinates), explicit
    element or node indices, grown by `rings` rings of nodes."""
    mask = np.zeros(mesh.n_elems, bool)

    def candidates(x0, y0, x1, y1):
        """Elements with a node inside the box (cheap prefilter on node coordinates)."""
        x, y = mesh.xy[:, 0], mesh.xy[:, 1]
        nodes = np.flatnonzero((x >= x0) & (x <= x1) & (y >= y0) & (y <= y1))
        return mesh.ring_elements(nodes, 1) if len(nodes) else np.zeros(0, np.int64)
    if polygon is not None and mesh.geographic and mesh.crosses:         # the same place has two longitudes
        poly = np.asarray(polygon, float)
        lo, hi = poly.min(0), poly.max(0)
        c = mesh.centroids()
        for turn in (-360.0, 0.0, 360.0):
            s = np.flatnonzero((c[:, 0] + turn >= lo[0]) & (c[:, 0] + turn <= hi[0]) & (c[:, 1] >= lo[1]) & (c[:, 1] <= hi[1]))
            if len(s):
                mask[s[points_in_polygon(c[s] + [turn, 0.0], poly)]] = True
    elif polygon is not None:
        poly = np.asarray(polygon, float)
        lo, hi = poly.min(0), poly.max(0)
        cand = candidates(lo[0], lo[1], hi[0], hi[1])
        if len(cand):
            mask[cand[points_in_polygon(mesh.corners(cand).mean(axis=1), poly)]] = True
        if not mask.any():                  # polygon smaller than the elements around it: full test
            mask |= points_in_polygon(mesh.centroids(), poly)
    if bbox is not None:
        x0, y0, x1, y1 = bbox
        cand = candidates(x0, y0, x1, y1)
        if len(cand):
            c = mesh.corners(cand).mean(axis=1)
            mask[cand[(c[:, 0] >= x0) & (c[:, 0] <= x1) & (c[:, 1] >= y0) & (c[:, 1] <= y1)]] = True
    if elements is not None:
        e = np.asarray(elements)
        mask[e if e.dtype != bool else np.flatnonzero(e)] = True
    if nodes is not None:
        nm = np.zeros(mesh.n_nodes, bool)
        nm[np.asarray(nodes)] = True
        mask |= mesh.elems_of_nodes(nm)
    if rings > 0 and mask.any():           # grow locally through the node-to-element index
        grown = mesh.ring_elements(np.unique(mesh.tri[mask].ravel()), rings)
        mask[grown] = True
    return mask


@dataclass
class Patch:
    sub: Mesh                 # planar working mesh: core + frozen halo
    source: Mesh              # the extracted submesh in the original coordinates (for mapping back)
    elem_index: np.ndarray    # global indices of the extracted elements (core and halo)
    node_index: np.ndarray    # global index of every node of `source`

    @property
    def n_core(self):
        return int((~self.sub.frozen).sum())


def _gather(ptr, idx, items):
    """Concatenate idx[ptr[i]:ptr[i+1]] for every i in items (vectorized)."""
    starts, lens = ptr[items], ptr[items + 1] - ptr[items]
    total = int(lens.sum())
    if total == 0:
        return np.zeros(0, np.int64)
    off = np.repeat(starts - np.r_[0, np.cumsum(lens)[:-1]], lens)
    return idx[np.arange(total) + off]


def extract_patch(mesh: Mesh, core, halo: int = 1) -> Patch:
    """Patch of the core elements (boolean mask or indices) plus `halo` rings of frozen elements.  Only the
    neighbourhood of the core is touched, so extracting many small patches from a huge mesh is cheap."""
    core = np.asarray(core)
    core_idx = np.flatnonzero(core) if core.dtype == bool else np.unique(core.astype(np.int64))
    ptr, el = mesh.node_elems
    eidx = core_idx
    for _ in range(max(halo, 0)):
        nodes = np.unique(mesh.tri[eidx].ravel())
        eidx = np.unique(np.r_[eidx, _gather(ptr, el, nodes)])
    # elements enclosed by the patch (all three nodes in it) join the halo, so no false holes appear
    for _ in range(3):
        nodes = np.unique(mesh.tri[eidx].ravel())
        cand = np.setdiff1d(_gather(ptr, el, nodes), eidx)
        if len(cand) == 0:
            break
        inside = np.isin(mesh.tri[cand], nodes).all(axis=1)
        if not inside.any():
            break
        eidx = np.union1d(eidx, cand[inside])
    is_core = np.isin(eidx, core_idx, assume_unique=True)
    nidx = np.unique(mesh.tri[eidx].ravel())
    # interface nodes: nodes that also belong to elements outside the patch
    inc_all = ptr[nidx + 1] - ptr[nidx]
    ren0 = np.full(mesh.n_nodes, -1, np.int64); ren0[nidx] = np.arange(len(nidx))
    inc_in = np.bincount(ren0[mesh.tri[eidx].ravel()], minlength=len(nidx))
    interface = inc_in < inc_all
    ren = np.full(mesh.n_nodes, -1, np.int64)
    ren[nidx] = np.arange(len(nidx))
    attrs = {k: v[nidx] for k, v in mesh.node_attrs.items()}
    attrs[INTERFACE_ATTR] = interface
    source = Mesh(mesh.xy[nidx], ren[mesh.tri[eidx]], attrs,
                  {k: v[eidx] for k, v in mesh.elem_attrs.items()}, _sub_boundaries(mesh, ren),
                  mesh.fixed[nidx], ~is_core, mesh.geographic, None, mesh.title,
                  ren[mesh.constraints][(ren[mesh.constraints] >= 0).all(axis=1)] if len(mesh.constraints) else None)
    return Patch(source.planar(), source, eidx, nidx)


def _sub_boundaries(mesh: Mesh, ren):
    """Boundary strings restricted to a patch (only used to lock their nodes and edges inside the patch)."""
    out = []
    for b in mesh.boundaries:
        nb = b.copy()
        nn = ren[b.nodes]
        keep = nn >= 0
        if b.back is not None:
            bb = ren[b.back]
            keep &= bb >= 0
            nb.back = bb[keep]
        nb.nodes = nn[keep]
        nb.extra = None
        if len(nb.nodes):
            out.append(nb)
    return out


def reinsert(mesh: Mesh, patches, results, return_maps=False):
    """Put improved patches back.  patches and results are parallel lists; each result is a planar mesh
    derived from patch.sub.  Patches must not share elements.  With return_maps=True also returns
    node_map and elem_map (old index -> new index, -1 where the node or element was replaced); the new
    patch elements are the elements no old element maps to."""
    n0 = mesh.n_nodes
    xy = mesh.xy.copy()
    attrs = {k: v.copy() for k, v in mesh.node_attrs.items()}
    dead = np.zeros(mesh.n_elems, bool)
    new_xy, new_attrs, new_tri, new_eattr = [], {k: [] for k in attrs}, [], {k: [] for k in mesh.elem_attrs}
    n_next = n0
    for patch, res in zip(patches, results):
        nat = res.native(patch.source)
        origin = res.node_attrs.get(ORIGIN_ATTR, np.full(res.n_nodes, -1))
        g = np.full(res.n_nodes, -1, np.int64)
        has = origin >= 0
        g[has] = patch.node_index[origin[has]]
        # existing nodes: new position and attributes
        xy[g[has]] = nat.xy[has]
        for k in attrs:
            if k in nat.node_attrs:
                attrs[k][g[has]] = nat.node_attrs[k][has]
        # new nodes
        k_new = np.flatnonzero(~has)
        g[k_new] = n_next + np.arange(len(k_new))
        n_next += len(k_new)
        new_xy.append(nat.xy[k_new])
        for k in attrs:
            new_attrs[k].append(nat.node_attrs[k][k_new] if k in nat.node_attrs else np.zeros((len(k_new),) + attrs[k].shape[1:], attrs[k].dtype))
        dead[patch.elem_index] = True
        new_tri.append(g[res.tri])
        for k in new_eattr:
            new_eattr[k].append(res.elem_attrs[k] if k in res.elem_attrs else np.zeros(res.n_elems, mesh.elem_attrs[k].dtype))
    keep = np.flatnonzero(~dead)
    xy = np.vstack([xy] + new_xy)
    node_attrs = {k: np.concatenate([attrs[k]] + new_attrs[k]) for k in attrs}
    tri = np.vstack([mesh.tri[keep]] + new_tri)
    elem_attrs = {k: np.concatenate([mesh.elem_attrs[k][keep]] + new_eattr[k]) for k in mesh.elem_attrs}
    fixed = np.r_[mesh.fixed, np.zeros(n_next - n0, bool)]
    out = Mesh(xy, tri, node_attrs, elem_attrs, [b.copy() for b in mesh.boundaries], fixed, None,
               mesh.geographic, None, mesh.title, mesh.constraints)
    if not return_maps:
        return out.compact()
    used = out.used_nodes
    node_new = np.where(used, np.cumsum(used) - 1, -1)
    node_map = node_new[:n0]
    elem_map = np.full(mesh.n_elems, -1, np.int64)
    elem_map[keep] = np.arange(len(keep))
    return out.compact(), node_map, elem_map


def clusters(mesh: Mesh, element_mask, max_elems=50000):
    """Group selected elements into patches: edge-connected groups, packed along a Morton curve into batches
    of at most max_elems elements (a single larger group stays whole).  Returns a list of element index arrays."""
    em = np.asarray(element_mask)
    sel = np.flatnonzero(em) if em.dtype == bool else np.unique(em.astype(np.int64))
    if len(sel) == 0:
        return []
    # edge adjacency among the selected elements only (no whole-mesh topology needed)
    t = mesh.tri[sel]
    he = np.concatenate([t[:, [1, 2]], t[:, [2, 0]], t[:, [0, 1]]])
    key = np.minimum(he[:, 0], he[:, 1]).astype(np.int64) * mesh.n_nodes + np.maximum(he[:, 0], he[:, 1])
    owner = np.tile(np.arange(len(sel)), 3)
    order = np.argsort(key, kind="stable")
    ks = key[order]
    same = np.flatnonzero(ks[:-1] == ks[1:])
    a, b = owner[order[same]], owner[order[same + 1]]
    g = sparse.coo_matrix((np.ones(len(a), np.float32), (a, b)), shape=(len(sel), len(sel)))
    nc, lab = csgraph.connected_components(g, directed=False)
    size = np.bincount(lab, minlength=nc)
    cen = mesh.xy[mesh.tri[sel]].mean(axis=1)
    cc = np.c_[np.bincount(lab, cen[:, 0], nc), np.bincount(lab, cen[:, 1], nc)] / size[:, None]
    lo, hi = cc.min(0), cc.max(0)
    q = ((cc - lo) / np.maximum(hi - lo, 1e-300) * 65535).astype(np.uint64)

    def spread(v):
        v = v & np.uint64(0xFFFF)
        v = (v | (v << np.uint64(8))) & np.uint64(0x00FF00FF)
        v = (v | (v << np.uint64(4))) & np.uint64(0x0F0F0F0F)
        v = (v | (v << np.uint64(2))) & np.uint64(0x33333333)
        v = (v | (v << np.uint64(1))) & np.uint64(0x55555555)
        return v
    order = np.argsort(spread(q[:, 0]) | (spread(q[:, 1]) << np.uint64(1)))
    batch = np.zeros(nc, np.int64)
    b, acc = 0, 0
    for c in order:
        if acc and acc + size[c] > max_elems:
            b += 1; acc = 0
        batch[c] = b; acc += size[c]
    eb = batch[lab]
    srt = np.argsort(eb, kind="stable")
    bounds = np.r_[0, np.cumsum(np.bincount(eb, minlength=b + 1))]
    return [sel[srt[bounds[k]:bounds[k + 1]]] for k in range(b + 1)]
