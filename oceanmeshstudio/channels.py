"""Channels one element wide: elements whose three nodes are all on the mesh's edge.

Water cannot flow through such an element the way it should: where its nodes are land there is no free node between the
banks.  Moving or flipping cannot mend that; it needs a node in the channel, or the channel has to go.

* refine: every flagged element becomes four of the same shape (its three sides get a node in the middle; elements beside it are
  split to match), so there is a node between the banks.  The banks stay where they are.  Sides of a weir are not split.
* delete: the elements go, with whatever small piece of mesh that cuts off.  Where two parts then touch in a single node, the
  smaller side gets a node of its own, drawn back a little, so the edge can be followed.

Which one (`advise`): channels that join a part of the mesh of more than `small` elements to the rest are refined; all others
(dead ends, a second way between waters that stay joined, links to small ponds) can be deleted.

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph

from .mesh import ORIGIN_ATTR, WORK_ATTR, Mesh

SMALL = 50                                    # elements: a piece this small may go with the channel that leads to it


def narrow_elements(mesh: Mesh):
    """The elements with all three nodes on the mesh's edge (the check's category 'bridge')."""
    nb = (mesh.neighbors < 0).sum(axis=1)
    return np.flatnonzero(mesh.boundary_nodes[mesh.tri].all(axis=1) & (nb <= 1) & ~mesh.frozen)


def side_pairs(tri):
    """Rows of tri that share a side, as pairs."""
    t = np.asarray(tri, np.int64)
    if not len(t):
        return np.zeros((0, 2), np.int64)
    he = np.concatenate([t[:, [1, 2]], t[:, [2, 0]], t[:, [0, 1]]])
    key = np.minimum(he[:, 0], he[:, 1]) * (he.max() + 1) + np.maximum(he[:, 0], he[:, 1])
    o = np.argsort(key, kind="stable")
    k = np.flatnonzero(key[o][1:] == key[o][:-1])
    return np.c_[o[k] % len(t), o[k + 1] % len(t)]


def label(n, pairs):
    """Connected parts of n things joined in pairs: (how many, the part of each)."""
    return csgraph.connected_components(sparse.coo_matrix((np.ones(len(pairs), np.int8), (pairs[:, 0], pairs[:, 1])), shape=(n, n)), directed=False)


def keepers(mesh: Mesh, E):
    """Of the elements E, those that may not be deleted: they hold a weir's side or a constraint edge."""
    held = [np.c_[s[:-1], s[1:]] for b in mesh.boundaries if b.back is not None for s in (b.nodes, b.back)]
    if len(mesh.constraints):
        held.append(mesh.constraints)
    if not held or not len(E):
        return np.zeros(len(E), bool)
    n = mesh.n_nodes
    key = lambda e: np.minimum(e[..., 0], e[..., 1]) * n + np.maximum(e[..., 0], e[..., 1])
    return np.isin(key(mesh.tri[E][:, [[1, 2], [2, 0], [0, 1]]]), key(np.concatenate(held))).any(axis=1)


def advise(E, tri, part, size, small=SMALL, keep=None):
    """What to do with the narrow elements E.

    tri: their nodes.  part: (len(E), 3) for each side, the part of the mesh beyond it once every element of E is gone (-1: another
    element of E, or nothing).  size: elements in each part.  keep: elements that may not be deleted.
    Returns (feature of each element: which channel it belongs to, refine: whether that channel should be kept, and the parts
    that go with the deleted ones)."""
    nf, feat = label(len(E), side_pairs(tri))
    np_ = len(size)
    r, k = np.nonzero(part >= 0)
    links = np.unique(np.c_[feat[r], part[r, k]], axis=0) if len(r) else np.zeros((0, 2), np.int64)
    refine = np.zeros(nf, bool)
    if keep is not None:
        refine[feat[keep]] = True
    if not np_:
        return feat, refine, np.zeros(0, np.int64)
    main = int(np.argmax(size))
    stay = np.zeros(np_, bool)
    stay[size > small] = True
    stay[main] = True
    # the ways from the main part to every other part worth keeping: shortest, then any other way between parts that stay
    N = np_ + nf
    g = sparse.coo_matrix((np.ones(2 * len(links)), (np.r_[links[:, 1], np_ + links[:, 0]], np.r_[np_ + links[:, 0], links[:, 1]])), shape=(N, N)).tocsr()
    _, pred = csgraph.breadth_first_order(g, main, directed=False, return_predecessors=True)
    for v in np.flatnonzero(stay):
        while v != main and pred[v] >= 0:
            v = int(pred[v])
            if v >= np_:
                refine[v - np_] = True
            else:
                stay[v] = True
    parts_of = [set() for _ in range(nf)]
    for f, p in links.tolist():
        if stay[p]:
            parts_of[f].add(p)
    refine |= np.array([len(s) > 1 for s in parts_of], bool) if nf else refine
    # small parts that only deleted channels lead to go with them (parts nothing here leads to are not our business)
    gone = np.setdiff1d(np.unique(links[~refine[links[:, 0]], 1]), np.r_[np.flatnonzero(stay), links[refine[links[:, 0]], 1]])
    return feat, refine, gone


# ----------------------------------------------------------------------------- refining
def _local_xy(mesh, about=None):
    if not mesh.geographic:
        return mesh.xy
    lat = float(np.mean(mesh.xy[:, 1] if about is None or not len(about) else mesh.xy[about, 1]))
    return mesh.xy * np.array([math.cos(math.radians(lat)), 1.0]) * 111194.93


def split(mesh: Mesh, E):
    """Each element of E in four, those beside them split to match.  Depths and attributes are halfway between the ends;
    boundary strings and constraint lines gain the nodes.  Returns (mesh, the changed elements, how many nodes were added)."""
    return split_sides(mesh, np.unique(mesh.elem_edge[E]))


def split_sides(mesh: Mesh, sides, at=None):
    """A node on each of some sides (rows of mesh.edges), and the elements on them split to match.  at: how far along the side, from its first node (0 to 1; default halfway).
    Sides of weirs and of frozen elements stay whole.  The new nodes come after the mesh's own, in the order of the sides.  Returns as split."""
    from .operators import _mid_text, _quality
    from .mesh import BoundaryString
    e, ee, count = mesh.edges, mesh.elem_edge, mesh.edge_count
    cut = np.zeros(len(e), bool)
    cut[sides] = True
    f = np.full(len(e), 0.5)
    if at is not None:
        f[sides] = at
    cut[ee[mesh.frozen].ravel()] = False
    cut &= count <= 2
    n = mesh.n_nodes
    key = lambda a, b: np.minimum(a, b).astype(np.int64) * n + np.maximum(a, b)
    ek = key(e[:, 0], e[:, 1])                                          # in order (Mesh._edge_data)
    for b in mesh.boundaries:
        if b.back is not None:
            for s in (b.nodes, b.back):
                cut[np.isin(ek, key(s[:-1], s[1:]))] = False
    S = np.flatnonzero(cut)
    if not len(S):
        return mesh, np.zeros(0, np.int64), 0
    mid = np.full(len(e), -1, np.int64)
    mid[S] = n + np.arange(len(S))
    a, b = e[S, 0].astype(np.int64), e[S, 1].astype(np.int64)
    f = f[S]
    share = lambda v: (1 - f.reshape((-1,) + (1,) * (v.ndim - 1))) * v[a] + f.reshape((-1,) + (1,) * (v.ndim - 1)) * v[b]
    xy = np.vstack([mesh.xy, 0.5 * (mesh.xy[a] + mesh.xy[b]) if at is None else share(mesh.xy)])
    attrs = {}
    for name, v in mesh.node_attrs.items():
        if name in (ORIGIN_ATTR, WORK_ATTR):
            new = np.full((len(S),) + v.shape[1:], -1 if name == ORIGIN_ATTR else 0, v.dtype)
        else:
            new = (0.5 * (v[a] + v[b]) if at is None else share(v)) if v.dtype.kind == "f" else v[a]
        attrs[name] = np.concatenate([v, new.astype(v.dtype)])
    M = mid[ee]                                                          # per element, the node on the side opposite each corner
    k = (M >= 0).sum(axis=1)
    hit = np.flatnonzero(k)
    P = _local_xy(Mesh(xy, np.zeros((0, 3), int), geographic=mesh.geographic), np.unique(mesh.tri[hit]))
    rows, src = [], []
    for i in hit.tolist():
        t, m = mesh.tri[i].tolist(), M[i].tolist()
        if k[i] == 3:
            new = [[t[0], m[2], m[1]], [m[2], t[1], m[0]], [m[1], m[0], t[2]], [m[0], m[1], m[2]]]
        elif k[i] == 1:
            j = [q for q in range(3) if m[q] >= 0][0]
            c, u, v = t[j], t[(j + 1) % 3], t[(j + 2) % 3]
            new = [[c, u, m[j]], [c, m[j], v]]
        else:
            j = [q for q in range(3) if m[q] < 0][0]                     # the whole side is opposite corner j
            c, u, v = t[j], t[(j + 1) % 3], t[(j + 2) % 3]
            mu, mv = m[(j + 2) % 3], m[(j + 1) % 3]                      # on c-u and on c-v
            one, two = [[mu, u, v], [mu, v, mv]], [[mu, u, mv], [u, v, mv]]
            new = [[c, mu, mv]] + max((one, two), key=lambda w: _quality(P, np.array(w)).min())
        rows += new
        src += [i] * len(new)
    keep = np.flatnonzero(k == 0)
    src = np.array(src, np.int64)
    part = dict(zip(mid[S].tolist(), f.tolist()))
    at = dict(zip(ek[S].tolist(), mid[S].tolist()))
    bnds = []
    for q in mesh.boundaries:
        s = q.nodes
        if q.back is None and len(s) > 1:
            got = np.array([at.get(int(x), -1) for x in key(s[:-1], s[1:])]) if np.isin(key(s[:-1], s[1:]), ek[S]).any() else np.zeros(0, int)
            shut = at.get(int(key(s[-1:], s[:1])[0]), -1) if q.kind == "land" and q.ibtype in (1, 11, 21) and len(s) > 2 and s[0] != s[-1] else -1
            if (got >= 0).any() or shut >= 0:                            # shut: an island whose last side is not written out
                nodes, ex = [int(s[0])], None if q.extra is None else [q.extra[0]]
                for j in range(len(s) - 1):
                    if len(got) and got[j] >= 0:
                        nodes.append(int(got[j]))
                        if ex is not None:
                            ex.append(_mid_text(q.extra[j], q.extra[j + 1], part[int(got[j])] if s[j] < s[j + 1] else 1 - part[int(got[j])]))
                    nodes.append(int(s[j + 1]))
                    if ex is not None:
                        ex.append(q.extra[j + 1])
                if shut >= 0:
                    nodes.append(shut)
                    if ex is not None:
                        ex.append(q.extra[-1])
                q = BoundaryString(q.kind, np.array(nodes, np.int64), q.ibtype, ex, None, q.flow, q.tag)
        bnds.append(q)
    cs = mesh.constraints
    if len(cs):
        m = np.array([at.get(int(x), -1) for x in key(cs[:, 0], cs[:, 1])])
        h = m >= 0
        cs = np.vstack([cs[~h], np.c_[cs[h, 0], m[h]], np.c_[m[h], cs[h, 1]]])
    out = Mesh(xy, np.vstack([mesh.tri[keep], np.array(rows, np.int64)]), attrs,
               {name: np.concatenate([v[keep], v[src]]) for name, v in mesh.elem_attrs.items()}, bnds, np.r_[mesh.fixed, np.zeros(len(S), bool)],
               np.r_[mesh.frozen[keep], np.zeros(len(src), bool)], mesh.geographic, mesh.projection, mesh.title, cs if len(cs) else None)
    return out, len(keep) + np.arange(len(src)), len(S)


# ----------------------------------------------------------------------------- deleting
def remove(mesh: Mesh, E):
    """Delete the elements E, what is then left hanging by one side, and touches in a single node.  Returns (mesh, info)."""
    from .operators import delete_elements
    was = np.bincount(mesh.boundary_edges.ravel(), minlength=mesh.n_nodes) > 2
    mesh = Mesh(mesh.xy, mesh.tri, {**mesh.node_attrs, "_was": was}, mesh.elem_attrs, mesh.boundaries, mesh.fixed, mesh.frozen,
                mesh.geographic, mesh.projection, mesh.title, mesh.constraints)
    near = np.zeros(mesh.n_elems, bool)
    near[mesh.ring_elements(np.unique(mesh.tri[E]), 1)] = True
    n0, shifted, extra = mesh.n_elems, 0, 0
    kill = np.asarray(E, np.int64)
    for _ in range(40):
        if len(kill):
            keep = np.ones(mesh.n_elems, bool)
            keep[kill] = False
            mesh, _, em, _ = delete_elements(mesh, kill)
            near = near[keep]
        nn = (mesh.neighbors >= 0).sum(axis=1)
        kill = np.flatnonzero((nn <= 1) & near & ~mesh.frozen)
        if len(kill):
            nb = mesh.neighbors[kill]
            near[nb[nb >= 0]] = True
            if len(kill) == mesh.n_elems:
                break
            continue
        c = np.bincount(mesh.boundary_edges.ravel(), minlength=mesh.n_nodes)
        pinched = np.flatnonzero((c > 2) & ~mesh.node_attrs["_was"].astype(bool))
        if not len(pinched):
            break
        for v in pinched.tolist():
            mesh, bad = _part_at(mesh, v)
            if bad is None:
                shifted += 1
            else:
                kill = np.union1d(kill, bad)
        if not len(kill):
            continue
    attrs = dict(mesh.node_attrs)
    attrs.pop("_was")
    out = Mesh(mesh.xy, mesh.tri, attrs, mesh.elem_attrs, mesh.boundaries, mesh.fixed, mesh.frozen, mesh.geographic, mesh.projection,
               mesh.title, mesh.constraints)
    return out, {"deleted": n0 - out.n_elems, "parted": shifted}


def _part_at(mesh, v):
    """Two parts that touch in node v: every part but the largest gets a node of its own, drawn back into it.  Returns (mesh,
    None), or (mesh, the smaller part's elements at v) when there is no room for that."""
    from .operators import _area2, _quality
    es = np.flatnonzero((mesh.tri == v).any(axis=1))
    k, lab = label(len(es), side_pairs(mesh.tri[es]))
    if k < 2:
        return mesh, None
    size = np.bincount(lab) + 1000 * np.array([mesh.frozen[es[lab == i]].any() for i in range(k)])
    P = _local_xy(mesh, np.unique(mesh.tri[es]))
    for i in range(k):
        if i == int(np.argmax(size)):
            continue
        f = es[lab == i]
        if mesh.frozen[f].any() or mesh.fixed[v]:
            return mesh, f[~mesh.frozen[f]]
        t = mesh.tri[f]
        ring = np.setdiff1d(t, [v])
        d = P[ring].mean(axis=0) - P[v]
        q0 = _quality(P, t).min()
        new = mesh.n_nodes
        T = np.where(t == v, new, t)
        for s in (0.35, 0.25, 0.15, 0.08):
            Q = np.vstack([P, P[v] + s * d])
            if (_area2(Q, T) > 0).all() and _quality(Q, T).min() >= min(0.3, 0.6 * q0):
                break
        else:
            return mesh, f
        xy = np.vstack([mesh.xy, mesh.xy[v] + s * (mesh.xy[ring].mean(axis=0) - mesh.xy[v])])
        tri = mesh.tri.copy()
        tri[f] = T
        attrs = {a: np.concatenate([w, w[[v]]]) for a, w in mesh.node_attrs.items()}
        for a, w in ((ORIGIN_ATTR, -1), (WORK_ATTR, 0)):
            if a in attrs:
                attrs[a][-1] = w
        mesh = Mesh(xy, tri, attrs, mesh.elem_attrs, mesh.boundaries, np.r_[mesh.fixed, False], mesh.frozen, mesh.geographic,
                    mesh.projection, mesh.title, mesh.constraints)
    return mesh, None


# ----------------------------------------------------------------------------- both
def mend(mesh: Mesh, refine=(), delete=(), thresholds=None):
    """Refine some narrow elements and delete others, then even out what was refined (flips and node moves that never leave
    more problems).  Boundary strings are right after refining; after deleting they have to be made again
    (boundary.transfer_boundaries).  Returns (mesh, info)."""
    from .pipeline import Objective, improve
    from .issues import Thresholds
    tag = np.zeros(mesh.n_elems, np.int8)
    tag[np.asarray(delete, np.int64)] = 1
    m = Mesh(mesh.xy, mesh.tri, dict(mesh.node_attrs), {**mesh.elem_attrs, "_go": tag}, mesh.boundaries, mesh.fixed, mesh.frozen,
             mesh.geographic, mesh.projection, mesh.title, mesh.constraints)
    info = {"refined": int(len(refine)), "deleted": 0, "parted": 0, "added": 0}
    if len(refine):
        info["side_before"] = _shortest(m, np.asarray(refine, np.int64))
        m, new, info["added"] = split(m, np.asarray(refine, np.int64))
        m.elem_attrs["_new"] = np.isin(np.arange(m.n_elems), new)
    go = np.flatnonzero(m.elem_attrs["_go"])
    if len(go):
        m, r = remove(m, go)
        info.update(r)
    if len(refine):
        th = thresholds or Thresholds()
        ob = Objective(th)
        ob.weights["bridge"] = 100.0                                    # evening out may not bring a narrow element back
        near = m.elem_attrs["_new"].astype(bool) & ~m.frozen
        around = m.ring_elements(np.unique(m.tri[near]), 2) if near.any() else np.zeros(0, np.int64)
        mask = np.zeros(m.n_elems, bool)
        mask[around] = True
        mask &= ~m.frozen
        if mask.any():
            m = improve(m, ("flip_quality", "flip_valence", "hill_climb_smooth", "area_change_smooth"), elements=mask, rings=0, thresholds=th,
                        objective=ob, max_rounds=3, final_check=False).mesh
        info["side"] = _shortest(m, np.flatnonzero(m.elem_attrs["_new"])) if m.elem_attrs["_new"].any() else info["side_before"]
    ea = {k: v for k, v in m.elem_attrs.items() if k not in ("_go", "_new")}
    return Mesh(m.xy, m.tri, m.node_attrs, ea, m.boundaries, m.fixed, m.frozen, m.geographic, m.projection, m.title, m.constraints), info


def _shortest(mesh, E):
    """The shortest side of some elements, in metres (mesh units when it has none)."""
    P = _local_xy(mesh, np.unique(mesh.tri[E]))[mesh.tri[E]]
    return float(np.hypot(*np.moveaxis(P - np.roll(P, 1, axis=1), -1, 0)).min())


def words(info, left=0, gone=0):
    """What was done, in a sentence."""
    out = []
    if info["refined"]:
        out.append(f"refined {info['refined']:,} element{'s' if info['refined'] != 1 else ''} spanning a channel ({info['added']:,} new nodes; shortest side there {info['side']:,.0f} m, was {info['side_before']:,.0f} m)")
    if info["deleted"]:
        out.append(f"deleted {info['deleted']:,} element{'s' if info['deleted'] != 1 else ''}" + (f", {gone:,} of them in small cut-off pieces" if gone else ""))
    if left:
        out.append(f"left {left:,} alone")
    return "; ".join(out) or "nothing changed"


def fix_mesh(mesh: Mesh, method="auto", small=SMALL, thresholds=None):
    """Mend every channel one element wide.  method: 'auto' (see advise), 'refine' or 'delete' (channels that join a large part
    are then left).  Returns (mesh, info)."""
    from .boundary import transfer_boundaries
    E = narrow_elements(mesh)
    if not len(E):
        return mesh, {"message": "There are no channels one element wide.", "refined": 0, "deleted": 0}
    rest = np.ones(mesh.n_elems, bool)
    rest[E] = False
    idx = np.flatnonzero(rest)
    n, lab = label(len(idx), side_pairs(mesh.tri[idx])) if len(idx) else (0, np.zeros(0, int))
    part = np.full(mesh.n_elems, -1, np.int64)
    part[idx] = lab
    nb = mesh.neighbors[E]
    P = np.where(nb >= 0, part[np.maximum(nb, 0)], -1)
    R, D, gone, left = choose(mesh, E, P, np.bincount(lab, minlength=n), method, small)
    more = idx[np.isin(lab, gone)]
    new, info = mend(mesh, R, np.r_[D, more], thresholds)
    if len(D) and mesh.boundaries:
        new, _ = transfer_boundaries(new, [mesh], use_depth=False)
    return new, {**info, "left": left, "message": words(info, left, len(more))}


def choose(mesh, E, part, size, method, small):
    """(elements to refine, to delete, parts to delete, how many are left alone)."""
    if method == "refine":
        return E, E[:0], np.zeros(0, np.int64), 0
    feat, keep, gone = advise(E, mesh.tri[E], part, size, small, keepers(mesh, E))
    k = keep[feat]
    return (E[k] if method == "auto" else E[:0]), E[~k], gone, 0 if method == "auto" else int(k.sum())
