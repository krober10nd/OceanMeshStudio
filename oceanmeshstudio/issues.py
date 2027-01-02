"""Detection of the common problems of coastal finite element meshes.

`find_issues(mesh, thresholds)` returns an `IssueReport`: one `Issue` per category with the offending elements,
nodes or edges, the measured value and a severity ('error' for problems that stop or corrupt a model run,
'warning' for problems that degrade accuracy or stability).  Every check is vectorized; a mesh of several
million nodes is checked in seconds.

Categories follow OceanMesh2D's msh.clean checks and the SMS mesh quality display:

  error    inverted         element with zero or negative area (overlapping or degenerate)
  error    nonmanifold_edge edge shared by more than two elements
  error    pinched_boundary boundary node on more than two boundary edges (boundary is not traversable)
  error    dangling         element with at most one edge neighbour (carries no flow)
  error    one_element_hole empty triangular hole bounded by three boundary edges
  error    duplicate_node   two nodes at the same place
  error    duplicate_elem   two elements on the same three nodes
  warning  bridge           element whose three nodes are all on the boundary (channel one element wide)
  warning  tiny_island      interior boundary loop (island or hole) with few nodes
  warning  disconnected     group of elements not connected to the main mesh
  warning  low_quality      element quality below a limit
  warning  small_angle      smallest angle below a limit
  warning  large_angle      largest angle above a limit
  warning  area_change      area change with an edge neighbour above a limit (SMS default 50%)
  warning  high_valence     interior node with too many neighbours (OceanMesh2D 'con')
  warning  low_valence      interior node with three or four neighbours
  warning  courant          Courant number above a limit for a given time step (needs depth)
  warning  too_coarse       Courant number below a limit, for models such as SCHISM (needs depth); instead of the one above
  warning  steep_slope      depth gradient above a limit (needs depth)
  warning  unused_node      node no element uses

Author: Keith Roberts.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph

from . import parallel as par
from . import quality as Q
from .cancel import unbroken as _unbroken
from .mesh import Mesh


@dataclass
class Thresholds:
    min_quality: float = 0.3
    min_angle: float = 20.0          # degrees
    max_angle: float = 130.0         # degrees
    max_area_change: float = 0.5
    max_valence: int = 8             # interior nodes above this are flagged (OceanMesh2D default con = 9)
    min_valence: int = 4             # interior nodes at or below this are flagged
    tiny_island_nodes: int = 6       # interior boundary loops with at most this many nodes
    disconnected_max_elems: int = 0  # 0: flag every group but the largest
    dt: float | None = None          # time step (seconds) for the Courant check; None skips it
    max_courant: float = 0.5
    velocity: float | str = "om2d"
    model: str = "adcirc"            # 'schism': a model that needs a Courant number above min_courant instead of below max_courant (coarse.py)
    min_courant: float = 0.4
    max_slope: float | None = None   # depth gradient limit; None skips it
    duplicate_tol: float = 1e-3      # metres (or mesh units) for coincident nodes
    checks: tuple | None = None      # restrict to these categories


@dataclass
class Issue:
    category: str
    severity: str
    kind: str                         # 'element', 'node', 'edge' or 'group'
    index: np.ndarray                 # element, node or edge indices (group: one representative element each)
    value: np.ndarray                 # measured value per entry
    label: str
    members: list | None = None       # group issues: element indices of each group
    aux: np.ndarray | None = None     # area_change: the offending neighbour; large_angle: the vertex (0-2)

    @property
    def count(self):
        return int(len(self.index))


CATEGORY_INFO = {
    "inverted": ("error", "Inverted or zero-area element"),
    "nonmanifold_edge": ("error", "Edge shared by more than two elements"),
    "pinched_boundary": ("error", "Boundary node on more than two boundary edges"),
    "dangling": ("error", "Element with at most one neighbour"),
    "one_element_hole": ("error", "Empty one-element hole"),
    "duplicate_node": ("error", "Coincident nodes"),
    "duplicate_elem": ("error", "Duplicate element"),
    "bridge": ("warning", "Element with all three nodes on the boundary"),
    "tiny_island": ("warning", "Island or hole with few nodes"),
    "disconnected": ("warning", "Element group not connected to the main mesh"),
    "low_quality": ("warning", "Low element quality"),
    "small_angle": ("warning", "Small angle"),
    "large_angle": ("warning", "Large angle"),
    "area_change": ("warning", "Large area change with a neighbour"),
    "high_valence": ("warning", "High node valence"),
    "low_valence": ("warning", "Low node valence"),
    "courant": ("warning", "Courant number above the limit"),
    "too_coarse": ("warning", "Too coarse for the time step"),
    "steep_slope": ("warning", "Steep depth gradient"),
    "unused_node": ("warning", "Node not used by any element"),
}


@dataclass
class IssueReport:
    issues: dict = field(default_factory=dict)
    thresholds: Thresholds = field(default_factory=Thresholds)

    def counts(self):
        return {k: v.count for k, v in self.issues.items()}

    def total(self, severity=None):
        return sum(v.count for v in self.issues.values() if severity is None or v.severity == severity)

    def __repr__(self):
        rows = [f"  {v.severity:7s} {k:18s} {v.count:>9,}  {v.label}" for k, v in self.issues.items() if v.count]
        return "IssueReport(\n" + ("\n".join(rows) if rows else "  no issues") + "\n)"

    def element_mask(self, mesh: Mesh, categories=None):
        """Elements touched by any issue (node issues mark their elements)."""
        mask = np.zeros(mesh.n_elems, bool)
        for k, iss in self.issues.items():
            if categories is not None and k not in categories or iss.count == 0:
                continue
            if iss.kind in ("element",):
                mask[iss.index] = True
            elif iss.kind == "group":
                for g in iss.members:
                    mask[g] = True
            elif iss.kind == "node":
                nm = np.zeros(mesh.n_nodes, bool); nm[iss.index] = True
                mask |= mesh.elems_of_nodes(nm)
            elif iss.kind == "edge":
                ee = mesh.edge_elems[iss.index].ravel()
                mask[ee[ee >= 0]] = True
        return mask

    def node_mask(self, mesh: Mesh, categories=None):
        nm = np.zeros(mesh.n_nodes, bool)
        nm[mesh.tri[self.element_mask(mesh, categories)].ravel()] = True
        for k, iss in self.issues.items():
            if (categories is None or k in categories) and iss.kind == "node":
                nm[iss.index] = True
        return nm

    def locations(self, mesh: Mesh, category, P=None):
        """Marker positions for one category, in the coordinates P (default: the mesh's own).  Area-change
        markers sit on the edge shared with the offending neighbour, large-angle markers on the edge opposite
        the large angle, other element issues at the element centre, node issues on the node."""
        P = mesh.xy if P is None else P
        iss = self.issues[category]
        if iss.kind == "node":
            return P[iss.index]
        if iss.kind == "edge":
            return P[mesh.edges[iss.index]].mean(axis=1)
        t = mesh.tri[iss.index]
        out = P[t].mean(axis=1)
        if category == "area_change" and iss.aux is not None and len(t):
            nb = iss.aux
            ok = nb >= 0
            tn = mesh.tri[np.maximum(nb, 0)]
            shared = (t[:, :, None] == tn[:, None, :]).any(axis=2)           # which vertices of t are in the neighbour
            two = ok & (shared.sum(axis=1) == 2)
            w = shared[two].astype(float) / 2.0
            out[two] = (P[t[two]] * w[:, :, None]).sum(axis=1)
        elif category == "large_angle" and iss.aux is not None and len(t):
            k = iss.aux
            r = np.arange(len(t))
            out = 0.5 * (P[t[r, (k + 1) % 3]] + P[t[r, (k + 2) % 3]])
        elif category == "one_element_hole" and getattr(iss, "loops", None):
            out = np.array([P[l].mean(axis=0) for l in iss.loops]) if len(iss.loops) == len(t) else out
        return out

    def to_records(self, mesh: Mesh, limit_per_category=None):
        out = []
        for k, iss in self.issues.items():
            if iss.count == 0:
                continue
            xy = self.locations(mesh, k)
            n = iss.count if limit_per_category is None else min(iss.count, limit_per_category)
            for i in range(n):
                out.append({"category": k, "severity": iss.severity, "kind": iss.kind, "index": int(iss.index[i]),
                            "value": float(iss.value[i]), "x": float(xy[i, 0]), "y": float(xy[i, 1])})
        return out


def _add(rep, cat, kind, index, value, members=None, aux=None):
    sev, label = CATEGORY_INFO[cat]
    index = np.asarray(index, np.int64)
    rep.issues[cat] = Issue(cat, sev, kind, index, np.asarray(value, float), label, members,
                            None if aux is None else np.asarray(aux, np.int64))


def boundary_loops(mesh: Mesh):
    """Label every boundary edge with its loop and return (loop label per boundary half-edge, half-edges,
    loop node counts, loop signed areas).  A negative area is an interior loop (island or hole)."""
    t, side, count = mesh.tri, mesh.elem_edge, mesh.edge_count

    def edge(k):                                                 # the half-edges opposite vertex k that have no other element
        i = par.pick(lambda s: s.start + np.flatnonzero(count.take(side[s, k]) == 1), len(t))
        return t[i][:, [(k + 1) % 3, (k + 2) % 3]]
    bh = np.concatenate([edge(2), edge(0), edge(1)])
    if len(bh) == 0:
        return np.zeros(0, int), bh, np.zeros(0), np.zeros(0)
    n = mesh.n_nodes
    g = sparse.coo_matrix((np.ones(len(bh)), (bh[:, 0], bh[:, 1])), shape=(n, n))
    _, lab = csgraph.connected_components(g, directed=True, connection="weak")
    hl = lab[bh[:, 0]]
    uniq, hl = np.unique(hl, return_inverse=True)
    P = mesh.P()
    cross = P[bh[:, 0], 0] * P[bh[:, 1], 1] - P[bh[:, 1], 0] * P[bh[:, 0], 1]
    area = 0.5 * np.bincount(hl, weights=cross, minlength=len(uniq))
    nodes = np.bincount(hl, minlength=len(uniq))          # edges = nodes for a simple loop
    return hl, bh, nodes, area


@_unbroken
def find_issues(mesh: Mesh, thresholds: Thresholds | None = None, **overrides) -> IssueReport:
    th = Thresholds(**{**asdict(thresholds or Thresholds()), **overrides})
    rep = IssueReport(thresholds=th)
    want = (lambda c: True) if th.checks is None else (lambda c: c in th.checks)
    m, n = mesh.n_elems, mesh.n_nodes
    if m == 0:
        return rep
    A = Q.signed_area(mesh)
    nbr = mesh.neighbors
    bnode = mesh.boundary_nodes
    val = mesh.valence
    kept = {}

    def joined():
        """How many neighbours each element has."""
        if not kept:
            kept[0] = par.rows(lambda s: (nbr[s] >= 0).sum(axis=1), m)
        return kept[0]

    if want("inverted"):
        idx = np.flatnonzero(A <= 0)
        _add(rep, "inverted", "element", idx, A[idx])
    if want("nonmanifold_edge"):
        idx = np.flatnonzero(mesh.edge_count > 2)
        _add(rep, "nonmanifold_edge", "edge", idx, mesh.edge_count[idx])
    if want("pinched_boundary"):
        cnt = np.bincount(mesh.boundary_edges.ravel(), minlength=n)
        idx = np.flatnonzero(cnt > 2)
        _add(rep, "pinched_boundary", "node", idx, cnt[idx])
    if want("dangling"):
        nn = joined()
        idx = np.flatnonzero(nn <= 1)
        _add(rep, "dangling", "element", idx, nn[idx])
    if want("bridge"):
        idx = par.pick(lambda s: s.start + np.flatnonzero(joined()[s] >= 2), m)
        idx = idx[par.rows(lambda s: bnode.take(mesh.tri[idx[s]]).all(axis=1), len(idx))] if len(idx) else idx
        _add(rep, "bridge", "element", idx, 3 - joined()[idx])

    if want("one_element_hole") or want("tiny_island"):
        hl, bh, nodes, area = boundary_loops(mesh)
        interior = area < 0
        holes3 = np.flatnonzero(interior & (nodes == 3))
        small = np.flatnonzero(interior & (nodes > 3) & (nodes <= th.tiny_island_nodes))
        # one representative boundary node per loop (shown as a node issue)
        first = np.full(len(nodes), -1, np.int64)
        first[hl[::-1]] = bh[::-1, 0]
        if want("one_element_hole"):
            _add(rep, "one_element_hole", "node", first[holes3], np.abs(area[holes3]))
            rep.issues["one_element_hole"].loops = [bh[hl == h, 0] for h in holes3]
        if want("tiny_island"):
            _add(rep, "tiny_island", "node", first[small], nodes[small])

    if want("disconnected"):
        cols = nbr.ravel()
        ok = cols >= 0
        ends = np.zeros(m + 1, np.int64)
        np.cumsum(joined(), out=ends[1:])
        cols = cols[ok]
        g = sparse.csr_matrix((np.ones(len(cols)), cols, ends), shape=(m, m))
        ncomp, lab = csgraph.connected_components(g, directed=False)
        if ncomp > 1:
            size = np.bincount(lab)
            main = np.argmax(size)
            comps = [c for c in range(ncomp) if c != main and (th.disconnected_max_elems <= 0 or size[c] <= th.disconnected_max_elems)]
            order = np.argsort(lab, kind="stable")
            starts = np.r_[0, np.cumsum(size)]
            members = [order[starts[c]:starts[c + 1]] for c in comps]
            _add(rep, "disconnected", "group", [g_[0] for g_ in members], [len(g_) for g_ in members], members)
        else:
            _add(rep, "disconnected", "group", [], [], [])

    if want("low_quality") or want("small_angle") or want("large_angle"):
        q = Q.element_quality(mesh)
        good = A > 0
        if want("small_angle") or want("large_angle"):
            ang = Q.element_angles(mesh)
            least, most = par.rows(lambda s: (ang[s].min(axis=1), ang[s].max(axis=1)), m)
        if want("low_quality"):
            idx = np.flatnonzero(good & (q < th.min_quality))
            _add(rep, "low_quality", "element", idx, q[idx])
        if want("small_angle"):
            a = least
            idx = np.flatnonzero(good & (a < th.min_angle))
            _add(rep, "small_angle", "element", idx, a[idx])
        if want("large_angle"):
            a = most
            idx = np.flatnonzero(good & (a > th.max_angle))
            _add(rep, "large_angle", "element", idx, a[idx], aux=ang[idx].argmax(axis=1))
    if want("area_change"):
        Cp = Q.pair_area_change(mesh, np.abs(A))
        idx = par.pick(lambda s: s.start + np.flatnonzero((Cp[s] > th.max_area_change).any(axis=1)), m)
        k = Cp[idx].argmax(axis=1)
        _add(rep, "area_change", "element", idx, Cp[idx, k], aux=nbr[idx, k])
    if want("high_valence"):
        idx = np.flatnonzero(~bnode & (val > th.max_valence))
        _add(rep, "high_valence", "node", idx, val[idx])
    if want("low_valence"):
        idx = np.flatnonzero(~bnode & mesh.used_nodes & (val <= th.min_valence))
        _add(rep, "low_valence", "node", idx, val[idx])
    if want("too_coarse") and th.dt and mesh.depth is not None and th.model == "schism":
        c = Q.smallest_courant(mesh, th.dt, th.velocity)
        idx = np.flatnonzero(c < th.min_courant * (1 - 1e-9))
        _add(rep, "too_coarse", "element", idx, c[idx])
    if want("courant") and th.dt and mesh.depth is not None and th.model != "schism":
        cfl = Q.courant_number(mesh, th.dt, th.velocity)
        idx = np.flatnonzero(mesh.used_nodes & (cfl > th.max_courant))
        _add(rep, "courant", "node", idx, cfl[idx])
    if want("steep_slope") and th.max_slope and mesh.depth is not None:
        s = Q.depth_slope(mesh)
        idx = np.flatnonzero(s > th.max_slope)
        _add(rep, "steep_slope", "element", idx, s[idx])
    if want("duplicate_node") and n > 1:
        from scipy.spatial import cKDTree
        P, tol = mesh.P(), th.duplicate_tol
        x = P[:, 0]
        o = np.argsort(x)                                         # two such nodes lie next to one that is as near in x
        close = np.diff(x[o]) <= tol * (1 + 1e-9) + 1e-9 * abs(tol)
        near = np.zeros(n, bool)
        near[o[1:][close]] = near[o[:-1][close]] = True
        near = np.flatnonzero(near)
        pairs = cKDTree(P[near]).query_pairs(tol, output_type="ndarray") if len(near) else np.zeros((0, 2), np.int64)
        idx = near[np.unique(pairs[:, 1])] if len(pairs) else np.zeros(0, np.int64)
        _add(rep, "duplicate_node", "node", idx, np.zeros(len(idx)))
    if want("duplicate_elem"):
        # two such elements share their edges: look only at those beside an edge of more than two, or whose neighbour has the same nodes
        both, count = mesh.edge_elems, mesh.edge_count
        t = mesh.tri
        twin = par.pick(lambda s: s.start + np.flatnonzero((count[s] == 2) & (t[both[s, 0]].sum(axis=1) == t[both[s, 1]].sum(axis=1))), len(count))
        cand = np.zeros(m, bool)
        cand[both[twin].ravel()] = True
        if (count > 2).any():
            cand[mesh.edge_count[mesh.elem_edge].max(axis=1) > 2] = True
        cand = np.flatnonzero(cand)
        _, inv, cnt = np.unique(np.sort(t[cand], axis=1), axis=0, return_inverse=True, return_counts=True)
        cnt = cnt[np.asarray(inv).ravel()]
        _add(rep, "duplicate_elem", "element", cand[cnt > 1], cnt[cnt > 1])
    if want("unused_node"):
        idx = np.flatnonzero(~mesh.used_nodes)
        _add(rep, "unused_node", "node", idx, np.zeros(len(idx)))
    return rep


# categories whose status depends only on an element's (or node's) immediate neighbourhood
LOCAL_ELEMENT = ("inverted", "dangling", "bridge", "low_quality", "small_angle", "large_angle", "area_change",
                 "steep_slope", "too_coarse", "duplicate_elem")
LOCAL_NODE = ("pinched_boundary", "high_valence", "low_valence", "courant", "unused_node", "duplicate_node")
GLOBAL = ("nonmanifold_edge", "one_element_hole", "tiny_island", "disconnected")


def update_report(report: IssueReport, mesh: Mesh, elems, node_map=None, elem_map=None,
                  recheck_global=False) -> IssueReport:
    """Bring a report up to date after a local edit, without checking the whole mesh.

    mesh: the mesh after the edit.  elems: indices (in `mesh`) of every element whose own geometry or
    neighbourhood changed; their nodes are rechecked too.  node_map / elem_map: old index -> new index (-1 if
    gone) when the edit renumbered nodes or elements (a patch reinsertion); None for pure node moves.
    recheck_global: also recheck the categories that need the whole mesh (holes, islands, disconnected
    groups, non-manifold edges); needed when the boundary or connectivity may have changed.
    Returns a new report; the old one is left unchanged.
    """
    th = report.thresholds
    want = (lambda c: True) if th.checks is None else (lambda c: c in th.checks)
    E = np.unique(np.asarray(elems, np.int64))
    N = np.unique(mesh.tri[E].ravel()) if len(E) else np.zeros(0, np.int64)
    out = IssueReport({}, th)
    # 1) carry the old entries over (renumbered), dropping those inside the rechecked set
    for k, iss in report.issues.items():
        idx, val, mem, aux = iss.index, iss.value, iss.members, iss.aux
        if iss.kind == "element" and elem_map is not None:
            new = elem_map[idx]; keep = new >= 0; idx, val = new[keep], val[keep]
            if aux is not None:
                aux = aux[keep]
                if k == "area_change":
                    aux = np.where(aux >= 0, elem_map[np.maximum(aux, 0)], -1)
        elif iss.kind == "node" and node_map is not None:
            new = node_map[idx]; keep = new >= 0; idx, val = new[keep], val[keep]
        elif iss.kind == "group" and elem_map is not None and mem is not None:
            mem = [elem_map[g][elem_map[g] >= 0] for g in mem]
            keep = np.array([len(g) > 0 for g in mem], bool)
            mem = [g for g, kk in zip(mem, keep) if kk]
            idx, val = np.array([g[0] for g in mem], np.int64), val[keep] if len(keep) else val
        elif iss.kind == "edge" and elem_map is not None:
            if iss.count:                                       # edge numbering changed: recheck globally
                recheck_global = True
            idx, val = np.zeros(0, np.int64), np.zeros(0)
        if k in LOCAL_ELEMENT:
            keep = ~np.isin(idx, E); idx, val = idx[keep], val[keep]
            if aux is not None:
                aux = aux[keep]
        elif k in LOCAL_NODE:
            keep = ~np.isin(idx, N); idx, val = idx[keep], val[keep]
        out.issues[k] = Issue(k, iss.severity, iss.kind, idx, val, iss.label, mem, aux)
        if getattr(iss, "loops", None) is not None and elem_map is None and node_map is None:
            out.issues[k].loops = iss.loops
    # 2) recheck the touched elements and nodes on a small submesh around them
    if len(E):
        sub, es, nidx = mesh.local_submesh(E)
        local_checks = tuple(c for c in LOCAL_ELEMENT + LOCAL_NODE if want(c))
        sub_th = Thresholds(**{**asdict(th), "checks": local_checks})
        r = find_issues(sub, sub_th)
        in_E = np.isin(es, E)
        in_N = np.isin(nidx, N)
        for k, iss in r.issues.items():
            gaux = None
            if k in LOCAL_ELEMENT:
                sel = in_E[iss.index]
                gidx, gval = es[iss.index[sel]], iss.value[sel]
                if iss.aux is not None:
                    gaux = iss.aux[sel]
                    if k == "area_change":
                        gaux = np.where(gaux >= 0, es[np.maximum(gaux, 0)], -1)
            else:
                sel = in_N[iss.index]
                gidx, gval = nidx[iss.index[sel]], iss.value[sel]
            if k in out.issues:
                o = out.issues[k]
                if o.aux is not None and gaux is not None:
                    o.aux = np.r_[o.aux, gaux]
                o.index, o.value = np.r_[o.index, gidx], np.r_[o.value, gval]
            else:
                sev, label = CATEGORY_INFO[k]
                out.issues[k] = Issue(k, sev, iss.kind, gidx, gval, label, None, gaux)
    # 3) whole-mesh categories when the connectivity or boundary changed
    if recheck_global:
        g = find_issues(mesh, Thresholds(**{**asdict(th), "checks": tuple(c for c in GLOBAL if want(c))}))
        out.issues.update(g.issues)
    # keep the category order of find_issues
    order = list(CATEGORY_INFO)
    out.issues = dict(sorted(out.issues.items(), key=lambda kv: order.index(kv[0])))
    return out


def small_loops(sub: Mesh, inside, near, limit):
    """Island and hole loops of at most `limit` nodes that lie wholly among the nodes `inside` (mask: every element of these
    nodes is in sub) and have a node in `near` (mask).  Returns a list of (nodes in order found, area)."""
    t = sub.tri
    he = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    e = np.concatenate([sub.elem_edge[:, 2], sub.elem_edge[:, 0], sub.elem_edge[:, 1]])
    bh = he[(sub.edge_count[e] == 1) & inside[he].any(axis=1)]                 # an edge with one such node is truly at the edge
    if not len(bh):
        return []
    n = sub.n_nodes
    lab = csgraph.connected_components(sparse.coo_matrix((np.ones(len(bh)), (bh[:, 0], bh[:, 1])), shape=(n, n)), directed=False)[1]
    P, out = sub.P(), []
    k = lab[bh[:, 0]]
    cnt = np.bincount(k)
    open_ = np.bincount(k, weights=~inside[bh].all(axis=1), minlength=len(cnt)) > 0
    here = np.bincount(k, weights=near[bh].any(axis=1), minlength=len(cnt)) > 0
    for c in np.flatnonzero((cnt >= 3) & (cnt <= limit) & ~open_ & here):
        b = bh[k == c]
        area = 0.5 * float((P[b[:, 0], 0] * P[b[:, 1], 1] - P[b[:, 1], 0] * P[b[:, 0], 1]).sum())
        if area < 0:
            out.append((b[:, 0], -area))
    return out


def replace_local(report: IssueReport, mesh: Mesh, change, back, E, S, local, groups):
    """The report after rows of a very large mesh were replaced in place (workarea.apply), from the elements round them only.

    change, back: what was written, and what takes it back.  E: every element whose geometry or neighbours may have changed;
    S: the nodes this started from.  local: mesh.local_submesh(E).  groups: the list of cut-off parts now, or None to check
    the whole mesh for them.  Equal to checking the whole mesh, but for the order of the entries."""
    th = report.thresholds
    want = (lambda c: True) if th.checks is None else (lambda c: c in th.checks)
    sub, es, nidx = local
    n1, m1 = mesh.n_nodes, mesh.n_elems
    N = np.union1d(np.unique(mesh.tri[E]), S)
    in_E, in_N = np.isin(es, E), np.isin(nidx, N)
    r = find_issues(sub, Thresholds(**{**asdict(th), "checks": tuple(c for c in LOCAL_ELEMENT + LOCAL_NODE if want(c))}))
    out, whole = IssueReport({}, th), []
    info = lambda k: CATEGORY_INFO[k]
    for k in LOCAL_ELEMENT + LOCAL_NODE:
        old, new = report.issues.get(k), r.issues.get(k)
        if old is None and new is None:
            continue
        elem = k in LOCAL_ELEMENT
        idx, val, aux = (old.index, old.value, old.aux) if old is not None else (np.zeros(0, np.int64), np.zeros(0), None)
        keep = (idx < (m1 if elem else n1)) & ~np.isin(idx, E if elem else N) & ~np.isin(idx, back.elems if elem else back.nodes)
        idx, val, aux = idx[keep], val[keep], None if aux is None else aux[keep]
        if new is not None:
            s = (in_E if elem else in_N)[new.index]
            a = None if new.aux is None else new.aux[s]
            if k == "area_change" and a is not None:
                a = np.where(a >= 0, es[np.maximum(a, 0)], -1)
            aux = a if old is None or old.aux is None else (np.r_[aux, a] if a is not None else aux)
            idx, val = np.r_[idx, (es if elem else nidx)[new.index[s]]], np.r_[val, new.value[s]]
        if k == "unused_node":
            u = S[~np.isin(S, nidx)]                                        # nodes no element has
            idx, val = np.r_[idx, u], np.r_[val, np.zeros(len(u))]
        out.issues[k] = Issue(k, info(k)[0], "element" if elem else "node", idx, val, info(k)[1], None, aux)
    # islands and holes: loops of a few nodes are found close by
    if want("one_element_hole") or want("tiny_island"):
        reach = max(3, int(th.tiny_island_nodes))
        X = N
        for _ in range(reach // 2 + 1):
            X = np.unique(mesh.tri[mesh.ring_elements(X, 1)])
        X1 = np.union1d(X, N)
        for _ in range(reach // 2 + 1):
            X = np.unique(mesh.tri[mesh.ring_elements(X, 1)])
        wide = mesh.ring_elements(X, 1)
        wn = np.unique(mesh.tri[wide])
        w = Mesh(mesh.xy[wn], np.searchsorted(wn, mesh.tri[wide]), geographic=mesh.geographic)
        loops = small_loops(w, np.isin(wn, X), np.isin(wn, X1), reach)
        seen = np.concatenate([wn[l] for l, _ in loops]) if loops else np.zeros(0, np.int64)
        a, b = change.node_moves
        o = np.argsort(a)
        def moved(v):
            if not len(a):
                return v
            j = np.minimum(np.searchsorted(a[o], v), len(a) - 1)
            return np.where(a[o][j] == v, b[o][j], v)
        for k, three in (("one_element_hole", True), ("tiny_island", False)):
            if not want(k):
                continue
            old = report.issues.get(k)
            idx, val = (moved(old.index), old.value) if old is not None else (np.zeros(0, np.int64), np.zeros(0))
            keep = (idx < n1) & ~np.isin(idx, X1) & ~np.isin(idx, seen)
            mine = [(wn[l], v) for l, v in loops if (len(l) == 3) == three]
            iss = Issue(k, info(k)[0], "node", np.r_[idx[keep], [l[0] for l, _ in mine]].astype(np.int64),
                        np.r_[val[keep], [v if three else len(l) for l, v in mine]].astype(float), info(k)[1])
            if three:
                ol = getattr(old, "loops", None) if old is not None else []
                iss.loops = [moved(l) for l, q in zip(ol, keep) if q] + [l for l, _ in mine] if ol is not None and len(ol) == len(keep) else None
            out.issues[k] = iss
    old = report.issues.get("duplicate_node")
    if old is not None and old.count and len(change.node_moves[0]):         # its partner need not be joined to it
        whole.append("duplicate_node")
    if want("nonmanifold_edge"):
        old = report.issues.get("nonmanifold_edge")
        if (old is not None and old.count) or (sub.edge_count > 2).any():
            whole.append("nonmanifold_edge")                               # edges have no lasting number
        else:
            out.issues["nonmanifold_edge"] = Issue("nonmanifold_edge", info("nonmanifold_edge")[0], "edge", np.zeros(0, np.int64), np.zeros(0), info("nonmanifold_edge")[1])
    if want("disconnected"):
        if groups is None:
            whole.append("disconnected")
        else:
            lim = th.disconnected_max_elems
            g = [q for q in groups if len(q) and (lim <= 0 or len(q) <= lim)]
            out.issues["disconnected"] = Issue("disconnected", info("disconnected")[0], "group", np.array([q[0] for q in g], np.int64),
                                               np.array([len(q) for q in g], float), info("disconnected")[1], g)
    if whole:
        out.issues.update(find_issues(mesh, Thresholds(**{**asdict(th), "checks": tuple(whole)})).issues)
    order = list(CATEGORY_INFO)
    out.issues = dict(sorted(out.issues.items(), key=lambda kv: order.index(kv[0])))
    return out
