"""Boundary conditions for ADCIRC meshes (OceanMesh2D msh.make_bc 'auto').

Every boundary loop is split into ocean (open) and land runs:

* method 'depth':  a boundary edge is ocean where both its nodes are at least `depth` metres deep;
* method 'domain': a boundary edge is ocean where it lies on a nest outline rather than on a shoreline
                   (for meshes generated here; the Domain knows which is which).

The outer loop's ocean runs become open boundaries (elevation-specified, type 0) and its land runs mainland
boundaries (type 20), each land run starting and ending on the end nodes of the neighbouring open boundaries,
as ADCIRC expects.  Interior loops (islands) become closed island boundaries (type 21), or open and land runs
if they touch the ocean.  Weir pairs (type 24) are made from the two sides of each weir.  Nodes can be forced
to ocean or land, for editing by hand.

Author: Keith Roberts.
"""
from __future__ import annotations

import numpy as np

from . import parallel as par
from .issues import boundary_loops
from .mesh import BoundaryString, Mesh


def ordered_loops(mesh: Mesh):
    """Boundary loops as ordered node arrays (counter-clockwise for the outer loop, clockwise for holes,
    following the element orientation) with their signed areas, largest area first."""
    hl, bh, _, area = boundary_loops(mesh)
    loops = []
    order = np.argsort(hl, kind="stable")
    at = np.r_[0, np.cumsum(np.bincount(hl, minlength=len(area)))]
    for k in range(len(area)):
        e = bh[order[at[k]:at[k + 1]]]
        nxt = dict(zip(e[:, 0].tolist(), e[:, 1].tolist()))
        start = int(e[0, 0])
        seq = [start]
        v = nxt[start]
        guard = 0
        while v != start and guard < len(e) + 2:
            seq.append(v)
            v = nxt.get(v, start)
            guard += 1
        loops.append((np.array(seq), float(area[k])))
    loops.sort(key=lambda x: -x[1])
    return loops


def _runs(flags):
    """Maximal runs of equal flags around a closed loop: list of (flag, start, stop) on the edge indices,
    with stop exclusive and wrapping."""
    n = len(flags)
    if flags.all() or (~flags).all():
        return [(bool(flags[0]), 0, n)]
    k0 = int(np.flatnonzero(flags != np.roll(flags, 1))[0])
    f = np.roll(flags, -k0)
    cuts = np.r_[0, np.flatnonzero(f[1:] != f[:-1]) + 1, n]
    return [(bool(f[a]), (a + k0) % n, (b + k0) % n if b < n else k0) for a, b in zip(cuts[:-1], cuts[1:])]


def classify_edges(mesh: Mesh, method="depth", depth=10.0, domain=None, force_ocean=None, force_land=None,
                   node_open=None):
    """Per boundary loop: (nodes, area, ocean flag per edge node[i] -> node[i+1])."""
    out = []
    dep = mesh.depth
    for nodes, area in ordered_loops(mesh):
        a, b = nodes, np.roll(nodes, -1)
        if node_open is not None:
            ocean = node_open[a] & node_open[b]
        elif method == "domain" and domain is not None and getattr(domain, "outline_flag", None) is not None:
            mid = 0.5 * (mesh.xy[a] + mesh.xy[b])
            ocean = domain.on_outline(mid)
        else:
            if dep is None:
                ocean = np.zeros(len(a), bool)
            else:
                ocean = (dep[a] >= depth) & (dep[b] >= depth)
        if force_ocean is not None:
            ocean |= force_ocean[a] & force_ocean[b]
        if force_land is not None:
            ocean &= ~(force_land[a] | force_land[b])
        out.append((nodes, area, ocean))
    return out


def make_bc(mesh: Mesh, method="depth", depth=10.0, domain=None, min_open=2, keep_weirs=True,
            force_ocean=None, force_land=None, node_open=None, node_ibtype=None) -> tuple[Mesh, dict]:
    """A copy of the mesh with open, mainland, island (and weir) boundaries.  Returns (mesh, counts).
    node_open / node_ibtype: per-node labels (from transfer_boundaries) instead of a method."""
    loops = classify_edges(mesh, method, depth, domain, force_ocean, force_land, node_open)
    bounds = []
    counts = {"open": 0, "mainland": 0, "island": 0, "weir": 0}
    for li, (nodes, area, ocean) in enumerate(loops):
        n = len(nodes)
        # tiny ocean runs (fewer than min_open edges) become land
        runs = _runs(ocean)
        for flag, s, e in runs:
            length = (e - s) % n or n
            if flag and length < min_open and len(runs) > 1:
                idx = (s + np.arange(length)) % n
                ocean[idx] = False
        runs = _runs(ocean)
        outer = li == 0 and area > 0
        if len(runs) == 1 and not runs[0][0]:
            # a loop all on land: mainland if it is the outer loop, else an island (closed: first node repeated)
            seq = np.r_[nodes, nodes[:1]]
            ib = _land_type(node_ibtype, nodes, 20 if outer else 21)
            bounds.append(BoundaryString("land", seq, ib))
            counts["mainland" if ib in (0, 10, 20) else "island"] += 1
            continue
        if len(runs) == 1 and runs[0][0]:
            seq = np.r_[nodes, nodes[:1]]
            bounds.append(BoundaryString("open", seq, 0))
            counts["open"] += 1
            continue
        for flag, s, e in runs:
            length = (e - s) % n or n
            idx = (s + np.arange(length + 1)) % n            # nodes s .. e (the run's edges plus its end node)
            seq = nodes[idx]
            if flag:
                bounds.append(BoundaryString("open", seq, 0))
                counts["open"] += 1
            else:
                ib = _land_type(node_ibtype, seq[1:-1] if len(seq) > 2 else seq, 20 if outer else 21)
                bounds.append(BoundaryString("land", seq, ib))
                counts["mainland" if ib in (0, 10, 20) else "island"] += 1
    if keep_weirs:
        weirs = [b for b in mesh.boundaries if b.back is not None]
        bounds += [w.copy() for w in weirs]
        counts["weir"] = len(weirs)
        # weir nodes must not also sit in other land strings
        if weirs:
            wn = np.unique(np.concatenate([w.all_nodes() for w in weirs]))
            bounds = [b if b.back is not None else _without(b, wn) for b in bounds]
            bounds = [b for b in bounds if b is not None]
    out = Mesh(mesh.xy, mesh.tri, dict(mesh.node_attrs), dict(mesh.elem_attrs), bounds, mesh.fixed, mesh.frozen,
               mesh.geographic, mesh.projection, mesh.title, mesh.constraints)
    _same_edges(out, mesh)
    if node_ibtype is not None and np.isin(node_ibtype, RIVER_TYPES).any():
        # a run of land takes one type above; the rivers in it are cut out again, edge by edge
        lp = ordered_loops(out)
        codes = loop_codes(out, lp)
        for (nodes, _), code in zip(lp, codes):
            a, c = node_ibtype[nodes], node_ibtype[np.roll(nodes, -1)]
            river = np.isin(a, RIVER_TYPES) & np.isin(c, RIVER_TYPES) & (code != _OPEN)
            code[~river & np.isin(code, RIVER_TYPES)] = 20
            code[river] = a[river]
        out = strings_from_codes(out, lp, codes)
        counts = {k: v for k, v in boundary_counts(out, lp, codes).items() if k in ("open", "mainland", "island", "river", "weir")}
    return out, counts


def _land_type(node_ibtype, nodes, default):
    """The most common land boundary type carried by these nodes, else the default."""
    if node_ibtype is None:
        return default
    v = node_ibtype[nodes]
    v = v[v >= 0]
    if len(v) == 0:
        return default
    vals, cnt = np.unique(v, return_counts=True)
    return int(vals[np.argmax(cnt)])


def boundary_labels(mesh: Mesh):
    """Per node: 1 open, 0 land, -1 not on a boundary string; the land type; and the weir pairs."""
    kind = np.full(mesh.n_nodes, -1, np.int8)
    ib = np.full(mesh.n_nodes, -1, np.int64)
    weirs = []
    for b in mesh.boundaries:
        if b.back is not None:
            weirs.append(b)
            continue
        if b.kind == "open":
            kind[b.nodes] = 1
        elif b.kind == "land":
            river = b.ibtype in RIVER_TYPES
            land = kind[b.nodes] != 1                  # nodes shared with an open boundary stay open
            kind[b.nodes[land]] = 0
            if river:                                  # the end nodes shared with the land beside it stay the river's
                ib[b.nodes] = b.ibtype
            else:
                free = ~np.isin(ib[b.nodes], RIVER_TYPES)
                ib[b.nodes[free]] = b.ibtype if b.ibtype is not None else 20
    return kind, ib, weirs


def transfer_boundaries(new: Mesh, olds, depth=10.0, tol=None, use_depth=None):
    """Boundary strings for `new` that follow those of the meshes it was made from (`olds`): each boundary
    node takes the label (open, land and its type) of the old boundary node at the same place, or of the
    nearest labelled node along its loop; weir pairs whose nodes all survive are kept.  Nodes with no old
    label anywhere on their loop fall back to the depth rule.  Returns (mesh, counts)."""
    from scipy.spatial import cKDTree
    from .mesh import plane_for
    olds = [m for m in olds if m is not None and m.boundaries]
    if not olds:
        return new, {}
    proj = plane_for(new.xy) if new.geographic else None
    fwd = (lambda xy: proj.forward(xy[:, 0], xy[:, 1])) if proj else (lambda xy: np.asarray(xy, float))
    Pn = fwd(new.xy)
    e = new.edges
    el = np.hypot(*(Pn[e[:, 0]] - Pn[e[:, 1]]).T)
    tol = tol if tol is not None else 1e-3 * float(np.median(el))
    xs, ks, ibs, weir_specs = [], [], [], []
    for m in olds:
        k, ib, weirs = boundary_labels(m)
        sel = np.flatnonzero(k >= 0)
        xs.append(fwd(m.xy[sel]))
        ks.append(k[sel])
        ibs.append(ib[sel])
        for w in weirs:
            weir_specs.append((fwd(m.xy[w.nodes]), fwd(m.xy[w.back]), w.ibtype, w.extra))
    X, K, IB = np.vstack(xs), np.concatenate(ks), np.concatenate(ibs)
    tree = cKDTree(X)
    bn = np.flatnonzero(new.boundary_nodes)
    d, j = tree.query(Pn[bn], workers=par.workers())
    node_k = np.full(new.n_nodes, -1, np.int8)
    node_ib = np.full(new.n_nodes, -1, np.int64)
    exact = d <= tol
    node_k[bn[exact]] = K[j[exact]]
    node_ib[bn[exact]] = IB[j[exact]]
    # unlabelled boundary nodes (new boundary, such as a cut through water): the depth rule where the mesh
    # has real depths, otherwise the nearest labelled node along the same loop
    dep = new.depth
    if use_depth is None:
        use_depth = dep is not None and np.nanmax(dep) > depth
    if use_depth:
        miss = bn[~exact]
        node_k[miss] = (dep[miss] >= depth).astype(np.int8)
    for nodes, _ in ordered_loops(new):
        lab = node_k[nodes]
        have = np.flatnonzero(lab >= 0)
        if len(have) == len(nodes):
            continue
        if len(have) == 0:
            dep = new.depth
            node_k[nodes] = (dep[nodes] >= depth).astype(np.int8) if dep is not None else 1
            continue
        miss = np.flatnonzero(lab < 0)
        n = len(nodes)
        j = np.searchsorted(have, miss)                          # the labelled nodes before and after it along the loop
        before, after = have[j - 1], have[j % len(have)]
        near = np.where((miss - before) % n < (after - miss) % n, before, after)
        node_k[nodes[miss]] = node_k[nodes[near]]
        node_ib[nodes[miss]] = node_ib[nodes[near]]
    # weir pairs that survive
    weirs = []
    if weir_specs:
        alln = cKDTree(Pn)
        for front, back, ibt, extra in weir_specs:
            df, jf = alln.query(front)
            db, jb = alln.query(back)
            ok = (df <= tol) & (db <= tol)
            if ok.sum() >= 2:
                ex = [x for x, o in zip(extra, ok) if o] if extra is not None else None
                weirs.append(BoundaryString("land", jf[ok], ibt, ex, jb[ok]))
    tmp = Mesh(new.xy, new.tri, dict(new.node_attrs), dict(new.elem_attrs), weirs, new.fixed, new.frozen,
               new.geographic, new.projection, new.title, new.constraints)
    _same_edges(tmp, new)
    out, counts = make_bc(tmp, node_open=node_k == 1, node_ibtype=node_ib)
    from .rivers import adopt_flows
    return adopt_flows(out, olds), counts


def _same_edges(to, of):
    """Two meshes with the same elements share what is known of their edges."""
    for k in ("edges", "bedges", "bnodes"):
        if k in of._cache:
            to._cache[k] = of._cache[k]


def labelled_nodes(mesh: Mesh):
    """A mesh of nothing but the nodes on boundary strings and the strings: what transfer_boundaries needs of an old mesh."""
    n = np.unique(np.concatenate([b.all_nodes() for b in mesh.boundaries]))
    ren = lambda v: None if v is None else np.searchsorted(n, v)
    return Mesh(mesh.xy[n], np.zeros((0, 3), np.int64), {}, {},
                [BoundaryString(b.kind, ren(b.nodes), b.ibtype, b.extra, ren(b.back), b.flow) for b in mesh.boundaries],
                geographic=mesh.geographic)


def transfer_from_strip(mesh: Mesh, strip, old, use_depth):
    """The strings transfer_boundaries would give `mesh`, from the elements that touch its edge only (strip: all of them;
    mesh.boundary_nodes must be known).  old: labelled_nodes of the mesh before."""
    n = np.unique(mesh.tri[strip])
    s = Mesh(mesh.xy[n], np.searchsorted(n, mesh.tri[strip]), {k: mesh.node_attrs[k][n] for k in ("depth",) if k in mesh.node_attrs},
             {}, [], geographic=mesh.geographic)
    d = s._edge_data()
    inner = ~mesh.boundary_nodes[n][d["edges"]].any(axis=1)
    d["edge_count"][inner] = 2                                  # the strip's own inner side is not an edge of the mesh
    out, _ = transfer_boundaries(s, [old], use_depth=use_depth)
    return [BoundaryString(b.kind, n[b.nodes], b.ibtype, b.extra, None if b.back is None else n[b.back], b.flow) for b in out.boundaries]


def _without(b, nodes):
    keep = ~np.isin(b.nodes, nodes)
    if keep.all():
        return b
    if keep.sum() < 2 or not (keep[1:] & keep[:-1]).any():      # only the tips of a weir are left
        return None
    return BoundaryString(b.kind, b.nodes[keep], b.ibtype, None, None)


def weirs_from_tags(mesh: Mesh, weir_specs):
    """Pair the nodes of each weir's two sides (tagged by generation) into type-24 boundaries.
    weir_specs: list of (crest_elevation, subcritical, supercritical) per weir index."""
    tag = mesh.node_attrs.get("_fixed_tag")
    if tag is None:
        return mesh, 0
    out = list(mesh.boundaries)
    made = 0
    for w, spec in enumerate(weir_specs):
        crest, c1, c2 = (list(spec) + [1.0, 1.0])[:3]
        a = np.flatnonzero(tag == 2 * w + 1000)
        b = np.flatnonzero(tag == 2 * w + 1001)
        if len(a) < 2 or len(a) != len(b):
            continue
        # order along the weir by the generation order (tags carry the order in their fractional part)
        order = mesh.node_attrs.get("_fixed_order")
        if order is not None:
            a = a[np.argsort(order[a])]
            b = b[np.argsort(order[b])]
        extra = [f"{int(bb) + 1} {crest:g} {c1:g} {c2:g}" for bb in b]
        out.append(BoundaryString("land", a, 24, extra, b))
        made += 1
    res = Mesh(mesh.xy, mesh.tri, dict(mesh.node_attrs), dict(mesh.elem_attrs), out, mesh.fixed, mesh.frozen,
               mesh.geographic, mesh.projection, mesh.title, mesh.constraints)
    return res, made


# ----------------------------------------------------------------------------- boundaries set by hand
# Types offered for clicking: (string kind, ADCIRC type).  Open boundaries are elevation specified (type 0);
# mainland 20, island 21 (no normal flow, free tangential slip), river 22 (specified normal flux).
BOUNDARY_TYPES = {"ocean": ("open", 0), "mainland": ("land", 20), "island": ("land", 21), "river": ("land", 22)}
RIVER_TYPES = (2, 12, 22, 32, 52)          # ADCIRC boundaries with a specified normal flux
_OPEN = -2          # edge code for an open (ocean) boundary; land edges carry their ADCIRC type, -1 no type


def _code_name(code):
    if code == _OPEN:
        return "ocean"
    if code < 0:
        return "none"
    if code in (1, 11, 21):
        return "island"
    if code in RIVER_TYPES:
        return "river"
    return "mainland"


def loop_codes(mesh: Mesh, loops=None):
    """For each ordered boundary loop, the type code of every edge nodes[i] -> nodes[i+1] taken from the
    mesh's open and land strings (weirs and SMS node strings are left out)."""
    loops = ordered_loops(mesh) if loops is None else loops
    n = mesh.n_nodes
    keys, codes = [], []
    for b in mesh.boundaries:
        if b.back is not None or b.kind not in ("open", "land") or len(b.nodes) < 2:
            continue
        a, c = b.nodes[:-1].astype(np.int64), b.nodes[1:].astype(np.int64)
        keys.append(np.minimum(a, c) * n + np.maximum(a, c))
        codes.append(np.full(len(a), _OPEN if b.kind == "open" else (b.ibtype if b.ibtype is not None else 20), np.int64))
    out = []
    K = np.concatenate(keys) if keys else np.zeros(0, np.int64)
    C = np.concatenate(codes) if codes else np.zeros(0, np.int64)
    o = np.argsort(K, kind="stable")
    K, C = K[o], C[o]
    for nodes, area in loops:
        a, c = nodes.astype(np.int64), np.roll(nodes, -1).astype(np.int64)
        k = np.minimum(a, c) * n + np.maximum(a, c)
        j = np.clip(np.searchsorted(K, k), 0, max(len(K) - 1, 0))
        code = np.full(len(k), -1, np.int64)
        if len(K):
            hit = K[j] == k
            code[hit] = C[j[hit]]
        out.append(code)
    return out


def _edge_m(mesh: Mesh, a, b):
    from .mesh import haversine
    if mesh.geographic:
        x, y = mesh.xy[:, 0], mesh.xy[:, 1]
        return haversine(x[a], y[a], x[b], y[b])
    return np.hypot(*(mesh.xy[a] - mesh.xy[b]).T)


def boundary_path(mesh: Mesh, start: int, end: int, other_way=False, loops=None):
    """The boundary edges from node `start` to node `end` along their loop: the shorter way round, or the
    other.  The same node twice gives the whole loop.  Returns a dict with the loop index, the edge indices
    on the loop, the nodes in order, and the lengths of both ways (metres)."""
    loops = ordered_loops(mesh) if loops is None else loops
    li = i = j = None
    for k, (nodes, _) in enumerate(loops):
        pi = np.flatnonzero(nodes == start)
        if len(pi):
            pj = np.flatnonzero(nodes == end)
            if not len(pj):
                return {"ok": False, "message": "The start and end nodes are on different boundaries (another island or the outer boundary)."}
            li, i, j = k, int(pi[0]), int(pj[0])
            break
    if li is None:
        return {"ok": False, "message": "That node is not on the boundary."}
    nodes = loops[li][0]
    n = len(nodes)
    el = _edge_m(mesh, nodes, np.roll(nodes, -1))
    if i == j:
        idx = np.arange(n)
        seq = np.r_[nodes[i:], nodes[:i], nodes[i]]
        return {"ok": True, "loop": li, "edges": (idx + i) % n, "nodes": seq, "length": float(el.sum()),
                "other_length": 0.0, "whole": True, "outer": li == 0 and loops[li][1] > 0}
    f = (j - i) % n
    fwd = (i + np.arange(f)) % n                     # edges i .. j-1
    bwd = (j + np.arange(n - f)) % n                 # edges j .. i-1 (the other way round)
    Lf, Lb = float(el[fwd].sum()), float(el[bwd].sum())
    use_fwd = (Lf <= Lb) != bool(other_way)
    if use_fwd:
        idx, seq, L, Lo = fwd, nodes[(i + np.arange(f + 1)) % n], Lf, Lb
    else:
        idx, seq, L, Lo = bwd, nodes[(i - np.arange(n - f + 1)) % n], Lb, Lf     # walked from start backwards
    return {"ok": True, "loop": li, "edges": idx, "nodes": seq, "length": L, "other_length": Lo, "whole": False,
            "outer": li == 0 and loops[li][1] > 0}


def strings_from_codes(mesh: Mesh, loops, codes):
    """Open and land strings (in loop order) from per-edge codes; runs of one code become one string, a loop
    of one code a closed string.  Weirs and SMS node strings are kept; weir nodes are left out of the rest."""
    bounds = []
    for (nodes, _), code in zip(loops, codes):
        n = len(nodes)
        if n == 0:
            continue
        if (code == code[0]).all():
            if code[0] != -1:
                seq = np.r_[nodes, nodes[:1]]
                bounds.append(BoundaryString("open", seq, 0) if code[0] == _OPEN else BoundaryString("land", seq, int(code[0])))
            continue
        k0 = int(np.flatnonzero(code != np.roll(code, 1))[0])
        c = np.roll(code, -k0)
        cuts = np.r_[0, np.flatnonzero(c[1:] != c[:-1]) + 1, n]
        for a, b in zip(cuts[:-1], cuts[1:]):
            if c[a] == -1:
                continue
            seq = nodes[(k0 + np.arange(a, b + 1)) % n]
            bounds.append(BoundaryString("open", seq, 0) if c[a] == _OPEN else BoundaryString("land", seq, int(c[a])))
    keep = [b.copy() for b in mesh.boundaries if b.back is not None or b.kind not in ("open", "land")]
    weirs = [b for b in keep if b.back is not None]
    if weirs:
        wn = np.unique(np.concatenate([w.all_nodes() for w in weirs]))
        bounds = [x for x in (_without(b, wn) for b in bounds) if x is not None]
    from .rivers import adopt_flows
    return adopt_flows(_with_strings(mesh, bounds + keep), [mesh])


def _with_strings(mesh: Mesh, bounds):
    """The same mesh with other boundary strings (nodes and elements are the same, so their topology is kept)."""
    out = Mesh(mesh.xy, mesh.tri, dict(mesh.node_attrs), dict(mesh.elem_attrs), bounds, mesh.fixed,
               mesh.frozen, mesh.geographic, mesh.projection, mesh.title, mesh.constraints)
    for k in mesh.TOPOLOGY_KEYS:                       # same nodes and elements: keep the derived topology
        if k in mesh._cache and k != "locked":
            out._cache[k] = mesh._cache[k]
    for k in ("node_ids", "elem_ids"):
        if hasattr(mesh, k):
            setattr(out, k, getattr(mesh, k))
    return out


def boundary_counts(mesh: Mesh, loops=None, codes=None):
    loops = ordered_loops(mesh) if loops is None else loops
    codes = loop_codes(mesh, loops) if codes is None else codes
    cnt = {"open": 0, "mainland": 0, "island": 0, "river": 0, "weir": 0}
    for b in mesh.boundaries:
        if b.back is not None:
            cnt["weir"] += 1
        elif b.kind == "open":
            cnt["open"] += 1
        elif b.kind == "land":
            cnt[{"island": "island", "river": "river"}.get(_code_name(b.ibtype if b.ibtype is not None else 20), "mainland")] += 1
    allc = np.concatenate(codes) if codes else np.zeros(0)
    cnt["edges without a type"] = int((allc == -1).sum())
    return cnt


def assign_boundary(mesh: Mesh, start: int, end: int, kind: str, other_way=False, loops=None):
    """Give the boundary from `start` to `end` (the shorter way round unless `other_way`; the same node twice
    for the whole loop) the type `kind` ('ocean', 'mainland', 'island', 'river' or 'none').  The rest of the
    boundary keeps its types.  Returns (mesh, info)."""
    if kind != "none" and kind not in BOUNDARY_TYPES:
        raise ValueError(f"unknown boundary type {kind}")
    loops = ordered_loops(mesh) if loops is None else loops
    p = boundary_path(mesh, start, end, other_way, loops)
    if not p["ok"]:
        return mesh, p
    codes = loop_codes(mesh, loops)
    code = -1 if kind == "none" else (_OPEN if BOUNDARY_TYPES[kind][0] == "open" else BOUNDARY_TYPES[kind][1])
    codes[p["loop"]][p["edges"]] = code
    new = strings_from_codes(mesh, loops, codes)
    info = {"ok": True, "edges": int(len(p["edges"])), "length": p["length"], "counts": boundary_counts(new, loops, codes)}
    return new, info


def fill_unlabelled(mesh: Mesh, loops=None):
    """Edges with no type become land: mainland on the outer boundary, island on the others."""
    loops = ordered_loops(mesh) if loops is None else loops
    codes = loop_codes(mesh, loops)
    filled = 0
    for k, ((nodes, area), c) in enumerate(zip(loops, codes)):
        miss = c == -1
        filled += int(miss.sum())
        c[miss] = 20 if (k == 0 and area > 0) else 21
    new = strings_from_codes(mesh, loops, codes)
    return new, {"ok": True, "edges": filled, "counts": boundary_counts(new, loops, codes)}


# ----------------------------------------------------------------------------- listing and deleting labels
STRING_TYPES = ("open", "mainland", "island", "river", "weir", "node string")


def string_type(b: BoundaryString):
    """'open', 'mainland', 'island', 'river', 'weir' or 'node string' (SMS)."""
    if b.back is not None:
        return "weir"
    if b.kind == "open":
        return "open"
    if b.kind == "land":
        return _code_name(b.ibtype if b.ibtype is not None else 20)
    return "node string"


def weir_details(mesh: Mesh, b: BoundaryString):
    """A weir's node pairs, median width (metres) and range of crest heights (None if not given)."""
    crest = []
    for row in b.extra or []:
        f = str(row).split()
        if len(f) > 1:
            crest.append(float(f[1]))
    return {"pairs": int(len(b.nodes)), "width": float(np.median(_edge_m(mesh, b.nodes, b.back))),
            "crest": [min(crest), max(crest)] if crest else None}


def list_strings(mesh: Mesh):
    """The labelled boundaries, in the mesh's order: index, type, ADCIRC number, nodes and length (metres)."""
    out = []
    for i, b in enumerate(mesh.boundaries):
        L = float(_edge_m(mesh, b.nodes[:-1], b.nodes[1:]).sum()) if len(b.nodes) > 1 else 0.0
        out.append({"index": i, "type": string_type(b), "ibtype": None if b.ibtype is None else int(b.ibtype),
                    "nodes": int(len(b.all_nodes())), "length": L})
        if b.back is not None:
            out[-1].update(weir_details(mesh, b))
    return out


def delete_strings(mesh: Mesh, which, weirs=False):
    """Delete boundary labels: `which` is 'all', a type (see STRING_TYPES) or a list of indexes into
    mesh.boundaries.  'all' leaves the weir pairs, which hold crest heights, unless `weirs`.  Nodes and elements
    are untouched.  Returns (mesh, counts of what was deleted per type)."""
    types = [string_type(b) for b in mesh.boundaries]
    if isinstance(which, str):
        if which == "all":
            gone = [t != "weir" or weirs for t in types]
        elif which in STRING_TYPES:
            gone = [t == which for t in types]
        else:
            raise ValueError(f"unknown boundary type {which!r}; use all, {', '.join(STRING_TYPES)} or a list of indexes")
    else:
        idx = {int(i) for i in which}
        bad = [i for i in idx if not 0 <= i < len(types)]
        if bad:
            raise ValueError(f"no boundary number {bad[0]}")
        gone = [i in idx for i in range(len(types))]
    counts = {}
    for t, g in zip(types, gone):
        if g:
            counts[t] = counts.get(t, 0) + 1
    if not counts:
        return mesh, counts
    return _with_strings(mesh, [b.copy() for b, g in zip(mesh.boundaries, gone) if not g]), counts
