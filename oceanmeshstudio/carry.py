"""Make the mesh carry what its channels do in the elevation model, only where the channel check (conveyance.py) flags something and changing as little as possible.

* **Region.**  The flagged cross-sections of a channel that lie close together make one region: the water from bank to bank, going on along the channel for some widths past the
  flagged part (regions, or any outline drawn by hand: region_in).
* **Surface.**  The depths of all wet nodes in the region are worked out together (fit), so that the mesh's surface follows every cell of the elevation model there and not only the ones
  under its nodes, the cross-sections carry what they should, and the change is smooth and fades out towards the ends of the region.  Banks, land and weirs keep their elevation.
* **Nodes.**  Where that is not enough, because no node lies in the channel, the sides that hide the most water get one at the deepest place under them, and the surface is fitted again.
  No node that was there moves.

Where the elevation model itself seems to close a channel (Doubt) the mesh is made to carry no less than the model does, but never less than it does already: that would copy the model's
mistake.  Lay a Cut over such a place first (conveyance.corrected and lay) and the channel is matched as if it were open.

    from oceanmeshstudio import read_mesh, load_layer, conveyance
    from oceanmeshstudio.carry import carry, regions, fit
    m, dems = read_mesh("fort.14"), [load_layer("dem.tif")]
    r = carry(m, dems)                            # every flagged channel
    r.mesh, r.info["message"], r.info["left"]
    R = regions(conveyance.check(m, dems), dems)  # or one at a time
    F = fit(m, dems, R[0], flow=0.8)
    F.before.change, F.after.change; m = F.put(m)

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse import csgraph
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from . import workarea as WA
from .cancel import check as _stop_check
from .channels import split_sides
from .contour import contour_segments, link_segments
from .conveyance import LIMIT, POINTS, WIDEST, Conveyance, _metres, _place, check, corrected, lay, read
from .crs import lonlat_to_merc
from .domain import inpoly, ring_edges
from .mesh import Mesh
from .operators import OpResult
from .quality import node_min_edge
from .timestep import LIMIT as TS_LIMIT
from .timestep import steps
from .transect import elevations

REACH = 2.0                                          # channel widths a region goes on past the flagged part
FLOW = 0.7                                           # between following the elevation model (0) and matching the conveyance (1)
DEEPEST = 1.25                                       # times the channel's deepest point nearby: no node is made deeper than that
BANK = 0.1                                           # a node shallower than this share of the channel's deepest point is bank, and keeps its elevation
SHALLOWEST = 0.5                                     # times its depth: no node is made shallower than that
ACROSS = 5                                           # new nodes leave sides no shorter than the channel's width over this: more elements than that across it gain nothing
HIDDEN = 0.33                                        # a side gets a node when at least this share of the water under it is missing in the mesh
NEAREST = 0.25                                       # a new node stays this share of a side away from its ends
TIP = 0.05                                           # a section that carries less than this share of the usual one in its region is the head of a creek: nothing flows on through it
ROUNDS = 3                                           # of adding nodes
CELLS = 160_000                                      # of the grid on which a region is outlined, and at most of the elevation model's in a fit
CORNERS = 48                                         # of an outline: few enough to be moved by hand
LONG = 25.0                                          # widths: a longer flagged stretch makes more than one region
BARRIERS = (3, 13, 23)                               # ADCIRC boundaries with a crest at every node


def _held(mesh):
    """Nodes of weirs and barriers: their elevation is the crest's business."""
    out = np.zeros(mesh.n_nodes, bool)
    for b in mesh.boundaries:
        if b.back is not None or b.ibtype in BARRIERS:
            out[b.all_nodes()] = True
    return out


class _Sections:
    """The sections of a check, tied to the nodes of a mesh so that their conveyance follows from the depths."""

    def __init__(self, C, mesh, M, dems):
        self.level, self.C = C.level, C
        A, B = (lonlat_to_merc(p[:, 0], p[:, 1]) for p in (C.a, C.b))
        lo, hi = np.minimum(A, B), np.maximum(A, B)
        T = M[mesh.tri]
        box = np.flatnonzero(((T.min(axis=1) <= hi.max(axis=0)) & (T.max(axis=1) >= lo.min(axis=0))).all(axis=1) & (np.ptp(T[:, :, 0], axis=1) < 0.5))
        reach = np.ptp(T[box], axis=1).max() if len(box) else 0.0
        mid, half = (A + B) / 2, np.hypot(*(B - A).T) / 2
        near = cKDTree(mid).query(T[box].mean(axis=1), distance_upper_bound=half.max() + 2 * reach)[0]
        self.elems = box[np.isfinite(near)]
        zd, e, w, step = read(A, B, dems, T[self.elems])
        n = len(A)
        self.hd = np.nan_to_num(np.maximum(self.level - zd, 0))
        ends = np.ones(POINTS)
        ends[[0, -1]] = 0.5
        ok = e >= 0
        self.of = np.repeat(np.arange(n), POINTS)
        self.at = np.where(ok, self.elems[np.maximum(e, 0)] if len(self.elems) else -1, -1).reshape(n, POINTS)
        self.ds = np.repeat(step, POINTS) * np.tile(ends, n)
        self.nodes, inv = np.unique(mesh.tri[self.at[ok.reshape(n, POINTS)]], return_inverse=True)
        self.W = sparse.csr_matrix((w[ok].ravel(), (np.repeat(np.flatnonzero(ok), 3), inv.ravel())), shape=(n * POINTS, len(self.nodes)))
        self.want, self.n = C.conv_model, n
        self.touch = sparse.csr_matrix((np.ones(3 * ok.sum()), (np.repeat(self.of[ok], 3), inv.ravel())), shape=(n, len(self.nodes))) > 0

    def carried(self, depth):
        """Conveyance of every section for the depths of self.nodes, and how much of it changes with the size of each node's depth."""
        h = np.maximum(self.level + self.W @ depth, 0)
        K = np.bincount(self.of, self.ds * h ** (5 / 3), self.n)
        G = sparse.csr_matrix((self.ds * 5 / 3 * h ** (2 / 3), (self.of, np.arange(len(h)))), shape=(self.n, len(h))) @ self.W
        return K, G


def flagged(C, limit=LIMIT):
    """Rows of a check that need mending: losses, and gains but where the elevation model seems wrong."""
    c = C.change
    return np.flatnonzero((c < -limit) | ((c > limit) & ~C.doubted))


# ----------------------------------------------------------------------------- where: the regions
@dataclass
class Region:
    """The vicinity of a flagged stretch of a channel."""
    outline: np.ndarray                               # its corners, (k, 2) longitude and latitude; the last joins the first
    axis: np.ndarray                                  # along the deepest water from end to end, (m, 2)
    width: float                                      # of the channel, metres
    rows: np.ndarray = field(default_factory=lambda: np.zeros(0, int))      # the flagged rows of the check
    doubts: list = field(default_factory=list)        # rows of its doubts that lie in it
    worst: float = 0.0                                # percent: the largest loss (or gain) among them
    lines: np.ndarray = field(default_factory=lambda: np.zeros((0, 2, 2)))  # the ends of the flagged sections, longitude and latitude: a fit looks at these very ones too


class _Window:
    """The water of the elevation models in a box of the map plane, on a grid."""

    def __init__(self, dems, lo, hi, level, cell):
        m = float(_metres(((lo + hi) / 2)[None])[0])
        self.m, self.c = m, max(cell, math.sqrt(float((hi - lo).prod()) / CELLS) * m)
        n = np.maximum(((hi - lo) * m / self.c).astype(int), 2) + 1
        self.lo, self.d = lo, self.c / m
        self.X, self.Y = lo[0] + np.arange(n[0]) * self.d, lo[1] + np.arange(n[1]) * self.d
        z = elevations(dems, _place(np.c_[np.tile(self.X, n[1]), np.repeat(self.Y, n[0])])).reshape(n[1], n[0])
        self.h = np.nan_to_num(np.maximum(level - z, 0))
        self.wet = self.h > 0

    def cell_of(self, p):
        q = np.rint((np.asarray(p, float).reshape(-1, 2) - self.lo) / self.d).astype(int)
        return np.clip(q[:, 1], 0, len(self.Y) - 1), np.clip(q[:, 0], 0, len(self.X) - 1)

    def graph(self, mask, cost=None):
        """The cells of a mask joined to their eight neighbours: (matrix of metres times cost, number of each cell or -1)."""
        idx = np.full(mask.shape, -1)
        idx[mask] = np.arange(int(mask.sum()))
        A, B, L = [], [], []
        H, W = mask.shape
        for dr, dc in ((0, 1), (1, 0), (1, 1), (1, -1)):
            p = idx[:H - dr, max(0, -dc):W - max(0, dc)]
            q = idx[dr:, max(0, dc):W - max(0, -dc)]
            k = (p >= 0) & (q >= 0)
            A.append(p[k]); B.append(q[k])
            l = np.full(int(k.sum()), self.c * math.hypot(dr, dc))
            if cost is not None:
                l *= (cost[:H - dr, max(0, -dc):W - max(0, dc)][k] + cost[dr:, max(0, dc):W - max(0, -dc)][k]) / 2
            L.append(l)
        n = int(mask.sum())
        return sparse.csr_matrix((np.concatenate(L), (np.concatenate(A), np.concatenate(B))), shape=(n, n)), idx

    def axis(self, mask):
        """From one end of some water to the other along its deepest part, smoothed."""
        g, idx = self.graph(mask)
        if not g.shape[0]:
            return np.zeros((0, 2))
        rc = np.argwhere(mask)
        far = lambda i: csgraph.dijkstra(g, directed=False, indices=i)
        d = far(int(np.argmin(((rc - rc.mean(axis=0)) ** 2).sum(axis=1))))
        a = int(np.argmax(np.where(np.isfinite(d), d, -1)))
        d = far(a)
        b = int(np.argmax(np.where(np.isfinite(d), d, -1)))
        top = max(float(np.percentile(self.h[mask], 95)), 1e-6)
        edge = ndimage.distance_transform_edt(np.pad(mask, 1))[1:-1, 1:-1]        # in the middle where the bottom is flat
        cost = 1 / (0.05 + np.minimum(self.h / top, 1) ** 2 * (edge / max(edge.max(), 1)) ** 0.5)
        _, pred = csgraph.dijkstra(self.graph(mask, cost)[0], directed=False, indices=a, return_predecessors=True)
        path = [b]
        while path[-1] != a and pred[path[-1]] >= 0:
            path.append(int(pred[path[-1]]))
        p = np.c_[self.X[rc[path, 1]], self.Y[rc[path, 0]]]
        k = max(int(edge.max()), 1)
        if len(p) > 6 * k:                             # the farthest cells lie in corners: start and end where the line has come to the middle
            p = p[k:-k]
        if len(p) > 2:
            q = np.pad(p, ((k, k), (0, 0)), mode="edge")
            p = np.r_[p[:1], ndimage.uniform_filter1d(q, 2 * k + 1, axis=0, mode="nearest")[k:-k][1:-1], p[-1:]]
        return _thin(p, 0.5 * self.d, 60)


def _thin(p, tol, most, closed=False):
    """A line with fewer corners that stays within tol of it (Douglas-Peucker), or farther where that leaves more than `most`."""
    p = np.asarray(p, float)
    if closed:
        k = int(np.argmax(np.hypot(*(p - p[0]).T)))
        a, b = _thin(p[:k + 1], tol, most), _thin(np.r_[p[k:], p[:1]], tol, most)
        out = np.r_[a[:-1], b[:-1]]
        return out if len(out) <= most else _thin(p, 1.4 * tol, most, True)
    keep = np.zeros(len(p), bool)
    keep[[0, -1]] = True
    todo = [(0, len(p) - 1)]
    while todo:
        i, j = todo.pop()
        if j - i < 2:
            continue
        u = p[j] - p[i]
        q = p[i + 1:j] - p[i]
        t = np.clip(q @ u / max(float(u @ u), 1e-300), 0, 1)
        d = np.hypot(*(q - t[:, None] * u).T)
        k = int(d.argmax())
        if d[k] > tol:
            keep[i + 1 + k] = True
            todo += [(i, i + 1 + k), (i + 1 + k, j)]
    return p[keep] if keep.sum() <= most else _thin(p, 1.4 * tol, most)


def _outline(W, mask):
    """Round some cells and a little past their banks."""
    m = np.pad(ndimage.binary_dilation(mask, np.ones((3, 3)), iterations=2), 2)
    m = ndimage.binary_fill_holes(m)
    f = ndimage.gaussian_filter(m.astype(float), 1.0)
    rings = [q for q in link_segments(contour_segments(-f, -0.4, W.X[0] - 2 * W.d, W.Y[0] - 2 * W.d, W.d)) if len(q) > 3 and np.allclose(q[0], q[-1])]
    if not rings:
        return None
    area = [abs(float(np.sum(q[:-1, 0] * q[1:, 1] - q[1:, 0] * q[:-1, 1]))) for q in rings]
    q = rings[int(np.argmax(area))][:-1]
    return _thin(q, W.d, CORNERS, closed=True)


def _seeds(C, rows, doubts):
    """What regions are made round: lines across the channel (map plane), the width there, its row or doubt."""
    A, B = (lonlat_to_merc(p[:, 0], p[:, 1]) for p in (C.a, C.b)) if len(C) else (np.zeros((0, 2)),) * 2
    out = [(A[i], B[i], float(C.width[i]), int(i), -1) for i in rows]
    for j in doubts:
        q = C.doubts[j]
        p = lonlat_to_merc(q.path[:, 0], q.path[:, 1])
        out.append((p[0], p[-1], float(q.width), -1, int(j)))
    return out


def regions(C, dems, limit=LIMIT, reach=REACH, level=None):
    """The regions of a check: one for each flagged stretch, the worst first.  dems: the elevation models (with corrections, if there are any); reach: how many channel widths a region goes
    on past the flagged part.  Places where the elevation model seems wrong get one too."""
    level = C.level if level is None else level
    seeds = _seeds(C, flagged(C, limit), range(len(C.doubts)))
    if not seeds:
        return []
    mid = np.array([(a + b) / 2 for a, b, *_ in seeds])
    m = _metres(mid)
    R = np.array([(reach + 0.5) * s[2] for s in seeds])
    P = (mid - mid.mean(axis=0)) * m[:, None]
    pairs = cKDTree(P).query_pairs(2 * R.max(), output_type="ndarray") if len(P) > 1 else np.zeros((0, 2), int)
    pairs = pairs[np.hypot(*(P[pairs[:, 0]] - P[pairs[:, 1]]).T) < R[pairs[:, 0]] + R[pairs[:, 1]]] if len(pairs) else pairs
    n, lab = csgraph.connected_components(sparse.coo_matrix((np.ones(len(pairs)), pairs.T if len(pairs) else ([], [])), shape=(len(P),) * 2), directed=False)
    groups = [np.flatnonzero(lab == k) for k in range(n)]
    out = []
    while groups:
        _stop_check()
        g = groups.pop()
        w = float(np.median([seeds[i][2] for i in g]))
        q = P[g] - P[g].mean(axis=0)
        u = np.linalg.svd(q, full_matrices=False)[2][0] if len(g) > 2 else np.array([1.0, 0])
        if len(g) > 3 and np.ptp(q @ u) > max(LONG * w, 1500.0):          # too long to look at in one piece
            k = q @ u > np.median(q @ u)
            if k.any() and not k.all():
                groups += [g[k], g[~k]]
                continue
        out += _grow([seeds[i] for i in g], C, dems, level, reach)
    return sorted(out, key=lambda r: (min(r.worst, 0), -r.worst))


def _grow(seeds, C, dems, level, reach):
    """Regions of some seeds: the water within `reach` widths of them, along the water (not across land)."""
    ends = np.array([p for a, b, *_ in seeds for p in (a, b)])
    m = float(_metres(ends.mean(axis=0)[None])[0])
    R = np.array([reach * s[2] for s in seeds])
    pad = (R.max() + max(s[2] for s in seeds) + 6 * C.cell) / m
    shut = [C.doubts[s[4]].cut() for s in seeds if s[4] >= 0]
    W = _Window(corrected(dems, shut), ends.min(axis=0) - pad, ends.max(axis=0) + pad, level, C.cell)       # a closed channel is one place, on both sides of what closes it
    g, idx = W.graph(W.wet)
    n, near = g.shape[0], []
    at = []
    for k, (a, b, *_) in enumerate(seeds):
        t = np.linspace(0, 1, max(int(np.hypot(*(b - a)) / W.d) * 2, 8))[:, None]
        c = np.unique(idx[W.cell_of(a + t * (b - a))])
        at.append(c[c >= 0])
        near.append(np.c_[np.full(len(at[-1]), n), at[-1], np.full(len(at[-1]), R.max() - R[k] + 1e-6)])
    near = np.vstack(near)
    if not len(near):
        return []
    near = near[np.lexsort((near[:, 2], near[:, 1]))]
    near = near[np.r_[True, np.diff(near[:, 1]) > 0]]
    big = sparse.bmat([[g, None], [sparse.csr_matrix((near[:, 2], (np.zeros(len(near), int), near[:, 1].astype(int))), shape=(1, n)), sparse.csr_matrix((1, 1))]]).tocsr()
    d = csgraph.dijkstra(big, directed=False, indices=n, limit=R.max() + 1e-3)[:n]
    mask = np.zeros(W.wet.shape, bool)
    mask[W.wet] = np.isfinite(d)
    lab, k = ndimage.label(mask, np.ones((3, 3)))
    out = []
    for i in range(1, k + 1):
        one = lab == i
        mine = [s for s, c in zip(seeds, at) if len(c) and one[W.wet][c].any()]
        if not mine or one.sum() < 4:
            continue
        o = _outline(W, one)
        if o is None:
            continue
        rows = np.array([s[3] for s in mine if s[3] >= 0], int)
        c = C.change[rows]
        out.append(Region(_place(o), _place(W.axis(one)), float(np.median([s[2] for s in mine])), rows, [s[4] for s in mine if s[4] >= 0], float(c[np.argmax(np.abs(c))]) if len(c) else 0.0,
                          np.stack([C.a[rows], C.b[rows]], axis=1)[~C.doubted[rows]]))
    return out


def regrow(C, region, dems, reach, level=None):
    """A region of the same flagged stretch that goes on for another number of channel widths."""
    got = _grow(_seeds(C, region.rows, region.doubts), C, dems, C.level if level is None else level, reach)
    return max(got, key=lambda r: (len(r.rows) + len(r.doubts), _length(r.axis))) if got else None


def region_in(outline, dems, level=0.0, cell=None, width=None):
    """The region of an outline drawn by hand (longitude and latitude): the water in it, with its line along the channel.  None where it holds no water."""
    from .geodata import cell_size_m
    q = np.asarray(outline, float).reshape(-1, 2)
    p = lonlat_to_merc(q[:, 0], q[:, 1])
    cell = cell or min(cell_size_m(L) for L in [L for L in dems if not getattr(L, "correction", False)] or dems)
    d = 2 * cell / float(_metres(p.mean(axis=0)[None])[0])
    W = _Window(dems, p.min(axis=0) - d, p.max(axis=0) + d, level, cell)
    mask = W.wet & inpoly(np.c_[np.tile(W.X, len(W.Y)), np.repeat(W.Y, len(W.X))], ring_edges([p])).reshape(W.wet.shape)
    lab, k = ndimage.label(mask, np.ones((3, 3)))
    if not k:
        return None
    axis = W.axis(lab == 1 + int(np.argmax(np.bincount(lab.ravel())[1:])))
    if width is None:
        s = float((np.hypot(*np.diff(axis, axis=0).T)).sum()) * W.m
        width = float(mask.sum()) * W.c ** 2 / max(s, W.c)
    return Region(q, _place(axis), float(width))


# ----------------------------------------------------------------------------- how: the surface
@dataclass
class Fit:
    """What would be done in a region.  Nothing is changed until put()."""
    region: Region
    area: WA.WorkArea                                 # the part of the mesh that was worked on
    mesh: Mesh                                        # that part as it would be
    before: Conveyance                                # its cross-sections, all inside the region
    after: Conveyance
    ruled: int                                        # sides and nodes that the time step held back
    dt: float                                         # seconds: the largest time step its nodes allow
    options: dict = field(default_factory=dict)

    @property
    def n_old(self):
        return self.area.mesh.n_nodes

    @property
    def added(self):
        return np.arange(self.n_old, self.mesh.n_nodes)

    @property
    def by(self):
        """How much deeper each node would be, metres; a new one against the mesh as it is under it."""
        d, was = np.asarray(self.mesh.depth, float), np.asarray(self.area.mesh.depth, float)
        out = np.zeros(len(d))
        out[:self.n_old] = d[:self.n_old] - was
        if len(d) > self.n_old:
            from .conveyance import Locator
            e, w = Locator(self.area.mesh.xy[self.area.mesh.tri])(self.mesh.xy[self.n_old:])
            out[self.n_old:] = np.where(e >= 0, d[self.n_old:] - (was[self.area.mesh.tri[np.maximum(e, 0)]] * w).sum(axis=1), 0)
        return out

    @property
    def changed(self):
        return int((np.abs(self.by[:self.n_old]) > 1e-3).sum()) + len(self.added)

    def put(self, mesh):
        """The mesh with it."""
        return _put(mesh, [self])


def _touching(mesh):
    return lambda nodes: mesh.ring_elements(nodes, 1)


def _put(mesh, fits):
    """A mesh with several fits put into it.  They share no element."""
    fits = [f for f in fits if f.changed]
    if not fits:
        return mesh
    now, was = WA.own_copy(mesh), mesh.boundaries
    for f in fits:
        f.area.pieces = [(i, *_piece(was[i].nodes, now.boundaries[i].nodes, s, t)) for i, s, t in f.area.pieces]
        now, _ = WA.apply(now, WA.put_back(now, f.area, f.mesh))
    return Mesh(now.xy, now.tri, now.node_attrs, now.elem_attrs, now.boundaries, now.fixed, now.frozen, now.geographic, now.projection, now.title, now.constraints)


def _piece(was, now, s, t):
    """Where a piece of a boundary string lies after nodes were put into the string elsewhere."""
    if len(was) == len(now):
        return s, t
    a = np.flatnonzero(now == was[s])
    a = int(a[a >= s][0])
    return a, a + t - s


class _Surface:
    """The cells of the elevation model in a region, tied to the nodes of the mesh."""

    def __init__(self, P, h, mesh, M):
        from .conveyance import Locator
        e, w = Locator(M[mesh.tri])(P)
        k = e >= 0
        self.h = h[k]
        self.W = sparse.csr_matrix((w[k].ravel(), (np.repeat(np.arange(int(k.sum())), 3), mesh.tri[e[k]].ravel())), shape=(int(k.sum()), mesh.n_nodes))
        deep = np.zeros(mesh.n_elems)
        np.maximum.at(deep, e[k], self.h)
        self.deep = np.zeros(mesh.n_nodes)            # the deepest water in the elements of each node
        for c in range(3):
            np.maximum.at(self.deep, mesh.tri[:, c], deep)


def _solve(mesh, S, Q, base, free, taper, flow, deepest, most, pins, level, rounds=40):
    """Depths of all nodes: (depths, conveyance of the sections of S, how many nodes the time step stops).  Least squares (Gauss-Newton, between bounds) of: the surface against the
    cells Q, the conveyance of the sections, the differences of the change between neighbours, the change itself towards the ends (taper: 0 there, 1 inside) and the depths set by hand
    (pins: nodes, weights, depth)."""
    n = mesh.n_nodes
    wet = level + base                                # the water over each node
    K0 = S.carried(base[S.nodes])[0] if S is not None else np.zeros(0)
    idx = np.flatnonzero(free)
    if not len(idx):
        return base.copy(), K0, 0
    D = max(float(np.percentile(Q.h, 95)) if len(Q.h) else 1.0, 0.1)
    e = mesh.edges[free[mesh.edges].all(axis=1)]
    rows = np.arange(len(e))
    Dif = sparse.csr_matrix((np.r_[np.ones(len(e)), -np.ones(len(e))], (np.r_[rows, rows], e.T.ravel())), shape=(len(e), n))[:, idx]
    pinned = np.zeros(n, bool)
    Pin = np.zeros((len(pins), n))
    want = np.zeros(len(pins))
    for i, (v, w, d) in enumerate(pins):
        Pin[i, v] = w
        want[i] = d
        pinned[v] = True
    limit = np.minimum(deepest * np.maximum(Q.deep, 0), most)
    hi = np.where(pinned, np.inf, np.maximum(wet, limit))[idx]
    lo = np.where(pinned, 0.02 * D, SHALLOWEST * wet)[idx]
    unsure = S.C.doubted if S is not None else np.zeros(0, bool)
    if unsure.any():                                  # never less than now where the elevation model is in doubt
        t = np.asarray(S.touch[unsure].sum(axis=0)).ravel() > 0
        k = np.zeros(n, bool)
        k[S.nodes[t]] = True
        lo = np.where(k[idx] & ~pinned[idx], wet[idx], lo)
    ours = np.asarray(S.touch[:, pinned[S.nodes]].sum(axis=1)).ravel() > 0 if S is not None and pinned.any() else np.zeros(len(K0), bool)      # where a depth was set by hand, it counts and not the flow: else its neighbours would make up for it
    a = np.sqrt(np.array([(1 - flow) + 0.02, 3 * flow + 0.02, 0.10, 0.004, 0.5, 400.0]))
    fade = (1 - taper[idx]) / (taper[idx] + 0.03)
    nq, ns, ne, nf = max(len(Q.h), 1), max(len(K0), 1), max(len(e), 1), len(idx)
    x0 = wet[idx].astype(float)

    def residual(x):
        h = wet.astype(float).copy()
        h[idx] = x
        q = Q.W @ h
        r = [a[0] * (np.maximum(q, 0) - Q.h) / D / np.sqrt(nq)]
        J = [sparse.diags(a[0] * (q > 0) / D / np.sqrt(nq)) @ Q.W[:, idx]]
        K = K0
        if len(K0):
            K, G = S.carried(h[S.nodes] - level)
            u = np.maximum(K / np.maximum(S.want, 1e-9), 1e-4)
            c = u ** 0.6 - 1                          # as a share of the depth
            on = ~(unsure & (c > 0)) & ~ours
            r.append(a[1] * np.where(on, c, 0) / np.sqrt(ns))
            g = sparse.csr_matrix((np.ones(len(S.nodes)), (np.arange(len(S.nodes)), S.nodes)), shape=(len(S.nodes), n))
            J.append(sparse.diags(a[1] * on * 0.6 * np.maximum(u, 0.02) ** -0.4 / np.maximum(S.want, 1e-9) / np.sqrt(ns)) @ (G @ g)[:, idx])
        d = (x - x0) / D
        r += [a[2] * (Dif @ d) * np.sqrt(nf / ne) / np.sqrt(nf), a[3] * d / np.sqrt(nf), a[4] * fade * d / np.sqrt(nf)]
        J += [Dif * (a[2] / D / np.sqrt(ne)), sparse.identity(nf) * (a[3] / D / np.sqrt(nf)), sparse.diags(a[4] * fade / D / np.sqrt(nf))]
        if len(pins):
            r.append(a[5] * (Pin @ h - want) / D)
            J.append(sparse.csr_matrix(Pin[:, idx]) * (a[5] / D))
        r = np.concatenate(r)
        return float(r @ r), r, sparse.vstack(J).tocsr(), K
    x = np.clip(x0, lo, np.maximum(hi, lo))
    f, r, J, K = residual(x)
    damp = 1e-4
    for _ in range(rounds):
        grad = J.T @ r
        go = ~(((x <= lo + 1e-9) & (grad > 0)) | ((x >= hi - 1e-9) & (grad < 0)))
        if not go.any():
            break
        A = (J[:, go].T @ J[:, go]).tocsc()
        dg = A.diagonal()
        d = np.zeros(nf)
        d[go] = spsolve(A + sparse.diags(damp * np.maximum(dg, dg.max() * 1e-6)), -grad[go])
        y = np.clip(x + d, lo, np.maximum(hi, lo))
        f1, r1, J1, K1 = residual(y)
        if f1 < f:
            done = f - f1 < 1e-5 * f and np.abs(y - x).max() < 1e-3 * D
            x, f, r, J, K, damp = y, f1, r1, J1, K1, max(damp / 5, 1e-7)
            if done:
                break
        else:
            damp *= 10
            if damp > 1e4:
                break
    out = base.copy()
    out[idx] = x - level
    held = (most[idx] < deepest * Q.deep[idx]) & (x >= 0.995 * most[idx]) & ~pinned[idx]
    return out, K, int(held.sum())


class Finder:
    """The nodes and elements of a mesh in the map plane, for looking up many regions."""

    def __init__(self, mesh, place=None):
        self.M = M = lonlat_to_merc(*(mesh.xy if place is None else place(mesh.xy)).T)
        c = [M.take(mesh.tri[:, k], axis=0) for k in range(3)]
        self.lo, self.hi = np.minimum(np.minimum(c[0], c[1]), c[2]), np.maximum(np.maximum(c[0], c[1]), c[2])
        self.whole = self.hi[:, 0] - self.lo[:, 0] < 0.5        # not across the edge of the map

    def nodes(self, lo, hi):
        k = np.flatnonzero((self.M[:, 1] >= lo[1]) & (self.M[:, 1] <= hi[1]))
        return k[(self.M[k, 0] >= lo[0]) & (self.M[k, 0] <= hi[0])]

    def elements(self, lo, hi):
        k = np.flatnonzero((self.lo[:, 1] <= hi[1]) & (self.hi[:, 1] >= lo[1]))
        return k[(self.lo[k, 0] <= hi[0]) & (self.hi[k, 0] >= lo[0]) & self.whole[k]]


def area_of(mesh, region, place=None, finder=None):
    """The part of a mesh that a region needs: every element with a node or water of the region in it, and two rings that do not change.  None where there is no mesh."""
    from .conveyance import Locator
    finder = finder or Finder(mesh, place)
    M = finder.M
    p = lonlat_to_merc(region.outline[:, 0], region.outline[:, 1])
    lo, hi = p.min(axis=0), p.max(axis=0)
    near = finder.nodes(lo, hi)
    ins = near[inpoly(M[near], ring_edges([p]))] if len(near) else near
    core = mesh.ring_elements(ins, 1) if len(ins) else np.zeros(0, np.int64)
    # elements wider than the channel may have no node in it
    box = finder.elements(lo, hi)
    if not len(box):
        return None
    q = lonlat_to_merc(region.axis[:, 0], region.axis[:, 1])
    g = np.linspace(0, 1, 40)
    G = lo + np.c_[np.tile(g, 40), np.repeat(g, 40)] * (hi - lo)
    pts = [G[inpoly(G, ring_edges([p]))]] + [a + g[:, None] * (b - a) for a, b in zip(q[:-1], q[1:])] + [a + g[:, None] * (b - a) for a, b in zip(p, np.roll(p, -1, axis=0))]
    e = Locator(M[mesh.tri[box]])(np.vstack(pts))[0]
    core = np.union1d(core, box[np.unique(e[e >= 0])])
    return WA.take(mesh, core, _touching(mesh)) if len(core) else None


def fit(mesh: Mesh, dems, region: Region, *, level=0.0, limit=LIMIT, flow=FLOW, deepest=DEEPEST, add=True, step=None, shortest=None, widest=WIDEST, place=None, pins=(), right=(), cuts=(), area=None):
    """Work out the depths of a region (and the nodes it needs) without changing the mesh: a Fit, or None where the mesh has nothing there.

    flow: 0 follows the elevation model as closely as the elements can, 1 matches the conveyance of the cross-sections, and most is had in between; deepest: no node is made deeper than this
    many times the deepest water in its elements; add: nodes too, where depths are not enough; step: seconds, a time step that is kept (default: the largest the mesh allows now; 0: any);
    shortest: metres, of the sides that new nodes leave (default the elevation model's cells); pins: depths set by hand, (longitude, latitude, metres below the level);
    cuts: corrections that are in dems but not in the mesh's depths yet: its nodes there start from them; right: as for check; place(positions): longitude and latitude, for a mesh in another coordinate system."""
    from .conveyance import Locator
    from .geodata import cell_size_m
    if mesh.depth is None or not np.any(mesh.depth):
        raise ValueError("matching the channels changes the depths: interpolate the depths first")
    if not deepest >= 1:
        raise ValueError("the deepest a node may go must be at least 1 times the channel's deepest point")
    if not 0 <= flow <= 1:
        raise ValueError("flow is between 0 (follow the elevation model) and 1 (match the conveyance)")
    if place is None:
        if not mesh.geographic:
            raise ValueError("comparing with an elevation model needs the mesh in longitude and latitude: project it first")
        place = lambda xy: np.asarray(xy, float)
    dems = list(dems)
    step = steps(mesh).now if step is None else float(step)
    area = area_of(mesh, region, place) if area is None else area
    if area is None:
        return None
    sub = area.mesh
    cell = min(cell_size_m(L) for L in [L for L in dems if not getattr(L, "correction", False)] or dems)
    shortest = float(shortest) if shortest else float(cell)
    ring = lonlat_to_merc(region.outline[:, 0], region.outline[:, 1])
    edges = ring_edges([ring])
    W = _Window(dems, ring.min(axis=0) - 3 * cell / _metres(ring[:1])[0], ring.max(axis=0) + 3 * cell / _metres(ring[:1])[0], level, cell)
    G = np.c_[np.tile(W.X, len(W.Y)), np.repeat(W.Y, len(W.X))]
    mask = W.wet & inpoly(G, edges).reshape(W.wet.shape)
    P, h = G[mask.ravel()], W.h[mask]
    open_ = G[(ndimage.binary_dilation(mask, np.ones((3, 3))) & W.wet & ~mask).ravel()]            # where its water goes on
    box = [*_place(ring.min(axis=0)[None])[0], *_place(ring.max(axis=0)[None])[0]]
    inside = lambda q: inpoly(lonlat_to_merc(q[:, 0], q[:, 1]), edges)

    lines = np.asarray(region.lines, float).reshape(-1, 2, 2)
    lines = lines[inside(lines.mean(axis=1))] if len(lines) else lines
    heads = {}                                        # for each spacing, places at the head of a creek where no section goes, so that one goes beside them

    def look(m, closer):
        known = closer in heads
        gone = heads.setdefault(closer, [])
        away = lambda q: inside(q) & ((cKDTree(np.vstack(gone)).query(lonlat_to_merc(q[:, 0], q[:, 1]))[0] * W.m > 0.75 * cell) if gone else True)
        try:
            for _ in range(1 if known else 12):
                C = check(m, dems, box=box, level=level, widest=widest, lonlat=place(m.xy), wanted=away, right=right, closer=closer)
                if not len(C):
                    return C
                tip = (C.conv_model < TIP * np.median(C.conv_model)) & ~C.doubted
                if known or not tip.any():
                    break
                gone.append(lonlat_to_merc(*((C.a + C.b) / 2)[tip].T))
            usual = np.median(C.conv_model)
            C = C.pick(~tip) if tip.any() else C
            C = C.with_lines(lines, m, dems, place(m.xy)) if len(lines) else C
            return C.pick((C.conv_model >= TIP * usual) | C.doubted)
        except ValueError:                            # none of the mesh, or of the elevation model, is there
            return Conveyance(level=level)
    was = look(sub, closer=0.5)                       # twice as many as the check of the whole mesh has: this is a close look
    across = float(np.percentile(np.maximum(was.across, 1.4), 90)) if len(was) else 2.0
    fine = look(sub, closer=min(max(0.7 / across, 0.05), 1.0))
    now, ruled, n0 = lay(sub, cuts, place)[0] if len(cuts) else sub, 0, sub.n_nodes
    base = np.array(now.depth, float)
    for turn in range(ROUNDS + 1):
        _stop_check()
        M = lonlat_to_merc(*place(now.xy).T)
        held, Q = _held(now), _Surface(P, h, now, M)
        S = _Sections(fine, now, M, dems) if len(fine) else None
        free = inpoly(M, edges) & (level + base > BANK * Q.deep) & (level + base > 0) & ~held & (Q.deep > 0)
        reach = min(1.0 * region.width, 0.25 * _length(region.axis))
        taper = np.clip(cKDTree(open_).query(M)[0] * W.m / max(reach, 1e-9), 0, 1) if len(open_) else np.ones(len(M))
        hands = []
        if len(pins):
            q = lonlat_to_merc(*np.asarray(pins, float)[:, :2].T)
            e, w = Locator(M[now.tri])(q)
            for i in np.flatnonzero(e >= 0):
                v = now.tri[e[i]]
                hands.append((v, w[i], float(pins[i][2])))
                free[v[(w[i] > 0.05) & ~held[v] & (level + base[v] > 0)]] = True
        d, K, stopped = _solve(now, S, Q, base, free, taper, float(flow), deepest, _depth_within(step, node_min_edge(now)), hands, level)
        if S is None or turn == ROUNDS or not add:
            break
        short = K < (1 - 0.9 * limit / 100) * S.want  # with something in hand
        if not short.any():
            break
        i, j = np.nonzero((S.hd > 0) & (S.at >= 0) & short[:, None])
        now = now.with_positions(now.xy, {**now.node_attrs, "depth": base})
        s, t, ruled = _hiding(now, S.at[i, j], fine.width[i], place, dems, level, shortest, held, step)
        if not len(s):
            break
        now, k, more = _add(now, s, t, step, place, dems)
        ruled += more
        if not k:
            break
        base = np.array(now.depth, float)
    attrs = {**now.node_attrs, "depth": d}
    if WA.WORK_ATTR in attrs:
        attrs[WA.WORK_ATTR] = attrs[WA.WORK_ATTR].copy()
        attrs[WA.WORK_ATTR][n0:] = 0
    out = now.with_positions(now.xy, attrs)
    core = np.unique(out.tri[~out.frozen])
    after = look(out, closer=0.5)
    return Fit(region, area, out, was, after, ruled + stopped, float(steps(out).node[core].min()),
               {"flow": flow, "deepest": deepest, "add": bool(add), "pins": [list(map(float, p)) for p in pins]})


def _length(line):
    p = lonlat_to_merc(line[:, 0], line[:, 1])
    return float(np.hypot(*np.diff(p, axis=0).T).sum() * _metres(p.mean(axis=0)[None])[0])


def profile(F, dems, level=0.0, place=None, n=241):
    """Along the middle of a region: distance (metres), place (map plane), and the elevation of the model, of the mesh as it is and as it would be."""
    from .conveyance import Locator
    place = place or (lambda xy: np.asarray(xy, float))
    q = lonlat_to_merc(F.region.axis[:, 0], F.region.axis[:, 1])
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    t = np.linspace(0, s[-1], n)
    p = np.c_[np.interp(t, s, q[:, 0]), np.interp(t, s, q[:, 1])]
    return t * float(_metres(q.mean(axis=0)[None])[0]), p, elevations(dems, _place(p)), *(_read(m, p, place) for m in (F.area.mesh, F.mesh))


def _read(mesh, p, place):
    from .conveyance import Locator
    e, w = Locator(lonlat_to_merc(*place(mesh.xy).T)[mesh.tri])(p)
    z = -(np.asarray(mesh.depth, float)[mesh.tri[np.maximum(e, 0)]] * w).sum(axis=1)
    return np.where(e >= 0, z, np.nan)


# ----------------------------------------------------------------------------- helpers of the nodes that are added
def _hiding(mesh, elems, width, place, dems, level, shortest, held, step=0.0):
    """Sides of some elements under which the elevation model has water that the mesh has not: (rows of mesh.edges, where along them, how many more the time step rules out).
    width: metres, of the channel at each of the elements; shortest: metres that each half must have at least; step: seconds, a time step that the halves must allow."""
    from .quality import edge_lengths
    s = np.unique(mesh.elem_edge[np.unique(elems)])
    s = s[(mesh.edge_count[s] <= 2) & ~np.isin(s, mesh.elem_edge[mesh.frozen])]
    e = mesh.edges[s]
    L = edge_lengths(mesh)[s]
    wide = np.zeros(mesh.n_elems)
    np.maximum.at(wide, elems, width)
    shortest = np.maximum(shortest, wide[np.maximum(mesh.edge_elems[s], 0)].max(axis=1) / ACROSS)
    k = (L >= 2 * shortest) & ~(held[e].all(axis=1))
    s, e, L, shortest = s[k], e[k], L[k], shortest[k]
    if not len(s):
        return s, np.zeros(0), 0
    t = np.linspace(0, 1, 33)[1:-1]
    a, b = mesh.xy[e[:, 0]], mesh.xy[e[:, 1]]
    q = a[:, None] + t[None, :, None] * (b - a)[:, None]
    z = elevations(dems, place(q.reshape(-1, 2))).reshape(len(s), -1)
    hd = np.nan_to_num(np.maximum(level - z, 0))
    d = level + np.asarray(mesh.depth, float)[e]
    hm = np.maximum(d[:, :1] + t * (d[:, 1:] - d[:, :1]), 0)
    miss = np.maximum(hd - hm, 0)
    part = miss.sum(axis=1) / np.maximum(hd.sum(axis=1), 1e-12)
    need = np.maximum(shortest, _side_for(step, hd.max(axis=1)))
    edge = np.maximum(NEAREST, np.minimum(need / L, 0.5))[:, None]
    may = (t >= edge - 1e-9) & (t <= 1 - edge + 1e-9)
    m = np.where(may, miss, 0)
    top = m.max(axis=1)
    w = np.where(m >= 0.9 * top[:, None], 1.0, 0.0) * (top[:, None] > 0)
    at = (w * t).sum(axis=1) / np.maximum(w.sum(axis=1), 1)
    i = np.abs(t - at[:, None]).argmin(axis=1)
    at, top = t[i], m[np.arange(len(s)), i]            # two hollows: the middle between them may be dry
    k = (part > HIDDEN) & (top > 0.1 * np.maximum(hd.max(axis=1), 1e-9)) & (top > 0.05)
    fits = np.minimum(at, 1 - at) * L >= 0.999 * need
    return s[k & fits], at[k & fits], int((k & ~fits).sum())


def _side_for(step, depth):
    """Metres a side must have to allow a time step in water of some depth (as timestep.py)."""
    h = np.maximum(depth, 1.0)
    return step * (np.sqrt(9.81 * h) + np.sqrt(9.81 / h)) / TS_LIMIT


def _depth_within(step, side):
    """The other way round: the deepest water in which a side allows a time step (at least 1 m: the check counts less as 1)."""
    if not step > 0:
        return np.full(np.shape(side), np.inf)
    u = np.maximum(side * TS_LIMIT / (step * np.sqrt(9.81)), 2.0)
    return ((u + np.sqrt(u * u - 4)) / 2) ** 2


def _add(mesh, sides, at, step, place, dems):
    """Nodes on sides, but for those that would lower the time step below `step`: (mesh, how many nodes, how many left out)."""
    out, n = 0, mesh.n_nodes
    slow_at = lambda m: _side_for(step, np.asarray(m.depth, float)) > 1.001 * node_min_edge(m)
    before = slow_at(mesh)
    while len(sides):
        _stop_check()
        new, _, k = split_sides(mesh, sides, at)
        fresh = n + np.arange(k)
        new = _even(new.oriented(), fresh, place, dems)
        slow = np.flatnonzero(slow_at(new) & ~np.r_[before, np.zeros(k, bool)])
        if not len(slow):
            return new, k, out
        go = np.unique(new.tri[new.ring_elements(slow, 1)])       # the new nodes at or beside a slow one
        go = go[go >= n]
        if not len(go):
            return mesh, 0, out + k
        go = go[np.argsort(node_min_edge(new)[go], kind="stable")][:(len(go) + 1) // 2] - n        # one of two too close together may stay: half of them at a time
        out += len(go)
        sides, at = np.delete(sides, go), np.delete(at, go)
    return mesh, 0, out


def _even(mesh, new, place, dems):
    """Better shapes round the new nodes: turned sides and small moves of the new nodes themselves, which then read their depth again."""
    from .operators import flip_around, hill_climb_smooth
    mesh, _, _ = flip_around(mesh, new)
    may = np.zeros(mesh.n_nodes, bool)
    may[new] = True
    may &= ~mesh.fixed
    if may.any():
        around = mesh.ring_elements(np.flatnonzero(may), 1)
        sub, es, nidx = mesh.local_submesh(around)
        may_sub = may[nidx] & ~sub.boundary_nodes | (may[nidx] & ~mesh.boundary_nodes[nidx] & np.isin(nidx, np.unique(mesh.tri[around])))
        r = hill_climb_smooth(sub, passes=4, region=may_sub, max_move=0.25)
        if r.changed:
            xy, depth = mesh.xy.copy(), np.array(mesh.depth, float)
            xy[nidx[may_sub]] = r.mesh.xy[may_sub]
            attrs = dict(mesh.node_attrs)
            attrs["depth"] = depth
            mesh = mesh.with_positions(xy, attrs)
    z = elevations(dems, place(mesh.xy[new]))
    ok = np.isfinite(z)
    d = np.array(mesh.depth, float)
    d[new[ok]] = -z[ok]
    mesh.node_attrs["depth"] = d
    return mesh


# ----------------------------------------------------------------------------- everything at once
def carry(mesh: Mesh, dems, C=None, *, level=0.0, limit=LIMIT, widest=WIDEST, flow=FLOW, deepest=DEEPEST, add=True, shortest=None, step=None, reach=REACH, lines=None, box=None, wanted=None, right=(),
          place=None, only=None):
    """Make the channels of a mesh carry what they do in the elevation models: a fit for every flagged region, put into the mesh.

    C: the check of this mesh (conveyance.check), if there is one already; level, widest, lines, box, wanted, right: as there; limit: percent of the conveyance that is let be; flow, deepest,
    add, shortest, step, place: as for fit; reach: as for regions; only: regions to work on, each a Region or (Region, options for fit), instead of all that are flagged.
    Returns an OpResult; info: message, before and after (Conveyance), regions (how many), left (what is still flagged: dictionaries with at, change, why), nodes (changed: rows, was, now),
    added (rows), dt (largest time step before and after, seconds), fits (each Fit)."""
    if mesh.depth is None or not np.any(mesh.depth):
        raise ValueError("matching the channels changes the depths: interpolate the depths first")
    if not limit > 0:
        raise ValueError("the limit must be more than zero")
    if not deepest >= 1:
        raise ValueError("the deepest a node may go must be at least 1 times the channel's deepest point")
    if place is None:
        if not mesh.geographic:
            raise ValueError("comparing with an elevation model needs the mesh in longitude and latitude: project it first")
        place = lambda xy: np.asarray(xy, float)
    dems = list(dems)
    look = lambda m: check(m, dems, lonlat=place(m.xy), level=level, widest=widest, lines=lines, box=box, wanted=wanted, right=right)
    was = look(mesh) if C is None else C
    bad = flagged(was, limit)
    info = {"before": was, "after": was, "regions": 0, "left": [], "nodes": (np.zeros(0, int), np.zeros(0), np.zeros(0)), "added": np.zeros(0, int), "dt": (None, None), "fits": [], "message": "No channel is flagged: nothing to change."}
    if only is None:
        todo = [(r, {}) for r in regions(was, dems, limit, reach, level) if len(r.rows)]
    else:
        todo = [r if isinstance(r, tuple) else (r, {}) for r in only]
    if not todo:
        return OpResult(mesh, "carry", 0, info)
    a = steps(mesh).now
    opt = dict(level=level, limit=limit, step=a if step is None else step, widest=widest, flow=flow, deepest=deepest, add=add, shortest=shortest, right=right, place=place)
    now, ruled, info["regions"] = mesh, 0, len(todo)
    while todo:                                       # as many at a time as share no element
        finder, used, fits, later = Finder(now, place), np.zeros(now.n_elems, bool), [], []
        for r, o in todo:
            _stop_check()
            A = area_of(now, r, place, finder)
            if A is None:
                continue
            if used[A.elems].any():
                later.append((r, o))
                continue
            used[A.elems] = True
            f = fit(now, dems, r, area=A, **{**opt, **o})
            if f is not None:
                ruled += f.ruled
                fits.append(f)
                info["fits"].append(f)
        now, todo = _put(now, fits), later
    n0 = mesh.n_nodes
    moved = np.flatnonzero(np.abs(now.depth[:n0] - mesh.depth) > 1e-3)
    added = np.arange(n0, now.n_nodes)
    if not len(moved) and not len(added):
        info["message"] = "Nothing could be changed" + (": " + _why(mesh, was, bad, limit, shortest or was.cell, add, ruled) if len(bad) else ".")
        return OpResult(mesh, "carry", 0, info)
    new, b = look(now), steps(now).now
    still = flagged(new, limit)
    still = still[np.argsort(-np.abs(new.change[still]), kind="stable")]
    info.update(after=new, nodes=(moved, np.asarray(mesh.depth, float)[moved], now.depth[moved]), added=added, dt=(a, b),
                left=[{"at": ((new.a[i] + new.b[i]) / 2).tolist(), "change": float(new.change[i]), "why": _reason(new, i, shortest or new.cell, add, ruled)} for i in still])
    info["message"] = _say(was, new, bad, still, now.depth[moved] - np.asarray(mesh.depth, float)[moved], len(added), a, b, limit, step)
    return OpResult(now, "carry", len(moved) + len(added), info)


def _reason(C, i, shortest, add, ruled):
    p = (C.a + C.b) / 2
    near = np.argsort(np.hypot(*((p - p[i]) * [math.cos(math.radians(p[i, 1])), 1]).T), kind="stable")[1:7]
    if len(near) and C.conv_model[i] < TIP * np.median(C.conv_model[near]):
        return "the head of a creek, where next to nothing flows"
    if C.change[i] > 0:
        return "too coarse there: its nodes serve the places beside it too"
    if C.outside[i] > 10:
        return f"{C.outside[i]:.0f}% of it lies outside the mesh"
    if C.width[i] < 2 * shortest:
        return f"too narrow for sides of {shortest:,.0f} m"
    if ruled:
        return "it needs shorter sides than the time step allows"
    return "the nodes are as deep as allowed" if add else "it needs more nodes across"


def _why(mesh, C, bad, limit, shortest, add, ruled):
    w = sorted({_reason(C, i, shortest, add, ruled) for i in bad})
    return "; ".join(w) + "."


def _say(was, now, bad, still, change, added, a, b, limit, step=None):
    s = lambda n, one, many=None: f"{n:,} {one if n == 1 else many or one + 's'}"
    lost = lambda C: max(0.0, -float(C.change.min())) if len(C) else 0.0
    m = f"{s(len(bad), 'flagged section')} before, {len(still):,} after; the largest loss was {lost(was):.0f}% and is {lost(now):.0f}%. "
    deeper, up = change[change > 0], -change[change < 0]
    bits = ([f"{s(len(deeper), 'node')} deeper (by {np.median(deeper):.1f} m, at most {deeper.max():.1f} m)"] if len(deeper) else []) + \
           ([f"{s(len(up), 'node')} shallower (by {np.median(up):.1f} m, at most {up.max():.1f} m)"] if len(up) else []) + ([f"{s(added, 'node')} added"] if added else [])
    m += ", ".join(bits) + ". "
    if step != 0:                                     # (0: it did not matter)
        m += f"Time step {a:.3g} s, as before." if abs(b / a - 1) < 0.005 else f"The mesh allows a time step of {b:.3g} s (was {a:.3g} s)."
    if now.doubts:
        m += f" The elevation model itself seems wrong at {s(len(now.doubts), 'place')}: settle {'it' if len(now.doubts) == 1 else 'them'} and match again."
    return m
