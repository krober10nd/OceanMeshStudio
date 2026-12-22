"""Triangular mesh container with cached topology.

A `Mesh` holds node coordinates, element connectivity, node and element attributes (depth, materials, ...)
and optional boundary strings (for example ADCIRC open and land boundaries).  Every topological quantity
(edges, element neighbours, valence, boundary) is computed lazily with vectorized numpy and cached; a mesh is
treated as immutable, and operators return a new mesh through `Mesh.derive`, which carries attributes and
boundary strings across node and element changes.

Coordinates may be geographic (longitude, latitude in degrees) or planar.  Geometric work is done on a planar
copy (`Mesh.planar()`), made with a spherical transverse Mercator projection centred on the mesh.  That
projection is conformal, so element angles and local area ratios are kept; `Mesh.native()` maps a planar mesh
back and restores unmoved nodes to their exact original coordinates.

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import sparse

from . import parallel as par
from .cancel import unbroken as _unbroken

EARTH_RADIUS = 6378137.0
WORK_ATTR = "_work"       # node attribute of a work area: 1 + the node's number in the full mesh, 0 for new nodes
ORIGIN_ATTR = "_origin"   # node attribute: index of the node in the mesh the planar copy was made from
INTERFACE_ATTR = "_interface"   # node attribute of patches: node also belongs to elements outside the patch


# ----------------------------------------------------------------------------- projection
@dataclass(frozen=True)
class TransverseMercator:
    """Spherical transverse Mercator about central longitude lon0 (conformal)."""
    lon0: float

    @staticmethod
    def centred_on(lon):
        r = np.radians(np.asarray(lon, float))
        return TransverseMercator(math.degrees(math.atan2(np.sin(r).mean(), np.cos(r).mean())))

    def forward(self, lon, lat):
        dl = np.radians((np.asarray(lon) - self.lon0 + 180.0) % 360.0 - 180.0)
        la = np.radians(lat)
        b = np.clip(np.cos(la) * np.sin(dl), -0.999999999, 0.999999999)
        return np.c_[EARTH_RADIUS * np.arctanh(b), EARTH_RADIUS * np.arctan2(np.tan(la), np.cos(dl))]

    def inverse(self, x, y, lon_ref=None):
        xr, yr = np.asarray(x) / EARTH_RADIUS, np.asarray(y) / EARTH_RADIUS
        lat = np.degrees(np.arcsin(np.sin(yr) / np.cosh(xr)))
        lon = self.lon0 + np.degrees(np.arctan2(np.sinh(xr), np.cos(yr)))
        if lon_ref is not None:          # keep longitudes in the same 360-degree range as the reference
            lon = lon_ref + (lon - lon_ref + 180.0) % 360.0 - 180.0
        return np.c_[lon, lat]


    def scale(self, P):
        """How much the plane stretches lengths at points of it."""
        return np.cosh(np.asarray(P)[..., 0] / EARTH_RADIUS)


@dataclass(frozen=True)
class PolarStereographic:
    """The sphere on a plane that touches it at a pole (conformal, true there).  The other pole is the one place it cannot show,
    so a mesh of the whole ocean fits on the North Pole's plane: the South Pole is on land."""
    south: bool = False
    lon0: float = 0.0

    def forward(self, lon, lat):
        s = -1.0 if self.south else 1.0
        la = np.radians(np.clip(s * np.asarray(lat, float), -89.9999, 90.0))
        r = 2 * EARTH_RADIUS * np.tan(np.pi / 4 - la / 2)
        lo = np.radians(np.asarray(lon, float))
        return np.c_[r * np.sin(lo), -s * r * np.cos(lo)]

    def inverse(self, x, y, lon_ref=None):
        s = -1.0 if self.south else 1.0
        x, y = np.asarray(x, float), np.asarray(y, float)
        lat = s * (90.0 - np.degrees(2 * np.arctan(np.hypot(x, y) / (2 * EARTH_RADIUS))))
        lon = np.degrees(np.arctan2(x, -s * y))
        if lon_ref is not None:
            lon = lon_ref + (lon - lon_ref + 180.0) % 360.0 - 180.0
        return np.c_[lon, lat]

    def scale(self, P):
        P = np.asarray(P)
        return 1.0 + (P[..., 0] ** 2 + P[..., 1] ** 2) / (4 * EARTH_RADIUS ** 2)


@dataclass(frozen=True)
class Stereographic:
    """The sphere on a plane that touches it at any place (conformal, true there), y to the north."""
    lon0: float
    lat0: float
    middle: float = 0.0                       # longitudes given back lie within half a turn of this

    def forward(self, lon, lat):
        dl, la, l0 = np.radians(np.asarray(lon, float) - self.lon0), np.radians(np.asarray(lat, float)), math.radians(self.lat0)
        c = np.maximum(1 + math.sin(l0) * np.sin(la) + math.cos(l0) * np.cos(la) * np.cos(dl), 1e-12)
        out = np.c_[2 * EARTH_RADIUS * np.cos(la) * np.sin(dl) / c,
                    2 * EARTH_RADIUS * (math.cos(l0) * np.sin(la) - math.sin(l0) * np.cos(la) * np.cos(dl)) / c]
        out[np.atleast_1d(c) < 1e-9] = (1e13, 0.0)                # the one place it cannot show: far away
        return out

    def inverse(self, x, y, lon_ref=None):
        x, y, l0 = np.asarray(x, float), np.asarray(y, float), math.radians(self.lat0)
        r = np.hypot(x, y)
        c = 2 * np.arctan(r / (2 * EARTH_RADIUS))
        s = np.where(r > 0, np.sin(c) / np.maximum(r, 1e-300), 1 / EARTH_RADIUS)
        lat = np.degrees(np.arcsin(np.clip(np.cos(c) * math.sin(l0) + y * s * math.cos(l0), -1, 1)))
        lon = self.lon0 + np.degrees(np.arctan2(x * s, math.cos(l0) * np.cos(c) - y * s * math.sin(l0)))
        ref = self.middle if lon_ref is None else lon_ref
        return np.c_[ref + (lon - ref + 180.0) % 360.0 - 180.0, lat]

    def scale(self, P):
        P = np.asarray(P)
        return 1.0 + (P[..., 0] ** 2 + P[..., 1] ** 2) / (4 * EARTH_RADIUS ** 2)


def plane_for(xy):
    """The plane to work on for longitude/latitude points: transverse Mercator about their middle, or, for points that go more than
    a third of the way round the globe, the plane of the pole they are nearer to."""
    xy = np.asarray(xy, float)
    if len(xy) and np.ptp(xy[:, 0]) > 120:
        full = np.bincount(np.floor(xy[:, 0] % 360.0).astype(int) % 360, minlength=360) > 0
        at = np.flatnonzero(full)
        gap = np.diff(np.r_[at, at[0] + 360]).max()
        if 360 - gap > 120:
            return PolarStereographic(bool(xy[:, 1].max() < -xy[:, 1].min()))
    return TransverseMercator.centred_on(xy[:, 0] if len(xy) else np.zeros(1))


def across(lon):
    """Longitudes of elements (m, 3) with those on the far side of the 180 degree meridian moved round, so that the corners of
    each lie together."""
    lon = np.asarray(lon, float)
    far = lon.max(axis=1) - lon.min(axis=1) > 180.0
    if not far.any():
        return lon
    lon = lon.copy()
    w = lon[far]
    lon[far] = np.where(w < 0, w + 360.0, w) if w.min() < 0 else np.where(w < 180, w + 360.0, w)
    return lon


def haversine(lon1, lat1, lon2, lat2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp, dl = p2 - p1, np.radians(lon2 - lon1)
    a = np.sin(dp / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * EARTH_RADIUS * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def _index_dtype(n):
    """Smallest safe integer type for indices up to n (topology arrays are stored compactly)."""
    return np.int32 if n < 2_000_000_000 else np.int64


def looks_geographic(xy) -> bool:
    if len(xy) == 0:
        return False
    return bool(np.all(np.abs(xy[:, 0]) <= 360.0) and np.all(np.abs(xy[:, 1]) <= 90.0))


# ----------------------------------------------------------------------------- boundary strings
@dataclass
class BoundaryString:
    """An ordered list of nodes along a boundary (ADCIRC open or land boundary, or an SMS node string)."""
    kind: str                       # 'open', 'land' or 'nodestring'
    nodes: np.ndarray               # zero-based node indices
    ibtype: int | None = None       # ADCIRC boundary type (land) or open boundary type, if given
    extra: list | None = None       # per-node trailing columns kept as text (weir pairs, barrier heights)
    back: np.ndarray | None = None  # weir back-face nodes paired with `nodes` (ADCIRC types 4, 24, 5, 25)
    flow: dict | None = None        # a river's discharge (rivers.make_flow); never changed in place
    tag: int | None = None          # in a work area: which piece of the full mesh's strings this is

    def copy(self):
        return BoundaryString(self.kind, self.nodes.copy(), self.ibtype, None if self.extra is None else list(self.extra),
                              flow=self.flow, tag=self.tag, back=None if self.back is None else self.back.copy())

    def all_nodes(self):
        return self.nodes if self.back is None else np.r_[self.nodes, self.back]


# ----------------------------------------------------------------------------- mesh
@dataclass(eq=False)
class Mesh:
    xy: np.ndarray                                  # (n, 2) float
    tri: np.ndarray                                 # (m, 3) int, zero based
    node_attrs: dict = field(default_factory=dict)  # name -> (n,) or (n, k) arrays; 'depth' is depth (positive down)
    elem_attrs: dict = field(default_factory=dict)  # name -> (m,) arrays, e.g. 'material'
    boundaries: list = field(default_factory=list)  # BoundaryString
    fixed: np.ndarray | None = None                 # (n,) bool, user-fixed nodes (never moved or removed)
    frozen: np.ndarray | None = None                # (m,) bool, elements no operator may change (patch halos)
    geographic: bool | None = None
    projection: TransverseMercator | None = None    # set on planar copies made from geographic meshes
    title: str = "mesh"
    constraints: np.ndarray | None = None           # (k, 2) node pairs that must stay element edges

    def __post_init__(self):
        self.xy = np.ascontiguousarray(self.xy, dtype=float)[:, :2]
        self.tri = np.ascontiguousarray(self.tri, dtype=np.int64).reshape(-1, 3)
        if self.geographic is None:
            self.geographic = looks_geographic(self.xy) and self.projection is None
        n, m = len(self.xy), len(self.tri)
        self.fixed = np.zeros(n, bool) if self.fixed is None else np.asarray(self.fixed, bool)
        self.frozen = np.zeros(m, bool) if self.frozen is None else np.asarray(self.frozen, bool)
        c = np.zeros((0, 2), np.int64) if self.constraints is None else np.asarray(self.constraints, np.int64).reshape(-1, 2)
        if len(c):
            c = np.sort(c, axis=1)
            c = c[(c[:, 0] >= 0) & (c[:, 1] < n) & (c[:, 0] != c[:, 1])]
            c = np.unique(c, axis=0) if len(c) else c
        self.constraints = c
        if len(c) and not self.fixed[c.ravel()].all():       # constraint nodes are never moved or removed
            self.fixed = self.fixed.copy()
            self.fixed[c.ravel()] = True
        for k, v in list(self.node_attrs.items()):
            self.node_attrs[k] = np.asarray(v)
            if len(self.node_attrs[k]) != n:
                raise ValueError(f"node attribute {k!r} has {len(v)} rows, mesh has {n} nodes")
        for k, v in list(self.elem_attrs.items()):
            self.elem_attrs[k] = np.asarray(v)
            if len(self.elem_attrs[k]) != m:
                raise ValueError(f"element attribute {k!r} has {len(v)} rows, mesh has {m} elements")
        self._cache = {}

    def __getstate__(self):                                      # sent to a helper program (crew.py): without what can be made again
        return {**{k: v for k, v in self.__dict__.items() if k != "near"}, "_cache": {}}

    # -- basic properties
    @property
    def n_nodes(self):
        return len(self.xy)

    @property
    def n_elems(self):
        return len(self.tri)

    @property
    def depth(self):
        return self.node_attrs.get("depth")

    def __repr__(self):
        return (f"Mesh({self.title!r}: {self.n_nodes:,} nodes, {self.n_elems:,} elements, "
                f"{'geographic' if self.geographic else 'planar'}, attrs={list(self.node_attrs)})")

    def copy(self):
        return Mesh(self.xy.copy(), self.tri.copy(), {k: v.copy() for k, v in self.node_attrs.items()},
                    {k: v.copy() for k, v in self.elem_attrs.items()}, [b.copy() for b in self.boundaries],
                    self.fixed.copy(), self.frozen.copy(), self.geographic, self.projection, self.title,
                    self.constraints.copy())

    TOPOLOGY_KEYS = ("edges", "nbr", "bedges", "bnodes", "valence", "used", "vtoe", "adj", "locked")

    def with_positions(self, xy, node_attrs=None):
        """Same connectivity, new node positions (and optionally attributes).  The topology caches are shared,
        so moving nodes of a multi-million node mesh costs only the copy of the coordinate array."""
        out = Mesh(xy, self.tri, dict(self.node_attrs) if node_attrs is None else node_attrs, self.elem_attrs,
                   self.boundaries, self.fixed, self.frozen, self.geographic, self.projection, self.title, self.constraints)
        for k in self.TOPOLOGY_KEYS:
            if k in self._cache:
                out._cache[k] = self._cache[k]
        for k in ("node_ids", "elem_ids"):
            if hasattr(self, k):
                setattr(out, k, getattr(self, k))
        return out

    def with_elements(self, idx, rows):
        """Same nodes, some element rows replaced (same element count, boundary unchanged: interior edge
        flips).  The node-to-element index and valence are patched instead of rebuilt, so a flip in a
        multi-million node mesh stays cheap; edge tables are rebuilt only if something asks for them."""
        idx = np.atleast_1d(np.asarray(idx, np.int64))
        rows = np.asarray(rows, np.int64).reshape(-1, 3)
        tri = self.tri.copy()
        old = tri[idx].copy()
        tri[idx] = rows
        out = Mesh(self.xy, tri, self.node_attrs, self.elem_attrs, self.boundaries, self.fixed, self.frozen,
                   self.geographic, self.projection, self.title, self.constraints)
        for k in ("used", "bnodes", "bedges", "locked", "P"):
            if k in self._cache:
                out._cache[k] = self._cache[k]
        for k in ("node_ids", "elem_ids"):
            if hasattr(self, k):
                setattr(out, k, getattr(self, k))
        rem = [(int(v), int(e)) for e, o, r in zip(idx, old, rows) for v in set(o.tolist()) - set(r.tolist())]
        add = [(int(v), int(e)) for e, o, r in zip(idx, old, rows) for v in set(r.tolist()) - set(o.tolist())]
        if "vtoe" in self._cache:
            ptr, el = self._cache["vtoe"]
            cnt = np.diff(ptr)
            dpos = [int(ptr[v] + np.flatnonzero(el[ptr[v]:ptr[v + 1]] == e)[0]) for v, e in rem]
            el2 = np.delete(el, dpos)
            np.subtract.at(cnt, [v for v, _ in rem], 1)
            ptr2 = np.r_[0, np.cumsum(cnt)]
            el3 = np.insert(el2, [int(ptr2[v + 1]) for v, _ in add], [e for _, e in add]).astype(el.dtype)
            np.add.at(cnt, [v for v, _ in add], 1)
            out._cache["vtoe"] = (np.r_[0, np.cumsum(cnt)], el3)
        if "valence" in self._cache:
            val = self._cache["valence"].copy()
            for v in {v for v, _ in rem + add}:
                es = out.ring_elements([v], 1)
                val[v] = len(np.unique(tri[es].ravel())) - 1
            out._cache["valence"] = val
        return out

    def with_added(self, xy_new=None, tri_new=None, node_attrs_new=None, elem_attrs_new=None):
        """New nodes appended (unused until an element refers to them) and/or new elements appended.  The
        node-to-element index, valence and boundary flags are extended locally instead of rebuilt."""
        xy_new = np.zeros((0, 2)) if xy_new is None else np.asarray(xy_new, float).reshape(-1, 2)
        tri_new = np.zeros((0, 3), np.int64) if tri_new is None else np.asarray(tri_new, np.int64).reshape(-1, 3)
        n0, m0, k = self.n_nodes, self.n_elems, len(xy_new)
        attrs = {}
        for name, v in self.node_attrs.items():
            add = (node_attrs_new or {}).get(name)
            if add is None:
                add = np.zeros((k,) + v.shape[1:], v.dtype)
                if v.dtype.kind == "f":
                    add[:] = np.nan
                if name == ORIGIN_ATTR:
                    add[:] = -1
            attrs[name] = np.concatenate([v, np.asarray(add, v.dtype).reshape((k,) + v.shape[1:])])
        eattrs = {}
        for name, v in self.elem_attrs.items():
            add = (elem_attrs_new or {}).get(name, np.full(len(tri_new), v[0] if len(v) else 0, v.dtype))
            eattrs[name] = np.concatenate([v, np.asarray(add, v.dtype)])
        out = Mesh(np.vstack([self.xy, xy_new]), np.vstack([self.tri, tri_new]), attrs, eattrs, self.boundaries,
                   np.r_[self.fixed, np.zeros(k, bool)], np.r_[self.frozen, np.zeros(len(tri_new), bool)],
                   self.geographic, self.projection, self.title, self.constraints)
        if "vtoe" in self._cache:
            ptr, el = self._cache["vtoe"]
            cnt = np.r_[np.diff(ptr), np.zeros(k, np.int64)]
            adds = [(int(v), m0 + i) for i, t in enumerate(tri_new) for v in t]
            ptr2 = np.r_[0, np.cumsum(cnt)]
            el2 = np.insert(el, [int(ptr2[v + 1]) for v, _ in adds], [e for _, e in adds]).astype(el.dtype)
            np.add.at(cnt, [v for v, _ in adds], 1)
            out._cache["vtoe"] = (np.r_[0, np.cumsum(cnt)], el2)
            touched = np.unique(tri_new.ravel()) if len(tri_new) else np.zeros(0, np.int64)
            if "valence" in self._cache:
                val = np.r_[self._cache["valence"], np.zeros(k, self._cache["valence"].dtype)]
                for v in touched:
                    val[v] = len(np.unique(out.tri[out.ring_elements([v], 1)].ravel())) - 1
                out._cache["valence"] = val
            if "used" in self._cache:
                u = np.r_[self._cache["used"], np.zeros(k, bool)]
                u[touched] = True
                out._cache["used"] = u
            if "bnodes" in self._cache:
                b = np.r_[self._cache["bnodes"], np.zeros(k, bool)]
                for v in touched:                      # boundary iff an edge at v has one element
                    es = out.ring_elements([v], 1)
                    t = out.tri[es]
                    others = t[t != v].reshape(-1, 2) if len(t) else np.zeros((0, 2), np.int64)
                    _, cnt_e = np.unique(others.ravel(), return_counts=True)
                    b[v] = bool((cnt_e == 1).any()) if len(cnt_e) else False
                out._cache["bnodes"] = b
                if "locked" in self._cache:
                    lk = np.r_[self._cache["locked"], np.zeros(k, bool)]
                    lk[touched] = lk[touched] | b[touched]
                    out._cache["locked"] = lk
        for name in ("node_ids", "elem_ids"):
            if hasattr(self, name):
                setattr(out, name, getattr(self, name))
        return out

    def ring_elements(self, nodes, rings=1):
        """Elements within `rings` node rings of the given nodes (local, no whole-mesh work)."""
        near = getattr(self, "near", None)                   # a quicker way to them, set by the viewer on large meshes
        if near is not None and "vtoe" not in self._cache:
            nodes, es = np.asarray(nodes, np.int64), np.zeros(0, np.int64)
            for _ in range(rings):
                es = near(nodes)
                nodes = self.tri[es]
            return es
        return self.ring_elements_all(nodes, rings)

    def ring_elements_all(self, nodes, rings=1):
        """ring_elements through the index of the whole mesh."""
        ptr, el = self.node_elems
        nodes = np.unique(np.asarray(nodes, np.int64))
        es = np.zeros(0, np.int64)
        for _ in range(rings):
            starts, lens = ptr[nodes], ptr[nodes + 1] - ptr[nodes]
            tot = int(lens.sum())
            off = np.repeat(starts - np.r_[0, np.cumsum(lens)[:-1]], lens)
            es = np.unique(np.r_[es, el[np.arange(tot) + off]])
            nodes = np.unique(self.tri[es].ravel())
        return es

    def local_submesh(self, elems):
        """Small mesh of the given elements plus one ring around them.  Returns (sub, element index of sub
        elements, node index of sub nodes).  Elements in `elems` and their nodes are complete in sub: every
        neighbour element is present, so local quality checks on them are exact."""
        elems = np.unique(np.asarray(elems, np.int64))
        es = np.union1d(elems, self.ring_elements(np.unique(self.tri[elems].ravel()), 1)) if len(elems) else elems
        nidx = np.unique(self.tri[es].ravel())
        ren = np.full(self.n_nodes, -1, np.int64)
        ren[nidx] = np.arange(len(nidx))
        cs = ren[self.constraints] if len(self.constraints) else self.constraints
        sub = Mesh(self.xy[nidx], ren[self.tri[es]], {k: v[nidx] for k, v in self.node_attrs.items()},
                   {}, [], self.fixed[nidx], None, self.geographic, self.projection, self.title,
                   cs[(cs >= 0).all(axis=1)] if len(cs) else None)
        return sub, es, nidx

    def drop_caches(self):
        """Forget derived data (it is rebuilt on demand); used for meshes kept only for undo."""
        self._cache = {}

    @_unbroken
    def _cached(self, key, fn):
        if key not in self._cache:
            self._cache[key] = fn()
        return self._cache[key]

    # -- geometry (in the mesh's own coordinates; use planar() first for geographic meshes)
    def P(self):
        """Planar coordinates: the mesh's own for planar meshes, a transverse Mercator copy for geographic ones."""
        if not self.geographic:
            return self.xy
        plane = self.plane()
        return self._cached("P", lambda: par.rows(lambda s: plane.forward(self.xy[s, 0], self.xy[s, 1]), self.n_nodes))

    def on_sphere(self):
        """Nodes of a geographic mesh as places in space (metres from the middle of the Earth): flat maps stretch large elements far
        from their middle, and by how much depends on the rest of the mesh."""
        def one(s):
            lon, lat = np.radians(self.xy[s, 0]), np.radians(self.xy[s, 1])
            c = np.cos(lat)
            return EARTH_RADIUS * np.c_[c * np.cos(lon), c * np.sin(lon), np.sin(lat)]
        return self._cached("sphere", lambda: par.rows(one, self.n_nodes))

    def plane(self):
        """The projection P() uses for a geographic mesh."""
        return self._cached("plane", lambda: plane_for(self.xy))

    @property
    def crosses(self):
        """Whether some elements have corners on both sides of the 180 degree meridian."""
        def look():
            if not self.geographic or not len(self.tri) or np.ptp(self.xy[:, 0]) <= 180:
                return False
            x = self.xy[:, 0]
            return any(bool((np.ptp(x[self.tri[i:i + 1_000_000]], axis=1) > 180).any()) for i in range(0, len(self.tri), 1_000_000))
        return self._cached("crosses", look)

    def corners(self, elems=None):
        """(m, 3, 2) corner coordinates; those of an element across 180 degrees lie together."""
        X = self.xy[self.tri if elems is None else self.tri[elems]]
        if self.geographic and len(X) and np.ptp(self.xy[:, 0]) > 180:
            X[:, :, 0] = across(X[:, :, 0])
        return X

    @_unbroken
    def signed_area(self, P=None):
        P = self.P() if P is None else P

        def one(s):
            t = self.tri[s]
            a, b, c = P.take(t[:, 0], axis=0), P.take(t[:, 1], axis=0), P.take(t[:, 2], axis=0)
            return 0.5 * ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
        return par.rows(one, len(self.tri))

    def centroids(self):
        return self.corners().mean(axis=1)

    # -- topology
    def _edge_data(self):
        """Unique edges; elem_edge[i, k] is the edge opposite vertex k of element i."""
        def build():
            t = self.tri
            m, n = len(t), max(self.n_nodes, 1)
            idt = _index_dtype(max(n, 3 * m))
            if not m:
                return dict(edges=np.zeros((0, 2), idt), elem_edge=np.zeros((0, 3), idt), edge_count=np.zeros(0, np.int32),
                            edge_elems=np.zeros((0, 2), idt))

            def ends(s):                                            # half-edge k*m + i of element i is opposite its vertex k
                k = s.start // m
                a, b = t[s.start - k * m:s.stop - k * m, (k + 1) % 3], t[s.start - k * m:s.stop - k * m, (k + 2) % 3]
                return np.minimum(a, b).astype(idt), np.maximum(a, b).astype(idt)
            lo, hi = (np.concatenate(v) for v in zip(*[par.rows(lambda s, k=k: ends(slice(k * m + s.start, k * m + s.stop)), m) for k in range(3)]))
            # in order of the lower node, then the higher, then the element: sorted twice by counting
            by = par.order(hi, n)[0]
            by = par.take(by, par.order(par.take(lo, by), n)[0])
            lo, hi = par.together(lambda: par.take(lo, by), lambda: par.take(hi, by))
            new = np.ones(3 * m, bool)
            par.each(lambda s: np.logical_or(lo[s.start + 1:s.stop + 1] != lo[s.start:s.stop], hi[s.start + 1:s.stop + 1] != hi[s.start:s.stop],
                                             out=new[s.start + 1:s.stop + 1]), 3 * m - 1)
            starts = np.flatnonzero(new)
            edges = par.rows(lambda s: np.c_[lo[starts[s]], hi[starts[s]]], len(starts))
            del lo, hi
            count = np.diff(np.r_[starts, 3 * m])
            num = np.cumsum(new, dtype=idt)                          # the edge of each half-edge, from 1
            elem_edge = np.empty((m, 3), idt)

            def put(s):
                h = by[s]
                elem_edge[h % m, h // m] = num[s] - 1
            par.each(put, 3 * m)

            def sides(s):                                            # the (up to two) elements on each edge
                a, two = starts[s], count[s] >= 2
                return np.c_[by[a] % m, np.where(two, by[np.minimum(a + 1, 3 * m - 1)] % m, -1)].astype(idt)
            return dict(edges=edges, elem_edge=elem_edge, edge_count=count.astype(np.int32), edge_elems=par.rows(sides, len(starts)))
        return self._cached("edges", build)

    @property
    def edges(self):
        return self._edge_data()["edges"]

    @property
    def elem_edge(self):
        return self._edge_data()["elem_edge"]

    @property
    def edge_elems(self):
        return self._edge_data()["edge_elems"]

    @property
    def edge_count(self):
        """Number of elements on each edge: 1 boundary, 2 interior, more is a non-manifold (overlapping) edge."""
        return self._edge_data()["edge_count"]

    @property
    def neighbors(self):
        """nbr[i, k] is the element across the edge opposite vertex k of element i, or -1."""
        def build():
            both, elem_edge, count = self.edge_elems, self.elem_edge, self.edge_count
            many = bool((count > 2).any())

            def one(s):
                e = elem_edge[s]
                ee = both.take(e, axis=0)                          # (rows, 3, 2)
                me = np.arange(s.start, s.stop)[:, None]
                other = np.where(ee[:, :, 0] == me, ee[:, :, 1], ee[:, :, 0])
                if many:
                    other[count[e] > 2] = -1                         # ambiguous: treat as boundary
                return other
            return par.rows(one, self.n_elems)
        return self._cached("nbr", build)

    @property
    def boundary_edges(self):
        return self._cached("bedges", lambda: self.edges[self.edge_count == 1])

    @property
    def boundary_nodes(self):
        def build():
            mask = np.zeros(self.n_nodes, bool)
            mask[self.boundary_edges.ravel()] = True
            mask[self.edges[self.edge_count > 2].ravel()] = True
            return mask
        return self._cached("bnodes", build)

    @property
    def valence(self):
        """Number of edge-connected neighbour nodes of every node."""
        return self._cached("valence", lambda: np.bincount(self.edges.ravel(), minlength=self.n_nodes))

    @property
    def used_nodes(self):
        def build():
            u = np.zeros(self.n_nodes, bool)
            u[self.tri.ravel()] = True
            return u
        return self._cached("used", build)

    @property
    def node_elems(self):
        """Compressed node-to-element map: elements of node v are idx[ptr[v]:ptr[v+1]]."""
        def build():
            order, ptr = par.order(self.tri.ravel(), self.n_nodes)
            return ptr.astype(np.int64), (order // 3).astype(_index_dtype(self.n_elems))
        return self._cached("vtoe", build)

    @property
    def adjacency(self):
        """Symmetric node adjacency (sparse CSR, ones)."""
        def build():
            e = self.edges
            n = self.n_nodes
            a = sparse.coo_matrix((np.ones(2 * len(e), np.float32), (np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]])), shape=(n, n))
            return a.tocsr()
        return self._cached("adj", build)

    def locked_nodes(self):
        """Nodes no operator may move or remove: user-fixed, boundary, nodes of frozen elements, boundary strings."""
        def build():
            lock = self.fixed | self.boundary_nodes
            if self.frozen.any():
                lock[self.tri[self.frozen].ravel()] = True
            for b in self.boundaries:
                v = b.all_nodes()
                lock[v[(v >= 0) & (v < self.n_nodes)]] = True
            return lock
        return self._cached("locked", build)

    def grow_nodes(self, mask, rings=1):
        """Grow a node mask by `rings` rings of edge neighbours."""
        m = np.asarray(mask, bool).copy()
        A = self.adjacency
        for _ in range(rings):
            m |= (A @ m.astype(np.float32)) > 0
        return m

    def elems_of_nodes(self, node_mask):
        if getattr(self, "near", None) is not None:
            v = np.flatnonzero(node_mask)
            if len(v) < self.n_nodes // 8:
                out = np.zeros(self.n_elems, bool)
                out[self.near(v)] = True
                return out
        return node_mask[self.tri].any(axis=1)

    # -- derivation (all operators build new meshes through this)
    def derive(self, xy, tri, node_src, elem_src, node_w=None, *, keep_fixed=True):
        """Return a new mesh with coordinates xy and connectivity tri.

        node_src: (n_new,) or (n_new, k) indices of the old nodes each new node comes from (-1 pads); attributes
                  are the weighted mean (weights node_w, default equal) for float data and the first parent
                  otherwise.  A new node that is an unmodified copy of old node j has node_src[i] = j.
        elem_src: (m_new,) index of the old element each new element copies its attributes from.
        """
        xy = np.asarray(xy, float)
        node_src = np.asarray(node_src, np.int64)
        if node_src.ndim == 1:
            node_src = node_src[:, None]
        valid = node_src >= 0
        if node_w is None:
            node_w = valid / np.maximum(valid.sum(axis=1, keepdims=True), 1)
        node_w = np.where(valid, node_w, 0.0)
        src0 = node_src[:, 0]
        safe = np.maximum(node_src, 0)

        def carry_node(v):
            if v.dtype.kind == "f" and node_src.shape[1] > 1:
                w = node_w if v.ndim == 1 else node_w[:, :, None]
                return (v[safe] * w).sum(axis=1)
            return v[np.maximum(src0, 0)]

        node_attrs = {k: carry_node(v) for k, v in self.node_attrs.items()}
        if ORIGIN_ATTR in node_attrs:
            single = (valid.sum(axis=1) == 1)
            node_attrs[ORIGIN_ATTR] = np.where(single, self.node_attrs[ORIGIN_ATTR][np.maximum(src0, 0)], -1)
        if WORK_ATTR in node_attrs:
            node_attrs[WORK_ATTR] = np.where(valid.sum(axis=1) == 1, self.node_attrs[WORK_ATTR][np.maximum(src0, 0)], 0)
        elem_src = np.asarray(elem_src, np.int64)
        elem_attrs = {k: v[np.maximum(elem_src, 0)] for k, v in self.elem_attrs.items()}
        single = valid.sum(axis=1) == 1
        fixed = (self.fixed[np.maximum(src0, 0)] & single) if keep_fixed else None
        frozen = self.frozen[np.maximum(elem_src, 0)] & (elem_src >= 0)
        # boundary strings: old node -> new node where the new node is a direct copy
        old2new = np.full(self.n_nodes, -1, np.int64)
        direct = single & (src0 >= 0)
        old2new[src0[direct]] = np.flatnonzero(direct)
        bnds = []
        for b in self.boundaries:
            nb = b.copy()
            nn = old2new[b.nodes]
            keep = nn >= 0
            if nb.back is not None:
                bb = old2new[b.back]
                keep &= bb >= 0
                nb.back = bb[keep]
            nb.nodes = nn[keep]
            if nb.extra is not None:
                nb.extra = [e for e, k in zip(nb.extra, keep) if k]
            if len(nb.nodes):
                bnds.append(nb)
        cs = old2new[self.constraints] if len(self.constraints) else self.constraints
        cs = cs[(cs >= 0).all(axis=1)] if len(cs) else None
        return Mesh(xy, tri, node_attrs, elem_attrs, bnds, fixed, frozen, self.geographic, self.projection, self.title, cs)

    # -- constraint segments (high-fidelity edges that must stay element edges)
    def _edge_keys(self, a, b):
        a, b = np.asarray(a, np.int64), np.asarray(b, np.int64)
        return np.minimum(a, b) * self.n_nodes + np.maximum(a, b)

    def is_constraint_edge(self, a, b):
        """For node pairs (a[i], b[i]): whether the pair is a recorded constraint segment."""
        if not len(self.constraints):
            return np.zeros(np.broadcast(np.asarray(a), np.asarray(b)).shape, bool)
        return np.isin(self._edge_keys(a, b), self._edge_keys(self.constraints[:, 0], self.constraints[:, 1]))

    def constraint_edges_present(self):
        """(k,) bool: which recorded constraint segments are element edges of this mesh."""
        if not len(self.constraints):
            return np.zeros(0, bool)
        e = self.edges
        return np.isin(self._edge_keys(self.constraints[:, 0], self.constraints[:, 1]), self._edge_keys(e[:, 0], e[:, 1]))

    def with_constraints_from(self, other: "Mesh", tol=1e-9):
        """This mesh with the constraint segments of `other` whose two nodes are found here at the same position
        (for operations that build a new numbering, such as merging and remeshing a patch)."""
        if not len(other.constraints):
            return self
        from scipy.spatial import cKDTree
        idx = np.unique(other.constraints)
        d, j = cKDTree(self.xy).query(other.xy[idx])
        scale = max(1.0, float(np.abs(self.xy).max())) if len(self.xy) else 1.0
        m = np.full(other.n_nodes, -1, np.int64)
        ok = d <= tol * scale
        m[idx[ok]] = j[ok]
        c = m[other.constraints]
        c = c[(c >= 0).all(axis=1)]
        if not len(c):
            return self
        out = self.with_positions(self.xy)
        out.constraints = np.unique(np.sort(np.vstack([self.constraints, c]), axis=1), axis=0)
        fx = out.fixed.copy()
        fx[np.unique(c)] = True
        out.fixed = fx
        out._cache.pop("locked", None)
        return out

    def compact(self):
        """Drop nodes no element uses."""
        used = self.used_nodes
        if used.all():
            return self
        new_index = np.cumsum(used) - 1
        return self.derive(self.xy[used], new_index[self.tri], np.flatnonzero(used), np.arange(self.n_elems))

    def subset_elements(self, keep):
        """Mesh with only the elements in boolean mask (or index array) keep; unused nodes are dropped."""
        keep = np.asarray(keep)
        idx = np.flatnonzero(keep) if keep.dtype == bool else keep
        return self.derive(self.xy, self.tri[idx], np.arange(self.n_nodes), idx).compact()

    def oriented(self):
        """Same mesh with elements counter-clockwise.  Only a mesh that is mostly clockwise is flipped (all of it),
        so that genuinely inverted elements stay visible as inverted."""
        cw = self.signed_area() < 0
        if cw.sum() <= len(cw) // 2:
            return self
        cw = np.ones(len(cw), bool)
        t = self.tri.copy()
        t[cw] = t[cw][:, [0, 2, 1]]
        out = self.derive(self.xy, t, np.arange(self.n_nodes), np.arange(self.n_elems))
        return out

    # -- planar working copies
    def planar(self):
        """Planar copy for geometric work.  Carries ORIGIN_ATTR so `native` can restore unmoved nodes exactly."""
        attrs = dict(self.node_attrs)
        attrs[ORIGIN_ATTR] = np.arange(self.n_nodes)
        if self.geographic:
            proj = plane_for(self.xy)
            P = proj.forward(self.xy[:, 0], self.xy[:, 1])
        else:
            proj, P = None, self.xy.copy()
        return Mesh(P, self.tri.copy(), attrs, dict(self.elem_attrs), [b.copy() for b in self.boundaries],
                    self.fixed.copy(), self.frozen.copy(), False, proj, self.title, self.constraints.copy())

    def native(self, original: "Mesh"):
        """Map a planar copy (made by original.planar() and then modified) back to original's coordinates."""
        origin = self.node_attrs.get(ORIGIN_ATTR, np.full(self.n_nodes, -1))
        attrs = {k: v for k, v in self.node_attrs.items() if k not in (ORIGIN_ATTR, INTERFACE_ATTR)}
        xy = self.xy.copy()
        if original.geographic:
            proj = self.projection or plane_for(original.xy)
            ref = original.xy[np.maximum(origin, 0), 0] if len(origin) else None
            xy = proj.inverse(self.xy[:, 0], self.xy[:, 1], lon_ref=np.where(origin >= 0, ref, proj.lon0))
            if len(original.xy) and np.abs(original.xy[:, 0]).max() <= 180.0:          # new nodes: in the range of the others
                xy[:, 0] = np.where(np.abs(xy[:, 0]) > 180.0, (xy[:, 0] + 180.0) % 360.0 - 180.0, xy[:, 0])
            # nodes that did not move get their exact original coordinates back
            has = origin >= 0
            if has.any():
                P0 = proj.forward(original.xy[origin[has], 0], original.xy[origin[has], 1])
                same = np.all(np.abs(P0 - self.xy[has]) <= 1e-9 * np.maximum(1.0, np.abs(P0)), axis=1)
                idx = np.flatnonzero(has)[same]
                xy[idx] = original.xy[origin[idx]]
        out = Mesh(xy, self.tri, attrs, dict(self.elem_attrs), self.boundaries, self.fixed, self.frozen,
                   original.geographic, None, original.title, self.constraints)
        out._origin = origin          # kept for callers that need the node correspondence
        return out
