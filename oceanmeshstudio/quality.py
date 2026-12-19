"""Vectorized element and node quality measures.

All functions take a `Mesh`.  Lengths and areas are in metres for geographic meshes (transverse Mercator,
corrected by the projection's scale factor) and in the mesh's own units otherwise.

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np

from .mesh import EARTH_RADIUS, Mesh, haversine

GRAVITY = 9.81


def planar_scale(mesh: Mesh):
    """Per-node map scale factor of the planar coordinates (1 for planar meshes)."""
    if not mesh.geographic and mesh.projection is None:
        return np.ones(mesh.n_nodes)
    P = mesh.P()
    return np.cosh(P[:, 0] / EARTH_RADIUS)      # spherical transverse Mercator: k = cosh(x / R)


def element_quality(mesh: Mesh, P=None):
    """4 sqrt(3) A / (l1^2 + l2^2 + l3^2): 1 for an equilateral element, <= 0 for an inverted one."""
    P = mesh.P() if P is None else P
    t = mesh.tri
    a, b, c = P[t[:, 0]], P[t[:, 1]], P[t[:, 2]]
    l2 = ((b - a) ** 2).sum(1) + ((c - b) ** 2).sum(1) + ((a - c) ** 2).sum(1)
    area2 = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    return 2.0 * math.sqrt(3.0) * area2 / np.maximum(l2, 1e-300)


def element_angles(mesh: Mesh, P=None):
    """(m, 3) interior angles in degrees; column k is the angle at vertex k."""
    P = mesh.P() if P is None else P
    t = mesh.tri
    v = [P[t[:, k]] for k in range(3)]
    out = np.empty((len(t), 3))
    for k in range(3):
        u = v[(k + 1) % 3] - v[k]
        w = v[(k + 2) % 3] - v[k]
        out[:, k] = np.degrees(np.arctan2(np.abs(u[:, 0] * w[:, 1] - u[:, 1] * w[:, 0]), (u * w).sum(1)))
    return out


def element_area(mesh: Mesh):
    """Unsigned element area (square metres for geographic meshes)."""
    A = np.abs(mesh.signed_area())
    k = planar_scale(mesh)
    if not np.all(k == 1):
        A = A / k[mesh.tri].mean(axis=1) ** 2
    return A


def pair_area_change(mesh: Mesh, A=None):
    """(m, 3) area change with each edge neighbour, (larger - smaller) / larger (SMS 'element area change')."""
    A = np.abs(mesh.signed_area()) if A is None else A
    nbr = mesh.neighbors
    Af = np.where(nbr >= 0, A[np.maximum(nbr, 0)], np.nan)
    C = np.abs(A[:, None] - Af) / np.maximum(A[:, None], Af)
    return np.nan_to_num(C, nan=0.0)


def element_area_change(mesh: Mesh):
    return pair_area_change(mesh).max(axis=1)


def edge_lengths(mesh: Mesh):
    """Length of every unique edge (metres for geographic meshes, great-circle)."""
    e = mesh.edges
    if mesh.geographic:
        x, y = mesh.xy[:, 0], mesh.xy[:, 1]
        return haversine(x[e[:, 0]], y[e[:, 0]], x[e[:, 1]], y[e[:, 1]])
    P = mesh.P()
    L = np.hypot(*(P[e[:, 0]] - P[e[:, 1]]).T)
    if mesh.projection is not None:
        L = L / planar_scale(mesh)[e].mean(axis=1)
    return L


def node_min_edge(mesh: Mesh, L=None):
    L = edge_lengths(mesh) if L is None else L
    out = np.full(mesh.n_nodes, np.inf)
    e = mesh.edges
    np.minimum.at(out, e[:, 0], L)
    np.minimum.at(out, e[:, 1], L)
    return out


def element_size(mesh: Mesh):
    """Equilateral-equivalent edge length sqrt(4 A / sqrt 3) of each element."""
    return np.sqrt(4.0 * element_area(mesh) / math.sqrt(3.0))


def courant_number(mesh: Mesh, dt: float, velocity: float | str = "om2d", min_depth: float = 1.0):
    """Node Courant number dt * U / (shortest connected edge).

    U is the shallow-water wave celerity sqrt(g h) plus a velocity: 'om2d' adds sqrt(g / h) as OceanMesh2D's
    CalcCFL does, a number adds that speed (metres per second).  Depth h is positive down and is floored at
    min_depth, so dry nodes are evaluated as if min_depth deep.
    """
    h = np.maximum(mesh.depth if mesh.depth is not None else np.zeros(mesh.n_nodes), min_depth)
    U = np.sqrt(GRAVITY * h) + (np.sqrt(GRAVITY / h) if velocity == "om2d" else float(velocity))
    return dt * U / node_min_edge(mesh)


def depth_slope(mesh: Mesh):
    """Magnitude of the depth gradient on each element (dimensionless, metres per metre)."""
    if mesh.depth is None:
        return np.zeros(mesh.n_elems)
    P = mesh.P()
    t, h = mesh.tri, mesh.depth
    a, b, c = P[t[:, 0]], P[t[:, 1]], P[t[:, 2]]
    d1, d2 = b - a, c - a
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    dh1, dh2 = h[t[:, 1]] - h[t[:, 0]], h[t[:, 2]] - h[t[:, 0]]
    gx = (dh1 * d2[:, 1] - dh2 * d1[:, 1]) / np.where(det == 0, np.nan, det)
    gy = (dh2 * d1[:, 0] - dh1 * d2[:, 0]) / np.where(det == 0, np.nan, det)
    s = np.hypot(gx, gy) * planar_scale(mesh)[t].mean(axis=1)
    return np.nan_to_num(s, nan=0.0)


def element_valence_max(mesh: Mesh):
    return mesh.valence[mesh.tri].max(axis=1)


# Fields the viewer can colour elements by: name -> (label, function(mesh, params) -> (m,) values)
def _courant_field(mesh, p):
    return courant_number(mesh, p.get("dt", 1.0), p.get("velocity", "om2d"))[mesh.tri].max(axis=1)


ELEMENT_FIELDS = {
    "quality": ("Element quality (1 = equilateral)", lambda m, p: element_quality(m)),
    "min_angle": ("Minimum angle (degrees)", lambda m, p: element_angles(m).min(axis=1)),
    "max_angle": ("Maximum angle (degrees)", lambda m, p: element_angles(m).max(axis=1)),
    "area_change": ("Area change with neighbours (fraction)", lambda m, p: element_area_change(m)),
    "valence": ("Largest node valence", lambda m, p: element_valence_max(m).astype(float)),
    "size": ("Element size (equivalent edge, metres)", lambda m, p: element_size(m)),
    "depth": ("Depth (metres, positive down)", lambda m, p: (m.depth[m.tri].mean(axis=1) if m.depth is not None else np.zeros(m.n_elems))),
    "courant": ("Courant number", _courant_field),
    "slope": ("Depth slope (metres per metre)", lambda m, p: depth_slope(m)),
}


def element_field(mesh: Mesh, name: str, **params):
    return np.asarray(ELEMENT_FIELDS[name][1](mesh, params), float)


def summary(mesh: Mesh):
    """A few headline statistics."""
    q = element_quality(mesh)
    ang = element_angles(mesh)
    interior = ~mesh.boundary_nodes
    val = mesh.valence[interior]
    C = pair_area_change(mesh)
    return {
        "nodes": mesh.n_nodes, "elements": mesh.n_elems,
        "min_quality": float(q.min()) if len(q) else float("nan"),
        "mean_quality": float(q.mean()) if len(q) else float("nan"),
        "min_angle_deg": float(ang.min()) if len(q) else float("nan"),
        "max_angle_deg": float(ang.max()) if len(q) else float("nan"),
        "max_interior_valence": int(val.max()) if val.size else 0,
        "max_area_change": float(C.max()) if len(q) else float("nan"),
    }
