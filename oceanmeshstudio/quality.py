"""Vectorized element and node quality measures.

All functions take a `Mesh`.  Elements of a geographic mesh are measured on the sphere itself (the flat triangle between their
corners), in metres, so an element's numbers do not depend on the rest of the mesh; others in the mesh's own units, or in metres
with the projection's scale factor.

Author: Keith Roberts.
"""
from __future__ import annotations

import math

import numpy as np

from . import parallel as par
from .cancel import unbroken as _unbroken
from .mesh import EARTH_RADIUS, Mesh, haversine

GRAVITY = 9.81


def planar_scale(mesh: Mesh):
    """Per-node map scale factor of the planar coordinates (1 for planar meshes)."""
    if not mesh.geographic and mesh.projection is None:
        return np.ones(mesh.n_nodes)
    return (mesh.plane() if mesh.geographic else mesh.projection).scale(mesh.P())


def _cross(u, w):
    return (u[:, 1] * w[:, 2] - u[:, 2] * w[:, 1], u[:, 2] * w[:, 0] - u[:, 0] * w[:, 2], u[:, 0] * w[:, 1] - u[:, 1] * w[:, 0])


def _corners(X, t):
    return X.take(t[:, 0], axis=0), X.take(t[:, 1], axis=0), X.take(t[:, 2], axis=0)


def _sphere_area2(a, b, c):
    """Twice the area of triangles in space, negative where they are seen turned over from outside."""
    n = _cross(b - a, c - a)
    up = n[0] * a[:, 0] + n[1] * a[:, 1] + n[2] * a[:, 2]
    return np.copysign(np.sqrt(n[0] ** 2 + n[1] ** 2 + n[2] ** 2), up)


@_unbroken
def signed_area(mesh: Mesh):
    """Element areas, negative for inverted ones: square metres on the sphere for a geographic mesh, else in the mesh's plane."""
    if not mesh.geographic:
        return mesh.signed_area()
    X = mesh.on_sphere()
    return par.rows(lambda s: 0.5 * _sphere_area2(*_corners(X, mesh.tri[s])), mesh.n_elems)


@_unbroken
def element_quality(mesh: Mesh, P=None):
    """4 sqrt(3) A / (l1^2 + l2^2 + l3^2): 1 for an equilateral element, <= 0 for an inverted one."""
    if P is None and mesh.geographic:
        X = mesh.on_sphere()

        def ball(s):
            a, b, c = _corners(X, mesh.tri[s])
            l2 = ((b - a) ** 2).sum(1) + ((c - b) ** 2).sum(1) + ((a - c) ** 2).sum(1)
            return 2.0 * math.sqrt(3.0) * _sphere_area2(a, b, c) / np.maximum(l2, 1e-300)
        return par.rows(ball, mesh.n_elems)
    P = mesh.P() if P is None else P

    def one(s):
        t = mesh.tri[s]
        a, b, c = P.take(t[:, 0], axis=0), P.take(t[:, 1], axis=0), P.take(t[:, 2], axis=0)
        l2 = ((b - a) ** 2).sum(1) + ((c - b) ** 2).sum(1) + ((a - c) ** 2).sum(1)
        area2 = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
        return 2.0 * math.sqrt(3.0) * area2 / np.maximum(l2, 1e-300)
    return par.rows(one, mesh.n_elems)


@_unbroken
def element_angles(mesh: Mesh, P=None):
    """(m, 3) interior angles in degrees; column k is the angle at vertex k."""
    if P is None and mesh.geographic:
        X = mesh.on_sphere()

        def ball(s):
            v = _corners(X, mesh.tri[s])
            n = _cross(v[1] - v[0], v[2] - v[0])
            area2 = np.sqrt(n[0] ** 2 + n[1] ** 2 + n[2] ** 2)
            return np.stack([np.degrees(np.arctan2(area2, ((v[(k + 1) % 3] - v[k]) * (v[(k + 2) % 3] - v[k])).sum(1))) for k in range(3)], axis=1)
        return par.rows(ball, mesh.n_elems)
    P = mesh.P() if P is None else P

    def one(s):
        t = mesh.tri[s]
        v = [P.take(t[:, k], axis=0) for k in range(3)]
        out = np.empty((len(t), 3))
        for k in range(3):
            u = v[(k + 1) % 3] - v[k]
            w = v[(k + 2) % 3] - v[k]
            out[:, k] = np.degrees(np.arctan2(np.abs(u[:, 0] * w[:, 1] - u[:, 1] * w[:, 0]), (u * w).sum(1)))
        return out
    return par.rows(one, mesh.n_elems)


@_unbroken
def element_area(mesh: Mesh):
    """Unsigned element area (square metres for geographic meshes)."""
    if mesh.geographic:
        return np.abs(signed_area(mesh))
    A = np.abs(mesh.signed_area())
    k = planar_scale(mesh)
    if not np.all(k == 1):
        A = par.rows(lambda s: A[s] / k.take(mesh.tri[s]).mean(axis=1) ** 2, mesh.n_elems) if len(A) else A
    return A


@_unbroken
def pair_area_change(mesh: Mesh, A=None):
    """(m, 3) area change with each edge neighbour, (larger - smaller) / larger (SMS 'element area change')."""
    A = np.abs(signed_area(mesh)) if A is None else A
    nbr = mesh.neighbors

    def one(s):
        k, a = nbr[s], A[s, None]
        Af = np.where(k >= 0, A.take(np.maximum(k, 0)), np.nan)
        return np.nan_to_num(np.abs(a - Af) / np.maximum(a, Af), nan=0.0)
    return par.rows(one, mesh.n_elems)


def element_area_change(mesh: Mesh):
    return pair_area_change(mesh).max(axis=1)


@_unbroken
def edge_lengths(mesh: Mesh):
    """Length of every unique edge (metres for geographic meshes, great-circle)."""
    e = mesh.edges
    if mesh.geographic:
        x, y = mesh.xy[:, 0], mesh.xy[:, 1]
        return par.rows(lambda s: haversine(x[e[s, 0]], y[e[s, 0]], x[e[s, 1]], y[e[s, 1]]), len(e))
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


SHALLOWEST = 0.1                                     # metres: shallower water and dry land count as this deep, as SCHISM's manual advises


def side_courant(mesh: Mesh, dt: float, velocity: float | str = 0.0):
    """Courant number of every side (rows of mesh.edges) for a model that needs it above a limit, such as SCHISM: dt * (sqrt(g h) + velocity) / length, with the depth
    halfway along the side ('om2d', which is for the other kind of model, counts as no velocity).  See coarse.py."""
    h = mesh.depth[mesh.edges].mean(axis=1) if mesh.depth is not None else np.zeros(len(mesh.edges))
    return dt * (np.sqrt(GRAVITY * np.maximum(h, SHALLOWEST)) + (0.0 if velocity == "om2d" else float(velocity))) / edge_lengths(mesh)


def smallest_courant(mesh: Mesh, dt: float, velocity: float | str = 0.0):
    """The Courant number of every element's worst side, as side_courant."""
    return side_courant(mesh, dt, velocity)[mesh.elem_edge].min(axis=1) if mesh.n_elems else np.zeros(0)


@_unbroken
def depth_slope(mesh: Mesh):
    """Magnitude of the depth gradient on each element (dimensionless, metres per metre)."""
    if mesh.depth is None:
        return np.zeros(mesh.n_elems)
    P, h, scale = mesh.P(), mesh.depth, planar_scale(mesh)

    def one(s):
        t = mesh.tri[s]
        a, b, c = P[t[:, 0]], P[t[:, 1]], P[t[:, 2]]
        d1, d2 = b - a, c - a
        det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
        dh1, dh2 = h[t[:, 1]] - h[t[:, 0]], h[t[:, 2]] - h[t[:, 0]]
        gx = (dh1 * d2[:, 1] - dh2 * d1[:, 1]) / np.where(det == 0, np.nan, det)
        gy = (dh2 * d1[:, 0] - dh1 * d2[:, 0]) / np.where(det == 0, np.nan, det)
        return np.nan_to_num(np.hypot(gx, gy) * scale[t].mean(axis=1), nan=0.0)
    return par.rows(one, mesh.n_elems)


@_unbroken
def element_valence_max(mesh: Mesh):
    v = mesh.valence
    return par.rows(lambda s: v.take(mesh.tri[s]).max(axis=1), mesh.n_elems)


# Fields the viewer can colour elements by: name -> (label, function(mesh, params) -> (m,) values)
def _courant_field(mesh, p):
    return courant_number(mesh, p.get("dt", 1.0), p.get("velocity", "om2d"))[mesh.tri].max(axis=1)


def _timestep_field(mesh, p):
    """The largest time step at which every corner of an element keeps the Courant number at p["cr"] or below, seconds."""
    with np.errstate(divide="ignore"):
        return p.get("cr", 0.5) / courant_number(mesh, 1.0, p.get("velocity", "om2d"))[mesh.tri].max(axis=1)


ELEMENT_FIELDS = {
    "quality": ("Element quality (1 = equilateral)", lambda m, p: element_quality(m)),
    "min_angle": ("Minimum angle (degrees)", lambda m, p: element_angles(m).min(axis=1)),
    "max_angle": ("Maximum angle (degrees)", lambda m, p: element_angles(m).max(axis=1)),
    "area_change": ("Area change with neighbours (fraction)", lambda m, p: element_area_change(m)),
    "valence": ("Largest node valence", lambda m, p: element_valence_max(m).astype(float)),
    "size": ("Element size (equivalent edge, metres)", lambda m, p: element_size(m)),
    "depth": ("Depth (metres, positive down)", lambda m, p: (m.depth[m.tri].mean(axis=1) if m.depth is not None else np.zeros(m.n_elems))),
    "courant": ("Courant number", _courant_field),
    "timestep": ("Largest time step (seconds)", _timestep_field),
    "fine": ("Smallest Courant number (SCHISM)", lambda m, p: smallest_courant(m, p.get("dt", 1.0), p.get("velocity", 0.0))),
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
