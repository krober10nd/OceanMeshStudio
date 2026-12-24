"""Crests and heights from surveyed points: an xyz file along a levee, road, dune or wall gives a weir its crest, or nodes their elevation.

The points may come in any order and any spacing.  They are joined to a line by themselves (the shortest tree over them, no link longer than a gap), and
each node takes the height of the line where it is nearest, or the mean, highest or lowest of the points along its own stretch.

    from oceanmeshstudio import read_mesh
    from oceanmeshstudio.heights import read_xyz, set_heights
    r = set_heights(read_mesh("fort.14"), read_xyz("levee.xyz"), to="weirs", within=30)
    r.mesh, r.info["message"]

to: "weirs" (the crest of every node pair near the points), "lines" (nodes on kept lines: constraints) or "nodes" (every node near the points).

Author: Keith Roberts.
"""
from __future__ import annotations

import dataclasses
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial import Delaunay, cKDTree

from .crs import CRS
from .mesh import Mesh
from .operators import OpResult

R = 6371000.0
TO = {"weirs": "weir crests", "lines": "nodes on kept lines", "nodes": "nodes near the points"}
TAKE = {"at": "the height at each node", "mean": "the mean of each node's stretch", "highest": "the highest of each node's stretch", "lowest": "the lowest of each node's stretch"}
UNITS = {"m": 1.0, "ft": 0.3048, "usft": 1200 / 3937}
BARRIERS = (3, 13, 23)                               # ADCIRC boundaries with a crest at every node of the mesh's edge


def read_xyz(path):
    """The first three numbers of every line, (n, 3): x, y, z, with spaces, commas, semicolons or tabs between.  Lines that are not numbers (a header, remarks) and
    values that stand for "none" (beyond 9000 either way) are left out."""
    path = Path(path).expanduser()
    if not path.exists():
        raise FileNotFoundError(f"{path} does not exist")
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    rows = None
    try:                                             # plain columns: numpy's own reader
        clean = text.replace(",", " ").replace(";", " ")
        rows = np.loadtxt(clean.splitlines(), usecols=(0, 1, 2), comments=("#", "%", "!"), ndmin=2)
    except (ValueError, IndexError):
        got = []
        for line in clean.splitlines():
            t = line.split()
            try:
                got.append((float(t[0]), float(t[1]), float(t[2])))
            except (ValueError, IndexError):
                continue
        rows = np.array(got, float).reshape(-1, 3)
    rows = rows[np.isfinite(rows).all(axis=1) & (np.abs(rows[:, 2]) < 9000)] if len(rows) else rows.reshape(-1, 3)
    if not len(rows):
        raise ValueError(f"{path.name} has no lines with three numbers (x, y, height)")
    return rows


def _space(ll):
    """Places on the sphere in metres, so that distances are right anywhere."""
    a, b = np.radians(ll[:, 0]), np.radians(ll[:, 1])
    return R * np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]


def _join(P, gap):
    """Links between points (n, 3): the shortest tree over them, without links longer than gap."""
    n = len(P)
    if n < 2:
        return np.zeros((0, 2), int)
    c = P.mean(axis=0)
    _, _, axes = np.linalg.svd((P - c)[:: max(1, n // 20000)], full_matrices=False)
    q = (P - c) @ axes[:2].T if len(axes) > 1 else np.c_[P[:, 0], P[:, 1]]          # the plane they lie in: the shortest tree is part of its triangulation
    size = max(float(np.abs(q).max()), 1.0)
    far = 20 * size * np.array([[0.0, 1.0], [-0.9, -0.5], [0.8, -0.6]])                # three far points: points on one straight line can be triangulated too
    t = Delaunay(np.vstack([q, far])).simplices
    e = np.unique(np.sort(np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    e = e[e[:, 1] < n]
    d = np.linalg.norm(P[e[:, 0]] - P[e[:, 1]], axis=1)
    k = d <= gap
    T = minimum_spanning_tree(coo_matrix((d[k] + 1e-9, e[k].T), (n, n))).tocoo()
    return np.c_[T.row, T.col]


def _merge(P, z):
    """Points at the same place (to the centimetre) made one, with their mean height."""
    _, i, inv, m = np.unique(np.round(P, 2), axis=0, return_index=True, return_inverse=True, return_counts=True)
    return P[i], np.bincount(inv.ravel(), z) / m


def heights_at(P, z, Q, within=30.0, gap=None, take="at"):
    """Heights for places Q (k, 3) from points P (n, 3) with heights z, all in metres: NaN where the line through the points is farther than `within`.

    gap: points farther apart than this are not joined (default: five times their usual spacing, and at least twice `within`)."""
    if take not in TAKE:
        raise ValueError(f"each node takes one of {', '.join(TAKE)}, not {take!r}")
    if not within > 0:
        raise ValueError("the distance must be more than zero")
    out = np.full(len(Q), np.nan)
    if not len(P) or not len(Q):
        return out
    P, z = _merge(np.asarray(P, float), np.asarray(z, float))
    if gap is None:
        s = cKDTree(P).query(P, 2)[0][:, 1] if len(P) > 1 else np.zeros(1)
        gap = max(5 * float(np.median(s)), 2 * within)
    k = cKDTree(Q).query(P, distance_upper_bound=within + gap)[0] <= within + gap        # the rest cannot matter
    P, z = P[k], z[k]
    if not len(P):
        return out
    E = _join(P, gap)
    a, b = np.r_[E[:, 0], np.arange(len(P))], np.r_[E[:, 1], np.arange(len(P))]       # links, and every point by itself
    L = np.linalg.norm(P[b] - P[a], axis=1)
    step = max(within / 2, float(L.sum()) / 2_000_000)
    n = np.maximum(np.ceil(L / step).astype(int), 1) + 1
    link = np.repeat(np.arange(len(a)), n)
    t = (np.arange(len(link)) - np.repeat(np.cumsum(n) - n, n)) / np.repeat(n - 1, n)
    marks = P[a[link]] + t[:, None] * (P[b[link]] - P[a[link]])
    near = np.asarray(cKDTree(marks).query(Q, min(8, len(marks)))[1]).reshape(len(Q), -1)
    c = link[near]
    u, v = P[a[c]], P[b[c]] - P[a[c]]
    f = np.clip(((Q[:, None] - u) * v).sum(-1) / np.maximum((v * v).sum(-1), 1e-12), 0, 1)
    d = np.linalg.norm(Q[:, None] - u - f[..., None] * v, axis=-1)
    j, r = d.argmin(axis=1), np.arange(len(Q))
    f, c, d = f[r, j], c[r, j], d[r, j]
    ok = d <= within
    out[ok] = (z[a[c]] + f * (z[b[c]] - z[a[c]]))[ok]
    if take == "at" or len(Q) < 2:
        return out
    # the points along each place's own stretch: half way to the places next to it, and within reach to the side
    T = cKDTree(Q)
    far, nb = T.query(Q, min(3, len(Q)))
    along = Q[nb[:, -1]] - Q[nb[:, 1]] if nb.shape[1] > 2 else Q[nb[:, 1]] - Q
    end = nb.shape[1] > 2
    if end:                                          # at an end both neighbours lie on the same side
        s1, s2 = Q[nb[:, 1]] - Q, Q[nb[:, 2]] - Q
        last = (s1 * s2).sum(-1) > 0
        along[last] = s1[last]
        half = np.where(last, far[:, 1], far[:, 2]) / 2
    else:
        half = far[:, 1] / 2
    along = along / np.maximum(np.linalg.norm(along, axis=1), 1e-12)[:, None]
    i = T.query(P)[1]
    w = P - Q[i]
    s = (w * along[i]).sum(-1)
    side = np.linalg.norm(w - s[:, None] * along[i], axis=1)
    k = (np.abs(s) <= half[i] * 1.001) & (side <= within) & ok[i]
    i, zz = i[k], z[k]
    if take == "mean":
        m = np.bincount(i, minlength=len(Q))
        got = np.bincount(i, zz, len(Q)) / np.maximum(m, 1)
        out[m > 0] = got[m > 0]
    else:
        best = np.full(len(Q), -np.inf)
        np.maximum.at(best, i, zz if take == "highest" else -zz)
        g = np.isfinite(best)
        out[g] = best[g] if take == "highest" else -best[g]
    return out


def targets(mesh: Mesh, to, only=None):
    """What can be given heights: (places as pairs of nodes (k, 2), the same node twice where there is one, (boundary, row) of each or None).
    only: (n_nodes,) bool, to stay among these nodes."""
    if to not in TO:
        raise ValueError(f"heights go to one of {', '.join(TO)}, not {to!r}")
    if to == "weirs":
        pairs, at = [], []
        for i, b in enumerate(mesh.boundaries):
            if b.back is not None and len(b.back) == len(b.nodes):
                q = np.c_[b.nodes, b.back]
            elif b.back is None and b.kind == "land" and b.ibtype in BARRIERS:
                q = np.c_[b.nodes, b.nodes]
            else:
                continue
            pairs.append(q)
            at.append(np.c_[np.full(len(q), i), np.arange(len(q))])
        if not pairs:
            raise ValueError("the mesh has no weirs")
        pairs, at = np.vstack(pairs), np.vstack(at)
    else:
        held = np.zeros(mesh.n_nodes, bool)
        for b in mesh.boundaries:
            if b.back is not None:
                held[b.nodes] = held[b.back] = True                 # the ground beside a weir is not its crest, nor is that at its tips
                e = mesh.edges
                for u, v in ((b.nodes[0], b.back[0]), (b.nodes[-1], b.back[-1])):
                    beside = [np.unique(e[(e == q).any(axis=1)]) for q in (u, v)]
                    held[np.intersect1d(*beside)] = True
        if to == "lines":
            c = mesh.constraints[mesh.constraint_edges_present()] if len(mesh.constraints) else np.zeros((0, 2), int)
            v = np.unique(c)
            v = v[~held[v]]
            if not len(v):
                raise ValueError("the mesh has no kept lines: give the heights to every node near the points instead")
        else:
            used = np.zeros(mesh.n_nodes, bool)
            used[mesh.tri] = True
            v = np.flatnonzero(used & ~held)
        pairs, at = np.c_[v, v], None
    if only is not None:
        k = only[pairs].any(axis=1)
        pairs, at = pairs[k], None if at is None else at[k]
    return pairs, at


def _crests(mesh, at):
    out = np.full(len(at), np.nan)
    for n, (i, k) in enumerate(at.tolist()):
        b = mesh.boundaries[i]
        f = str(b.extra[k]).split() if b.extra is not None and k < len(b.extra) else []
        j = 0 if b.back is None else 1
        if len(f) > j:
            out[n] = float(f[j])
    return out


def set_heights(mesh: Mesh, xyz, to="weirs", *, crs=None, lonlat=None, within=30.0, take="at", gap=None, units="m", down=False, add=0.0, clear=None, only=None, dry=False):
    """Give weir crests or nodes the heights of surveyed points.

    xyz: (n, 3) from read_xyz.  crs: the points' coordinate system ("EPSG:26918", "utm 15N"; default longitude and latitude, or the mesh's own when the mesh is on a
    plane and `lonlat` is not given).  lonlat: the nodes' longitude and latitude, for a mesh that is not in them.  within: metres from the line of the points.
    take: "at", "mean", "highest" or "lowest" (see TAKE).  gap: do not join points farther apart, metres.  units: "m", "ft" or "usft" (US survey feet); down: the values
    are depths; add: metres added to them, such as a change of datum.  clear: hold crests at least this far above the ground on both faces, metres.  only: (n_nodes,)
    bool, to stay among these nodes.  dry: only work it out.
    Returns an OpResult; info: message, set, missing, was and now (ranges), low (crests at or below the ground), raised, pairs, values."""
    xyz = np.asarray(xyz, float).reshape(-1, 3)
    if units not in UNITS:
        raise ValueError(f"units are one of {', '.join(UNITS)}, not {units!r}")
    z = xyz[:, 2] * UNITS[units] * (-1 if down else 1) + float(add)
    pairs, at = targets(mesh, to, only)
    if to != "weirs" and (mesh.depth is None or not np.any(mesh.depth)):
        raise ValueError("the mesh has no depths yet: interpolate them first, then set these on top")
    ll = mesh.xy if mesh.geographic else lonlat
    c = CRS.parse(crs) if crs else None
    if ll is None:
        if c is not None:
            raise ValueError("the mesh has no coordinate system: say which it is in first")
        flat = lambda q: np.c_[q, np.zeros(len(q))]
        P, Q = flat(xyz[:, :2]), flat(mesh.xy[pairs].mean(axis=1))
    else:
        p = xyz[:, :2] if c is None else c.to_lonlat(xyz[:, 0], xyz[:, 1])
        p = np.column_stack(p) if isinstance(p, tuple) else np.asarray(p, float)
        if (np.abs(p[:, 0]) > 361).any() or (np.abs(p[:, 1]) > 90).any():
            raise ValueError("the points are not in longitude and latitude: give their coordinate system, e.g. EPSG:26915")
        P, Q = _space(p), _space(ll[pairs].reshape(-1, 2)).reshape(-1, 2, 3).mean(axis=1)
    v = heights_at(P, z, Q, within, gap, take)
    ok = np.isfinite(v)
    if not ok.any():
        hint = ""
        if len(Q):
            d = float(cKDTree(P).query(Q)[0].min())
            hint = f": the nearest point is {d:,.0f} m away"
            if ll is not None and c is None and d > 1000 and (np.abs(p[:, 0]) <= 90).all() and np.isfinite(heights_at(_space(p[:, ::-1]), z, Q, within, gap)).any():
                hint = ": latitude comes first in the file, and x (longitude) has to"
        raise ValueError(f"no {TO[to]} lie within {within:g} m of the points{hint}")
    ground = (-np.asarray(mesh.depth, float))[pairs].max(axis=1) if mesh.depth is not None else np.full(len(pairs), np.nan)
    info = {"to": to, "set": int(ok.sum()), "missing": 0, "low": 0, "raised": 0, "pairs": pairs, "values": v}
    if to == "weirs":
        real = bool(mesh.depth is not None and np.any(mesh.depth))
        weirs = np.unique(at[ok, 0])
        same = np.isin(at[:, 0], weirs)                           # weirs the points say nothing about are not counted as missing
        info["missing"] = int((same & ~ok).sum())
        info["weirs"] = int(len(weirs))
        old = _crests(mesh, at)
        if real and clear is not None:
            up = ok & (v < ground + float(clear))
            v = np.where(up, ground + float(clear), v)
            info["raised"] = int(up.sum())
            info["values"] = v
        if real:
            info["low"] = int((ok & (np.round(v, 3) <= ground)).sum())
    else:
        old = ground
    info["was"] = [float(np.nanmin(old[ok])), float(np.nanmax(old[ok]))] if np.isfinite(old[ok]).any() else None
    info["now"] = [float(v[ok].min()), float(v[ok].max())]
    span = lambda r: f"{r[0]:.2f} m" if round(r[0], 2) == round(r[1], 2) else f"{r[0]:.2f} to {r[1]:.2f} m"
    n = info["set"]
    what = (f"crest of {n:,} node pair{'s' if n != 1 else ''} on {info['weirs']:,} weir{'s' if info['weirs'] != 1 else ''}" if to == "weirs" else f"elevation of {n:,} {TO[to]}")
    msg = f"{what}: {span(info['now'])}" + (f" (it was {span(info['was'])})" if info["was"] else "")
    if info["missing"]:
        msg += f"; {info['missing']:,} pair{'s' if info['missing'] != 1 else ''} of the same weir{'s' if info['weirs'] != 1 else ''} lie farther than {within:g} m from the points and keep their crest"
    if info["raised"]:
        msg += f"; {info['raised']:,} raised to {clear:g} m above the ground"
    if info["low"]:
        msg += f"; {info['low']:,} not above the ground beside {'them' if info['low'] != 1 else 'it'}"
    info["message"] = msg
    if dry:
        return OpResult(mesh, "heights", 0, info)
    if to == "weirs":
        B = list(mesh.boundaries)
        for i in np.unique(at[ok, 0]):
            b = B[i]
            extra = list(b.extra) if b.extra is not None else [""] * len(b.nodes)
            for n, k in zip(np.flatnonzero(ok & (at[:, 0] == i)), at[ok & (at[:, 0] == i), 1]):
                f = str(extra[k]).split()
                j = 0 if b.back is None else 1
                if j and not f:
                    f = [str(int(b.back[k]) + 1)]
                f = f + ["1"] * (j + 1 + (1 if b.back is None else 2) - len(f))
                f[j] = f"{v[n]:.3f}".rstrip("0").rstrip(".")
                extra[k] = " ".join(f)
            B[i] = dataclasses.replace(b, extra=extra)
        new = dataclasses.replace(mesh, boundaries=B)
    else:
        depth = np.array(mesh.depth, float)
        depth[pairs[ok, 0]] = -v[ok]
        new = dataclasses.replace(mesh, node_attrs={**mesh.node_attrs, "depth": depth})
    return OpResult(new, "heights", info["set"], info)
