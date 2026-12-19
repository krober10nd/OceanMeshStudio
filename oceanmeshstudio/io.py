"""Reading and writing ADCIRC fort.14 (also .grd and .gr3) and SMS 2dm meshes.

Readers are vectorized so that meshes of several million nodes load in seconds.  ADCIRC open and land boundary
strings, including weir node pairs and barrier heights, and SMS node strings are kept as `BoundaryString`s.

Author: Keith Roberts.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np

from .mesh import BoundaryString, Mesh


def _numbers(lines, ncol):
    """Parse whitespace separated numbers from a list of lines into an (len(lines), ncol) array."""
    text = " ".join(lines)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            a = np.fromstring(text, sep=" ")
        except Exception:
            a = np.array(text.split(), float)
    if a.size != len(lines) * ncol:      # ragged lines: fall back to the first ncol columns of each
        a = np.array([[float(v) for v in ln.split()[:ncol]] for ln in lines])
    return a.reshape(len(lines), ncol)


def read_mesh(path, **kw) -> Mesh:
    p = Path(path)
    if p.suffix.lower() == ".2dm":
        return read_2dm(p, **kw)
    return read_fort14(p, **kw)


def write_mesh(path, mesh: Mesh, **kw):
    p = Path(path)
    if p.suffix.lower() == ".2dm":
        return write_2dm(p, mesh, **kw)
    return write_fort14(p, mesh, **kw)


# ----------------------------------------------------------------------------- ADCIRC fort.14
def read_fort14(path, geographic=None) -> Mesh:
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    title = lines[0].strip()
    ne, nn = (int(v) for v in lines[1].split()[:2])
    nodes = _numbers(lines[2:2 + nn], 4)
    elems = _numbers(lines[2 + nn:2 + nn + ne], 5).astype(np.int64)
    if not np.all(elems[:, 1] == 3):
        raise ValueError("only triangular elements are supported")
    ids = nodes[:, 0].astype(np.int64)
    lookup = np.full(ids.max() + 1, -1, np.int64)
    lookup[ids] = np.arange(nn)
    tri = lookup[elems[:, 2:5]]
    if (tri < 0).any():
        raise ValueError("an element refers to an undefined node")
    mesh = Mesh(nodes[:, 1:3], tri, {"depth": nodes[:, 3]}, {}, [], geographic=geographic, title=title)
    mesh.node_ids, mesh.elem_ids = ids, elems[:, 0]

    # boundary section (optional)
    i = 2 + nn + ne
    try:
        if i < len(lines) and lines[i].strip():
            nope = int(lines[i].split()[0]); i += 2                       # NOPE, NETA
            for _ in range(nope):
                parts = lines[i].split(); i += 1
                nv = int(parts[0]); ib = int(parts[1]) if len(parts) > 1 and parts[1].lstrip("-").isdigit() else None
                nd = np.array([int(lines[i + k].split()[0]) for k in range(nv)]); i += nv
                mesh.boundaries.append(BoundaryString("open", lookup[nd], ib))
            nbou = int(lines[i].split()[0]); i += 2                       # NBOU, NVEL
            for _ in range(nbou):
                parts = lines[i].split(); i += 1
                nv, ib = int(parts[0]), int(parts[1])
                rows = [lines[i + k].split() for k in range(nv)]; i += nv
                nd = np.array([int(r[0]) for r in rows])
                extra = [" ".join(r[1:]) for r in rows] if any(len(r) > 1 for r in rows) else None
                back = None
                if extra is not None and ib in (4, 24, 5, 25):           # weir: second column is the back node
                    back = lookup[np.array([int(r[1]) for r in rows])]
                b = BoundaryString("land", lookup[nd], ib, extra, back)
                mesh.boundaries.append(b)
    except (IndexError, ValueError) as exc:
        warnings.warn(f"boundary section of {path} could not be read completely ({exc}); boundaries dropped")
        mesh.boundaries = []
    return mesh


def write_fort14(path, mesh: Mesh, title=None, overwrite=False, depth_fmt="%.6f", xy_fmt="%.10f"):
    path = Path(path)
    if path.exists() and not overwrite:
        raise FileExistsError(f"{path} exists; pass overwrite=True")
    n, m = mesh.n_nodes, mesh.n_elems
    z = mesh.depth if mesh.depth is not None else np.zeros(n)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:      # same bytes on Windows and macOS
        fh.write(f"{title or mesh.title}\n{m} {n}\n")
        np.savetxt(fh, np.c_[np.arange(1, n + 1), mesh.xy, z], fmt=["%d", xy_fmt, xy_fmt, depth_fmt])
        np.savetxt(fh, np.c_[np.arange(1, m + 1), np.full(m, 3), mesh.tri + 1], fmt="%d")
        opn = [b for b in mesh.boundaries if b.kind == "open"]
        lnd = [b for b in mesh.boundaries if b.kind == "land"]
        if not opn and not lnd:
            return
        fh.write(f"{len(opn)} = Number of open boundaries\n{sum(len(b.nodes) for b in opn)} = Total number of open boundary nodes\n")
        for b in opn:
            fh.write(f"{len(b.nodes)} {b.ibtype if b.ibtype is not None else ''}\n".replace(" \n", "\n"))
            fh.write("".join(f"{v + 1}\n" for v in b.nodes))
        fh.write(f"{len(lnd)} = Number of land boundaries\n{sum(len(b.nodes) for b in lnd)} = Total number of land boundary nodes\n")
        for b in lnd:
            fh.write(f"{len(b.nodes)} {b.ibtype if b.ibtype is not None else 0}\n")
            back = b.back
            for k, v in enumerate(b.nodes):
                if b.extra is not None:
                    rest = b.extra[k].split()
                    if back is not None and len(rest):
                        rest[0] = str(int(back[k]) + 1)
                    fh.write(f"{v + 1} {' '.join(rest)}\n")
                else:
                    fh.write(f"{v + 1}\n")


# ----------------------------------------------------------------------------- SMS 2dm
def read_2dm(path, geographic=None) -> Mesh:
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    nd = [ln[2:] for ln in lines if ln.startswith("ND ")]
    e3 = [ln[3:] for ln in lines if ln.startswith("E3T")]
    if any(ln.startswith(c) for ln in lines for c in ("E4Q", "E6T", "E8Q", "E9Q")):
        raise ValueError("only triangular (E3T) elements are supported")
    title = next((ln.split(None, 1)[1].strip().strip('"') for ln in lines if ln.startswith("MESHNAME") and len(ln.split()) > 1), "mesh")
    nodes = _numbers(nd, 4)
    ids = nodes[:, 0].astype(np.int64)
    lookup = np.full(ids.max() + 1, -1, np.int64)
    lookup[ids] = np.arange(len(ids))
    ncol = len(e3[0].split()) if e3 else 5
    el = _numbers(e3, ncol).astype(np.int64)
    tri = lookup[el[:, 1:4]]
    if (tri < 0).any():
        raise ValueError("an element refers to an undefined node")
    mat = el[:, 4] if ncol > 4 else np.ones(len(el), np.int64)
    # SMS 2dm stores elevation (positive up); depth is kept positive down like ADCIRC
    mesh = Mesh(nodes[:, 1:3], tri, {"depth": -nodes[:, 3]}, {"material": mat}, [], geographic=geographic, title=title)
    mesh.node_ids, mesh.elem_ids = ids, el[:, 0]
    # node strings: NS cards, a negative id ends a string
    cur = []
    for ln in lines:
        if ln.startswith("NS "):
            for tok in ln.split()[1:]:
                v = int(tok)
                cur.append(abs(v))
                if v < 0:
                    mesh.boundaries.append(BoundaryString("nodestring", lookup[np.array(cur)]))
                    cur = []
                    break
    return mesh


def write_2dm(path, mesh: Mesh, overwrite=False):
    path = Path(path)
    if path.exists() and not overwrite:
        raise FileExistsError(f"{path} exists; pass overwrite=True")
    n, m = mesh.n_nodes, mesh.n_elems
    z = -mesh.depth if mesh.depth is not None else np.zeros(n)
    mat = mesh.elem_attrs.get("material", np.ones(m, np.int64))
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f'MESH2D\nMESHNAME "{mesh.title}"\n')
        np.savetxt(fh, np.c_[np.arange(1, m + 1), mesh.tri + 1, mat], fmt="E3T %d %d %d %d %d")
        np.savetxt(fh, np.c_[np.arange(1, n + 1), mesh.xy, z], fmt=["ND %d", "%.12g", "%.12g", "%.8g"])
        for b in mesh.boundaries:
            ids = (b.nodes + 1).astype(np.int64)
            ids[-1] = -ids[-1]
            for k in range(0, len(ids), 10):
                fh.write("NS " + " ".join(map(str, ids[k:k + 10])) + "\n")
