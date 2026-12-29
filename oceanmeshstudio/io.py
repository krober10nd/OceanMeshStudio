"""Reading and writing ADCIRC fort.14 (also .grd and .gr3), SCHISM hgrid.gr3 / hgrid.ll, Gmsh .msh as used by
WAVEWATCH III, and SMS 2dm meshes.

Readers are vectorized so that meshes of several million nodes load in seconds.  ADCIRC open and land boundary
strings, including weir node pairs and barrier heights, and SMS node strings are kept as `BoundaryString`s.

Author: Keith Roberts.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np

from . import numtext as NT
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


CONSTRAINTS_SUFFIX = ".constraints.txt"


def constraints_path(path):
    """The file beside a mesh file that keeps its constraint edges: <file>.constraints.txt."""
    p = Path(path)
    return p.with_name(p.name + CONSTRAINTS_SUFFIX)


def write_constraints(path, mesh: Mesh):
    """Write the mesh's constraint edges beside the mesh file, as pairs of node numbers (1-based, as in fort.14 and
    2dm files written here).  Returns the path, or None when the mesh has none."""
    if not len(mesh.constraints):
        return None
    c = constraints_path(path)
    with open(c, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"# OceanMeshStudio constraint edges of {Path(path).name}: node pairs that must stay element edges\n")
        fh.write(f"{len(mesh.constraints)}\n")
        np.savetxt(fh, mesh.constraints + 1, fmt="%d")
    return c


def read_constraints(path, mesh: Mesh) -> Mesh:
    """The mesh with the constraint edges from <file>.constraints.txt, if that file exists (its nodes are fixed)."""
    c = constraints_path(path)
    if not c.exists():
        return mesh
    rows = [ln.split() for ln in c.read_text(encoding="utf-8", errors="replace").splitlines()
            if ln.strip() and not ln.lstrip().startswith("#")]
    pairs = np.array([[int(a), int(b)] for r in rows if len(r) >= 2 for a, b in [r[:2]]], np.int64).reshape(-1, 2)
    if not len(pairs):
        return mesh
    ids = getattr(mesh, "node_ids", None)
    if ids is not None and len(ids) == mesh.n_nodes:
        lookup = np.full(max(int(ids.max()), int(pairs.max())) + 1, -1, np.int64)
        lookup[ids] = np.arange(mesh.n_nodes)
        idx = lookup[np.clip(pairs, 0, len(lookup) - 1)]
    else:
        idx = pairs - 1
    idx = idx[(idx >= 0).all(axis=1) & (idx < mesh.n_nodes).all(axis=1)]
    mesh.constraints = np.unique(np.sort(idx, axis=1), axis=0) if len(idx) else np.zeros((0, 2), np.int64)
    fx = mesh.fixed.copy()
    fx[np.unique(mesh.constraints)] = True
    mesh.fixed = fx
    mesh._cache.pop("locked", None)
    return mesh


def read_mesh(path, **kw) -> Mesh:
    p = Path(path)
    if p.suffix.lower() == ".2dm":
        return read_constraints(p, read_2dm(p, **kw))
    if p.suffix.lower() == ".msh":
        return read_gmsh(p, **kw)
    return read_constraints(p, read_fort14(p, **kw))          # .14, .grd, .gr3 (ADCIRC and SCHISM), .ll


def write_mesh(path, mesh: Mesh, fmt=None, constraints=False, **kw):
    """Write by extension (.2dm, .msh: WAVEWATCH III Gmsh, else fort.14), or fmt 'schism' for hgrid.gr3
    (with hgrid.ll when given lonlat=...).  constraints=True also writes the mesh's constraint edges to
    <file>.constraints.txt (fort.14 and 2dm); without them, a constraints file left from an earlier save of
    the same file is removed, since it would no longer match.  So is a record of changes (changes.py)."""
    p = Path(path)
    if fmt == "schism":
        return write_schism(p, mesh, **kw)
    if p.suffix.lower() == ".msh":
        return write_ww3(p, mesh, **kw)
    if p.suffix.lower() == ".2dm":
        out = write_2dm(p, mesh, **kw)
    else:
        kw.pop("lonlat", None)
        out = write_fort14(p, mesh, **kw)
    if constraints and len(mesh.constraints):
        write_constraints(p, mesh)
    elif constraints_path(p).exists():
        constraints_path(p).unlink()
    from .changes import path_of
    path_of(p).unlink(missing_ok=True)               # what was done to an earlier mesh of this name (changes.py)
    return out


# ----------------------------------------------------------------------------- ADCIRC fort.14
def _fort14_tables(path):
    """(title, node table, element table, the lines after them) of a fort.14 file."""
    b = np.fromfile(path, np.uint8)
    lines = lambda x: x.tobytes().decode("utf-8", errors="replace").splitlines()
    try:
        a = NT.line_starts(b, [1, 2])
        title, (ne, nn) = lines(b[:a[0]])[0].strip(), (int(v) for v in lines(b[a[0]:a[1]])[0].split()[:2])
        c, d = NT.line_starts(b, [2 + nn, 2 + nn + ne])
        nodes, elems = NT.table(b[a[1]:c], nn, 4), NT.table(b[c:d], ne, 5)
        if nodes is not None and elems is not None:
            return title, nodes, elems.astype(np.int64), lines(b[d:])
    except (ValueError, IndexError):
        pass
    with open(path, encoding="utf-8", errors="replace") as fh:       # lines of another make: one by one
        lines = fh.read().splitlines()
    ne, nn = (int(v) for v in lines[1].split()[:2])
    return lines[0].strip(), _numbers(lines[2:2 + nn], 4), _numbers(lines[2 + nn:2 + nn + ne], 5).astype(np.int64), lines[2 + nn + ne:]


def read_fort14(path, geographic=None) -> Mesh:
    title, nodes, elems, lines = _fort14_tables(path)
    nn = len(nodes)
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
    i = 0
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


def _rows(fh, columns, fmt):
    """Lines of numbers to a text file, as np.savetxt writes them ("%d" and "%.10f" several times faster)."""
    places = [None if f == "%d" else int(f[2:-1]) if f[:2] == "%." and f[-1] == "f" and f[2:-1].isdigit() else -1 for f in fmt]
    n = len(columns[0])
    if n > 1000 and all(p is None or 0 <= p <= 11 for p in places) and all(c.min() >= 0 for c, p in zip(columns, places) if p is None):
        fh.flush()
        if NT.write_rows(fh.buffer, [(lambda s, c=c: c[s], p) for c, p in zip(columns, places)], n):
            fh.buffer.flush()
            return
    np.savetxt(fh, np.column_stack(columns), fmt=fmt)


def write_fort14(path, mesh: Mesh, title=None, overwrite=False, depth_fmt="%.6f", xy_fmt="%.10f"):
    path = Path(path)
    if path.exists() and not overwrite:
        raise FileExistsError(f"{path} exists; pass overwrite=True")
    n, m = mesh.n_nodes, mesh.n_elems
    z = mesh.depth if mesh.depth is not None else np.zeros(n)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:      # same bytes on Windows and macOS
        fh.write(f"{title or mesh.title}\n{m} {n}\n")
        _rows(fh, [np.arange(1, n + 1), mesh.xy[:, 0], mesh.xy[:, 1], z], ["%d", xy_fmt, xy_fmt, depth_fmt])
        _rows(fh, [np.arange(1, m + 1), np.full(m, 3), *(mesh.tri + 1).T], ["%d"] * 5)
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


# ----------------------------------------------------------------------------- SCHISM
def write_schism(path, mesh: Mesh, title=None, overwrite=False, lonlat=None, depth_fmt="%.6f", xy_fmt="%.10f"):
    """SCHISM hgrid.gr3: the fort.14 layout, with land boundaries typed 0 (land) or 1 (island) and depth
    positive down.  Weirs (paired boundaries) have no SCHISM form: their front faces are written as land.
    With lonlat (node longitude/latitude), hgrid.ll is written beside it, the same file in longitude/latitude."""
    path = Path(path)
    if lonlat is not None:
        ll = path.with_name("hgrid.ll") if path.name == "hgrid.gr3" else path.with_suffix(".ll")
        for f in (path, ll):
            if f.exists() and not overwrite:
                raise FileExistsError(f"{f} exists; pass overwrite=True")
    bnd = []
    notes = []
    for b in mesh.boundaries:
        if b.kind == "open":
            bnd.append(BoundaryString("open", b.nodes, None))
        elif b.kind == "land":
            it = b.ibtype if b.ibtype is not None else 0
            if b.back is not None:
                notes.append("weir boundaries written as land (SCHISM has no paired weir boundaries)")
            island = it % 10 == 1 or it in (1, 11, 21)
            bnd.append(BoundaryString("land", b.nodes, 1 if island else 0))
    m2 = Mesh(mesh.xy, mesh.tri, mesh.node_attrs, {}, bnd, None, None, mesh.geographic, None, mesh.title)
    write_fort14(path, m2, title=title, overwrite=overwrite, depth_fmt=depth_fmt, xy_fmt=xy_fmt)
    out = [path]
    if lonlat is not None:
        ll = path.with_name("hgrid.ll") if path.name == "hgrid.gr3" else path.with_suffix(".ll")
        m3 = Mesh(np.asarray(lonlat, float), mesh.tri, mesh.node_attrs, {}, bnd, None, None, True, None, mesh.title)
        write_fort14(ll, m3, title=title, overwrite=overwrite, depth_fmt=depth_fmt, xy_fmt=xy_fmt)
        out.append(ll)
    return out, sorted(set(notes))


# ----------------------------------------------------------------------------- Gmsh 2 (WAVEWATCH III)
def write_ww3(path, mesh: Mesh, title=None, overwrite=False, lonlat=None):
    """WAVEWATCH III unstructured grid: Gmsh 2.0 ASCII with nodes (longitude, latitude, depth positive down),
    the open boundary nodes as points (type 15) and the triangles (type 2), as OceanMesh2D's writeww3."""
    path = Path(path)
    if path.exists() and not overwrite:
        raise FileExistsError(f"{path} exists; pass overwrite=True")
    if lonlat is None and not mesh.geographic:
        raise ValueError("WAVEWATCH III grids are in longitude/latitude: give the nodes' longitude/latitude (lonlat=...) "
                         "or project the mesh to longitude/latitude first")
    xy = mesh.xy if lonlat is None else np.asarray(lonlat, float)
    n, m = mesh.n_nodes, mesh.n_elems
    z = mesh.depth if mesh.depth is not None else np.zeros(n)
    ob = np.concatenate([b.nodes for b in mesh.boundaries if b.kind == "open"] or [np.zeros(0, np.int64)])
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("$MeshFormat\n2 0 8\n$EndMeshFormat\n$Nodes\n%d\n" % n)
        np.savetxt(fh, np.c_[np.arange(1, n + 1), xy, z], fmt=["%d", "%.8f", "%.8f", "%.5f"])
        fh.write("$EndNodes\n$Elements\n%d\n" % (m + len(ob)))
        if len(ob):
            np.savetxt(fh, np.c_[np.arange(1, len(ob) + 1), np.full(len(ob), 15), np.full(len(ob), 2),
                                 np.zeros(len(ob)), np.zeros(len(ob)), ob + 1], fmt="%d")
        k0 = len(ob)
        np.savetxt(fh, np.c_[np.arange(k0 + 1, k0 + m + 1), np.full(m, 2), np.full(m, 3), np.zeros(m),
                             np.arange(1, m + 1), np.zeros(m), mesh.tri + 1], fmt="%d")
        fh.write("$EndElements\n")
    return path


def read_gmsh(path, geographic=None) -> Mesh:
    """Gmsh 2 ASCII (WAVEWATCH III grids, or any triangle mesh): nodes x, y, z (z as depth), triangles, and
    point elements as one open boundary (in WAVEWATCH III these are the open boundary nodes)."""
    path = Path(path)
    lines = path.read_text(errors="replace").splitlines()
    def block(tag):
        i = next(k for k, l in enumerate(lines) if l.strip() == tag)
        cnt = int(lines[i + 1].split()[0])
        return lines[i + 2:i + 2 + cnt]
    nodes = block("$Nodes")
    a = _numbers(nodes, 4)
    ids = a[:, 0].astype(np.int64)
    lookup = np.full(ids.max() + 1, -1, np.int64)
    lookup[ids] = np.arange(len(ids))
    xy, z = a[:, 1:3].copy(), a[:, 3].copy()
    tris, pts = [], []
    for ln in block("$Elements"):
        t = ln.split()
        et, ntag = int(t[1]), int(t[2])
        v = [int(x) for x in t[3 + ntag:]]
        if et == 2:
            tris.append(v[:3])
        elif et == 15:
            pts.append(v[0])
    tri = lookup[np.asarray(tris, np.int64)]
    mesh = Mesh(xy, tri, {"depth": z}, title=path.stem, geographic=geographic)
    if pts:
        mesh.boundaries.append(BoundaryString("open", lookup[np.asarray(pts, np.int64)], None))
    return mesh
