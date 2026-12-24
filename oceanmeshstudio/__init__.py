"""OceanMeshStudio: coastal ocean mesh generation and improvement.

Build a mesh (OceanMesh2D style, multiscale):

    from oceanmeshstudio import Nest, Domain, SizeOptions, build_size, generate, load_layer, make_bc
    shore, outline = load_layer("shoreline.shp"), load_layer("domain.shp")
    D = Domain([Nest("outer", outline=outline.parts, shorelines=[shore], h0=1000, size=SizeOptions(dis=0.15, max_el=2e4)),
                Nest("bay", outline=[bay_ring], shorelines=[shore], dems=[load_layer("dem.tif")], h0=100,
                     size=SizeOptions(fs=3, wl=30, slp=15, fl=-1, g=0.15, dt=0))])
    mesh = generate(D, build_size(D), itmax=100)
    mesh, counts = make_bc(mesh, method="domain", domain=D)

Check and improve a mesh:

    from oceanmeshstudio import read_mesh, write_mesh, find_issues, improve
    mesh = read_mesh("fort.14")
    print(find_issues(mesh, dt=2.0))
    write_mesh("fort_improved.14", improve(mesh).mesh)

The viewer (both stages in the browser):  python -m oceanmeshstudio gui [mesh.14]

Author: Keith Roberts.
"""
from .io import read_mesh, write_mesh
from .issues import Thresholds, find_issues
from .mesh import BoundaryString, Mesh
from .operators import OPERATORS, apply
from .pipeline import DEFAULT_SEQUENCE, Objective, apply_on_region, hill_climb, improve
from .patch import extract_patch, reinsert, select_elements
from .geodata import load_layer, interp_depth
from .domain import Domain, Nest
from .edgefx import SizeOptions, build_size
from .meshgen import generate
from .rivers import flux_table, make_flow, node_shares, read_series, river_boundaries, set_flow, write_fort20
from .boundary import assign_boundary, boundary_path, delete_strings, fill_unlabelled, list_strings, make_bc
from .meshops import bound_courant, extract, merge, remesh_patch



def build_project(*a, **k):
    """Build the mesh of a saved project without the viewer (see headless.build_project)."""
    from .headless import build_project as build
    return build(*a, **k)


__version__ = "1.8.0"

_BUILD = None


def build_info():
    """Version and the commit this copy was made from: {"version", "commit", "dirty"}.  The commit comes from
    _commit.txt when `git archive` (or a GitHub zip download) has filled it in, else from git in a checkout,
    else "unknown"."""
    global _BUILD
    if _BUILD is not None:
        return dict(_BUILD)
    import subprocess
    from pathlib import Path
    here = Path(__file__).resolve().parent
    commit, dirty = "unknown", False
    try:
        stamped = (here / "_commit.txt").read_text().strip().split()[0]
        if stamped and not stamped.startswith("$Format"):
            commit = stamped[:12]
    except (OSError, IndexError):
        pass
    if commit == "unknown" and (here.parent / ".git").exists():
        try:
            run = lambda *a: subprocess.run(["git", *a], cwd=here.parent, capture_output=True, text=True, timeout=2)
            r = run("rev-parse", "--short", "HEAD")
            if r.returncode == 0 and r.stdout.strip():
                commit = r.stdout.strip()
                s = run("status", "--porcelain", "--untracked-files=no")
                dirty = s.returncode == 0 and bool(s.stdout.strip())
        except (OSError, subprocess.SubprocessError):
            pass
    _BUILD = {"version": __version__, "commit": commit, "dirty": dirty}
    return dict(_BUILD)


def version_text():
    b = build_info()
    c = "commit unknown" if b["commit"] == "unknown" else b["commit"] + (" modified" if b["dirty"] else "")
    return f"{b['version']} \u00b7 {c}"

__all__ = ["Mesh", "BoundaryString", "read_mesh", "write_mesh", "find_issues", "Thresholds", "OPERATORS", "apply",
           "hill_climb", "improve", "apply_on_region", "Objective", "DEFAULT_SEQUENCE", "extract_patch", "reinsert",
           "select_elements", "load_layer", "interp_depth", "Domain", "Nest", "SizeOptions", "build_size", "generate",
           "make_bc", "flux_table", "make_flow", "node_shares", "read_series", "river_boundaries", "set_flow", "write_fort20", "assign_boundary", "boundary_path", "fill_unlabelled", "delete_strings", "list_strings", "bound_courant", "extract", "merge",
           "remesh_patch", "build_info", "build_project"]
