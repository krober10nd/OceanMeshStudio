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
from .boundary import assign_boundary, boundary_path, fill_unlabelled, make_bc
from .meshops import bound_courant, extract, merge, remesh_patch

__version__ = "1.0.0"
__all__ = ["Mesh", "BoundaryString", "read_mesh", "write_mesh", "find_issues", "Thresholds", "OPERATORS", "apply",
           "hill_climb", "improve", "apply_on_region", "Objective", "DEFAULT_SEQUENCE", "extract_patch", "reinsert",
           "select_elements", "load_layer", "interp_depth", "Domain", "Nest", "SizeOptions", "build_size", "generate",
           "make_bc", "assign_boundary", "boundary_path", "fill_unlabelled", "bound_courant", "extract", "merge",
           "remesh_patch"]
