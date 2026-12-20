# Change: Workflows and viewer polish (elevation model stacks, wind forcing, mesh nesting, inspection)

Status: built 2026-12-19 on `dev-v1.5` as part of 1.5.0, parts A to F one commit each; tested (161 tests, with headless-browser checks of every part) and in the guide; folded into `openspec/specs/`.

## Why
Using 1.5 on real projects showed gaps in three everyday workflows and a set of viewer rough edges:

* Several elevation models (a global grid plus regional surveys) cannot be ordered: each nest and the
  bathymetry step take them in load order, and the *first* one wins where they overlap, the opposite of
  OceanMesh2D, where `msh.interp(m, {coarse, fine})` applies them in turn so the finest, listed last, wins.
* Storm-surge set-ups need wind forcing (parametric hurricane vortices); the fort.15 writer can carry `NWS`
  and `WTIMINC` but nothing in the viewer sets them or prepares the track file (fort.22).
* Nesting finished meshes into a parent (OceanMesh2D `msh.plus`) is our usual alternative to multiscale
  meshing, but today it is one "merge a file" button with a single gap setting and no picture of where the
  meshes will be stitched or smoothed.
* Viewer polish: the Manning's n lookup is hidden; no version or commit is shown; no hold-to-pan; no
  shortcut for element quality labels or for inspecting values; layers do not say their projection and
  resolution; the tab icon is an old globe; the mesh layer cannot be renamed or shown with no colouring;
  and the element box cannot be closed.

## What Changes
Numbers in brackets are Keith's request numbers (his list used 7 and 8 twice; the second ones are 7b, 8b).

1. **Manning's n mapping on view [1]**: the land-cover panel shows the chosen lookup table (class, name,
   Manning's n, canopy, roughness length) and the default row; cells can be edited, the edited table is
   used by Apply and can be saved as a table file. Each attribute's default value is shown and editable.
2. **Version and commit under the logo [2]**: small text "1.5.0 · a1b2c3d" (and "modified" for a checkout
   with uncommitted edits), also from `oceanmeshstudio --version`. The commit comes from `git` in a
   checkout, or from a file that `git archive` (GitHub zip downloads) fills in, or a file written when a
   release is built; otherwise "commit unknown".
3. **Hold Space to pan [3]**: while Space is held, a left drag pans the map in every mode (drawing,
   selecting, moving nodes, editing shapes), with a grab cursor; releasing Space returns to the mode.
4. **Shortcut for element quality labels [4]**: `L` shows or hides the values inside elements, remembering
   the last choice (quality or the colouring field).
5. **Projection and resolution of input layers [5]**: every vector and raster row in Inputs (and its layer
   details) shows its coordinate system and horizontal resolution in its own units: cell size for rasters
   (with metres alongside when the units are degrees), and the median and smallest point spacing for vector
   layers.
6. **Elevation model stacks [6]**: loading two or more elevation models makes a stack, edited in a new
   *Elevation models* window: drag to reorder, tick to include, see each model's footprint and cell size.
   Default order is coarsest to finest; later models take precedence wherever they have data. The stack is
   virtual (like a GDAL VRT): nothing is mosaicked; each lookup reads only the windows it needs from each
   member. Nests (domain and size functions), bathymetry interpolation and "from a raster" nodal attributes
   all use the stack. Stacks are kept in project files; GDAL `.vrt` files come later.
7. **Wind forcing [7]**: a basic *Wind* part of Run control: none, parametric vortex from a best track
   (NWS 8 symmetric Holland, NWS 20 generalized asymmetric Holland, whose fort.22 the user prepares with
   ADCIRC's `aswip`, not ported), or gridded OWI files (NWS 12);
   WTIMINC and the meteorological ramp written as OceanMesh2D Make_f15 writes them; the best track (ATCF)
   read, clipped to the run and drawn on the map with times; checks that the track covers the run and the
   mesh is geographic. Not exhaustive by design.
8. **Inspect mode [8]**: `X` (or a toolbar button) turns on inspection: hovering shows the value of the
   active colouring at the cursor (node values for node quantities such as topobathymetry and nodal
   attributes, with the element's three node values; element values for element quantities such as
   quality, size or Courant number); clicking pins the read-out.
9. **OceanMeshStudio tab icon [7b]**: the browser tab uses the OceanMeshStudio icon from `docs/logo`
   instead of the old globe.
10. **Mesh layer: rename and display choices [8b]**: the mesh layer's name can be edited (kept in the
    project file and written as the fort.14 title line); its display options gain a quick choice:
    *colour and edges*, *edges only*, *edge lengths only*, *nothing*.
11. **Nested meshes with blend zones [9]**: a *Nest meshes* panel builds an ordered list of meshes (parent
    first, each later mesh on top), each drawn as a layer with its footprint, its blend zone and its lock
    distance. The blend zone is where parent elements are removed, the gap filled with sizes graded
    between the two meshes, and the nodes smoothed; beyond the lock distance nodes stay fixed. Defaults
    (zone 3 parent elements wide, lock at twice the nest's largest edge) are adjusted by dragging on the
    map or with the step's controls (width, lock, gradation, smoothing, or a drawn polygon), and the
    drawing follows every change. Preview each step, then merge all in order, undoably. Depths and nodal attributes carried by
    nearest node; weirs and boundaries outside the zones kept. Builds on the existing `meshops.merge`.
12. **Element box closes [10]**: the element box (and other boxes over the map) no longer passes clicks
    through to the map, so *close* works; it also gets a minimize button and closes with Esc.

## Upstream changes on dev-v1.5 (Copilot review, commits 7593b43 and 2791743)
Made on GitHub after the 1.5 work; already in the archived 1.5 plan (task 7.1) but not yet in the specs:

* Albers: longitude differences wrapped, so meshes across the antimeridian project correctly.
* Mercator: latitudes at or beyond the poles give no position (NaN) instead of being clipped to 89.5
  degrees; projecting a mesh with such nodes is refused.
* Polar stereographic from well-known text: north or south decided by the reference latitude only.
* EPSG:5069 (NAD27 Conus Albers) removed from the built-in table: it needs pyproj (datum shift).
* fort.15: tidal forcing requires a geographic mesh; auxiliary longitude/latitude no longer changes ICS.
* Raster values for nodal attributes: cells without data no longer overwrite node values.
* Vector fixes: self-crossing rings keep the larger loop; an empty list of fixes means none; fixed copies
  are not tied to the source file path.

This change folds the first and fifth into the specs (`coordinate-systems`, `run-control`), because wind
forcing (7) inherits the geographic-mesh rule. The rest are fixes below the level of the specs.

## Impact
* Specs: `viewer` (modified: Branding, Keyboard and Stop, Layers; added: version label, inspect mode,
  floating boxes, mesh layer display), `nodal-attributes` (modified: Lookup tables), `data-readers`
  (added: Elevation model stacks; modified: Bathymetry), `sizing-and-domain` (modified: Multiscale nests),
  `run-control` (modified: fort.15; added: Wind forcing), new `mesh-merging`, `coordinate-systems`
  (modified: Named systems).
* Code: `gui/index.html`, `gui/server.py`, `geodata.py` (stack), `grid.py` (`elevation_on_grid` order),
  `domain.py`, `edgefx.py`, `nodal.py`, `fort15.py`, new `wind.py` (best track, fort.22), `meshops.py`,
  `__init__.py` (version and commit), `cli.py`, `.gitattributes`, `docs/GUIDE.md`, tests.
* Behaviour change: where elevation models overlap in a nest, the finest now wins by default (was: the
  first loaded). Single-model set-ups, including the ECGC example, are unchanged.
* Dependencies: none added (numpy and scipy).
