# Change: Fixes from the review of pull request #1

Status: built 2026-12-20 on `dev-v1.5` (part of 1.5.0), at Keith's request, after the change
add-patches-shoreline-edits-and-cleanup. One commit.

## Why
The automated review of pull request #1 (`dev-v1.5` into `main`) left 61 threads open.
- Six were already fixed. Each has a reply naming the commit:
  - the vector edit session race;
  - deleting a vertex from a three-point ring;
  - stale part extents after point edits;
  - edited layers not kept in projects;
  - constraints inside a remeshed patch;
  - the Build constraint sets button.
- The rest are real defects, all in work new on this branch.

## What changes
- **Projects and files**
  - Projects keep the mesh's nodal attributes: a fort.13 beside the project mesh, plus their units, labels and the
    defaults the user set. Before this, reopening a project lost every attribute.
  - Undo and redo carry the attribute metadata with the mesh.
  - Reading a fort.13 drops the cached attribute colourings.
  - The built layers in a mesh's history are kept by name when a project reopens.
  - `oceanmeshstudio project`, `merge`, `courant`, `patch`, `bc` and `renumber` keep the constraint sidecar.
  - SCHISM: both hgrid.gr3 and hgrid.ll are checked before anything is written, and overwrite is honoured.
  - WAVEWATCH III: a planar mesh without longitude/latitude is refused (it was written in metres).
- **Coordinate systems**
  - A projection read from WKT or .prj without an EPSG code keeps its WKT, so it can be written and read again.
    Projecting a mesh to a custom Albers, polar stereographic or Mercator .prj failed before.
  - Systems read through pyproj keep their unit (US survey feet for EPSG:2263).
- **Viewer safety**
  - File names, paths and coordinate-system labels are inserted as text, never as HTML. A crafted .prj or file
    name could run script in the page before.
- **Vector checks and fixes**
  - One local frame per check, from a shared reference longitude, so east-west distances are not sheared (an
    850 m gap at 40 N read as 1,111 m). Gaps are measured exactly.
  - Duplicates compare ordered paths (reversal, and rotation of rings, allowed) and closure.
  - The first and last segments are neighbours only on rings, so an open bow-tie is a crossing.
  - Douglas-Peucker measures to the segment, not to its line.
  - Inserting on a ring's closing edge works in the viewer, and the closing edge is drawn.
- **Nodal attributes and tides**
  - Land-cover averages read the pixels around edge nodes too.
  - Unlisted classes take the table's default.
  - Directional roughness tiles stay within 40 million native pixels.
  - Polygons for attributes come from closed rings only.
  - A raster attribute on a planar mesh with no coordinate system gets a message, not an error.
  - The colouring on the map is read again after an attribute is removed or a fort.13 read.
  - Choosing a land-cover table file shows it at once.
  - Saving a table has its overwrite box.
  - The elevation stack stays a choice however many models are included.
  - Tidal databases are opened once and read by window, one constituent at a time.
  - A point is wet when its complex elevation is not zero (a zero real part is a 90 degree phase).
  - Times with a time zone are taken in UTC.
- **Meshing, constraints and nests**
  - Constraint nodes are always fixed.
  - Merging holds both meshes' constraints through cleaning and smoothing.
  - The lock distance measures edges within each boundary loop (an island added a false long edge before).
  - A sparse constraint line crossing a nest is cut at the nest's surroundings.
  - A segment across a nest edge stays in both nests' sets.
  - Ticking a constraint in a nest card marks the domain out of date.
  - Generate mesh with no set ticked keeps no constraints.
  - A nest whose outline is the data's extent passes the size checks.
  - The node estimate scales the size options' own h0 and picks its factor from the uncapped grid.
  - Corrupt LZW data is refused instead of looping.
  - The recipe records the elevation stack order, so reordering marks Generate mesh out of date.
  - A nest-zone answer for a nest no longer shown is dropped.
  - The guide's screenshot script reads its inputs and says which are missing.

## Impact
- Specs:
  - `mesh-io`: Project files, SCHISM hgrid, WAVEWATCH III Gmsh (modified).
  - `viewer`: File text shown as text (added).
  - `coordinate-systems`: Named systems (modified).
  - `vector-data`: Check for meshing (modified).
  - `mesh-generation`: Generate (modified).
- Code:
  - `gui/server.py`, `gui/index.html`;
  - `crs.py`, `io.py`, `vectors.py`, `tides.py`, `nodal.py`, `edgefx.py`, `meshops.py`, `mesh.py`, `constraints.py`,
    `tiff.py`, `cli.py`;
  - `docs/tools/ecgc_screenshots.js`.
- Tests:
  - `tests/test_review_fixes.py` (19);
  - browser check `escape_text.js`;
  - the Douglas-Peucker test measures both lines in one frame.
- Numbers: the ECGC quick estimate (87,353 nodes) changes with the uncapped factor. It is measured again with the other
  ECGC numbers on Keith's machine.
