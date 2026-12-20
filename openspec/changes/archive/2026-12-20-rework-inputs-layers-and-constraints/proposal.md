# Change: Fast large elevation models, a layer tree grouped by mesh, and constraints as their own Build step

Status: built 2026-12-20 on `dev-v1.5` (part of 1.5.0), at Keith's request, in six commits (parts A to F). Decisions: distance and feature size are one
exclusive choice; the fast copy goes in the cache folder; constraint sets export and import as shapefiles (GeoJSON
too); the layer tree is grouped by mesh.

## Why
1. **Large elevation models take far too long to add.** The FEMA Region 3 elevation model
   (`FEMA_R3_DEM_v1_10m_NAD83_2011.tif`: 32,556 x 38,159 cells of 32-bit floats, LZW compression, 4.36 GB on disk,
   4.97 GB once decoded, with a 1.19 GB `.ovr` overview file beside it) is read in full when it is added. To draw
   it, the layer builds a preview of about 1,600 pixels, which takes every 24th row and column. In a tiled file every
   block holds some of those rows, so every block is decoded. The built-in LZW decoder is a Python loop: it decodes
   about 2.8 MB/s on the 2-core test machine (zlib, which is written in C, does 276 MB/s). One pass over this file
   takes about 30 minutes. The overview levels that ArcGIS already wrote are ignored, and nothing shows how far the
   read has got. Reads at full resolution later on (a nest's size function, bathymetry) go through the same slow
   decoder.
2. **Layers look active before anything exists.** On an empty viewer, every group and the "Mesh (none yet)" row are
   ticked and the issue-marker explanation is open.
3. **The layer list does not show where things came from.** Inputs, built layers and meshes sit in separate groups.
   Nothing shows which shoreline, outline and elevation model a meshing boundary, size function, constraint set or
   mesh was made from, or in what order.
4. **Boundaries are made by default after generation.** This confuses new users (land and open boundaries appear
   before they have looked at the mesh). Keith also asked whether cleaning affects the constraints. Cleaning now
   leaves them alone, but only because constraint nodes carry a "fixed" flag:
   - fixed nodes are never moved;
   - elements that touch them are never deleted;
   - an edge between two fixed nodes is never flipped.
   On a test mesh, 29 of 29 constraint edges survived cleaning. The flag is not saved in fort.14, though, so after a
   save and reload the improvement tools can move constraint nodes. The flip rule also locks any edge between two
   fixed nodes, even one that is not a constraint segment.
5. **Constraints are buried in the Generate step.** They are resampled on the fly at generation, can be previewed but
   not edited, and are not kept anywhere. Keith wants them to be a first-class operation: shoreline or other line
   layers with the constraint role, plus a nest and a size function, produce a constraint set. That set is checked,
   edited by hand (nodes and edges, as the triangulation is edited in Improve mesh) and then chosen in Generate mesh.
6. **"Mesh size (edgefx)"**: the abbreviation in parentheses adds nothing for the user.
7. **Size settings can work against each other without saying so.**
   - The distance and feature size functions are both offered. Distance is on by default (0.15), so turning on
     feature size still leaves distance in force. Near the shore the smaller distance sizes win, and feature size has
     little effect.
   - The maximums (max_el, max_el_ns, size bounds by elevation, attractor and channel sizes) are typed in without the
     nest's smallest size (h0) in view, so a maximum below h0, or a limit that can never take effect, goes unnoticed.

## What changes
Seven parts, one commit each (lettered as in `tasks.md`):

- **A. Large elevation models: fast reads and a progress bar with elapsed time.**
  - The preview comes from the file's overview levels (internal ones or a GDAL/ArcGIS `.ovr` file), reading the
    coarsest level fine enough for the preview.
  - Blocks are decoded in parallel worker processes (standard library) when there are many of them.
  - imagecodecs, if installed, decodes LZW in C; it is optional and detected at run time, as rasterio is.
  - An optional **fast copy** rewrites a slow file once into the cache, as Deflate tiles with overviews. After that,
    reads at full resolution run at zlib speed.
  - Every long action reports its stage, the share done, elapsed time and an estimate of the time left. The busy box
    shows these as a progress bar, for example "Reading FEMA_R3_DEM... blocks 1,204 of 4,800, 1:32 elapsed, about
    4:10 left". Adding a raster can be stopped.
- **B. Empty start and plain step names.**
  - With nothing loaded or built, no layer row or group is ticked, and group explanations are folded.
  - Rows switch on when their first content arrives.
  - Step 3 is called "Mesh size" ("(edgefx)" is dropped here and from the size-function layer's name).
- **C. Boundaries not made by default; constraints kept with the mesh.**
  - "make boundaries" starts unticked. The Boundaries button in Next steps stays.
  - The mesh records its constraint segments (`mesh.constraints`), so the flip rule applies to them only. The
    segments are kept through undo, save and reload of a project, and every operator. Operators also carry the
    segments in fort.14 and 2dm files by an optional sidecar file.
  - The generation log reports constraint edges before and after cleaning. A loss names the step that caused it.
- **D. Size settings checked against each other.**
  - Distance and feature size become one choice ("from the shoreline: distance / feature size / neither"), so both
    can no longer be on.
  - The size form shows the nest's smallest size (h0) and the range of sizes the settings allow.
  - Each setting that conflicts with another, or can never take effect, is flagged next to it with the reason. A
    maximum below h0 is an error that stops the build. The other conflicts are warnings.
  - Settings across nests (an outer nest's maximum compared with a finer nest's h0, gradation across a nest edge)
    are checked when the size function is built.
- **E. Constraints as a Build step.**
  - A new step, **4 Constraints**, sits between Mesh size and Generate mesh. For each nest it builds a **constraint
    set** from the constraint layers ticked for that nest, resampled by the size function and cleaned (collar, gap to
    the boundary, short pieces), as now.
  - The set is a layer of nodes and edges. Kept and dropped pieces are drawn as in today's preview.
  - The set is edited by hand with the tools of Edit by hand: move nodes, insert or delete nodes, add or delete
    edges, split or join chains, draw a new constraint line. Every edit is checked live (spacing against the size
    function, too close to the boundary, crossings) and can be undone.
  - Sets are saved in projects and can be exported or imported as shapefiles or GeoJSON of lines whose vertices are
    the nodes (no resampling on the way back, so hand edits are kept).
  - Generate mesh asks which constraint set(s) to enforce (or none) by layer association.
  - A set built from an older size function or domain shows the red cross. Rebuilding a set that has been edited by
    hand asks before discarding the edits. The set can also be kept as it is.
- **F. Layer tree grouped by mesh** (Keith's choice among three layouts, to avoid repeating layers).
  - Inputs stay a flat list at the top.
  - Each mesh is a collapsible branch listing, in build order, what it was made from and what was done to it:
    meshing boundary, size function, constraint sets (each with its tick and settings), generation (with its
    settings), then later steps (bathymetry, boundaries, edits). Each layer appears once.
  - Built layers not yet used by a mesh sit in a branch "Current build (no mesh yet)", which becomes the new mesh's
    branch when it is generated.
  - Selecting an input highlights every step in every mesh branch that used it; each step names its inputs.
  - Basemap and graticule stay in Imagery. Layers with no role stay in Other data.

## Impact
- Specs:
  - `data-readers`: Rasters (modified); Overviews and fast copy (added).
  - `viewer`: Two stages, Layers, Build step focus and Build step status (modified); Progress and elapsed time, Empty
    start, Layer tree grouped by mesh (added).
  - `mesh-generation`: Generate (modified); Constraints kept and dropped (removed, moved to `constraints`).
  - `constraints` (new capability).
  - `sizing-and-domain`: Size functions (modified); Size settings checked against each other (added).
  - `boundaries`: Make and edit boundaries (modified).
- Code:
  - `tiff.py`: overviews, `.ovr`, parallel blocks, imagecodecs hook.
  - `geodata.py`: preview from overviews, fast copy, progress.
  - New `progress.py`.
  - `constraints.py`: `ConstraintSet` editing, saving, shapefile and GeoJSON.
  - `mesh.py`: `constraints` field.
  - `operators.py` and `meshops.py`: constraint segments carried through.
  - `edgefx.py`: settings check.
  - `meshgen.py`.
  - `gui/server.py`: progress route without the state lock, constraint step and edit routes, lineage records.
  - `gui/index.html`.
  - `io.py`: sidecar.
  - `cli.py`: `oceanmeshstudio fastcopy`.
- Tests: library and `State` tests per part; browser checks `empty_start.js`, `progress.js`, `size_conflicts.js`,
  `constraint_step.js`, `constraint_edit.js`, `layer_tree.js`; guide text and pictures retaken.
- Dependencies: none added. imagecodecs is optional, like rasterio.
- Behaviour change: generation no longer makes boundaries unless ticked. Projects saved before this change open
  with their constraint layers kept as they were. Their constraints become a constraint set the first time step 4 is
  run.
