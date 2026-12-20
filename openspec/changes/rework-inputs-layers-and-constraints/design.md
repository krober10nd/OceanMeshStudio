# Design: rework-inputs-layers-and-constraints

## A. Reading large elevation models

### Where the time goes now
`_register_layer` calls `RasterLayer.render_merc()`. That calls `preview()`, which reads the whole grid at
`step = ceil(max(w, h) / 1600)` (24 for the FEMA Region 3 file). `tiff.read_window` decodes every block that holds
a selected row and, in tiled files, a selected column. With 128- or 256-cell tiles and a step of 24, every block is
selected. LZW goes through `lzw_decode`, a Python loop at about 2.8 MB/s of output on the 2-core test machine. That
is about 30 minutes for 4.97 GB. All of this happens inside the POST handler while `State.lock` is held, so the page
cannot even ask how far it has got.

### Order of remedies (each one optional and falling back to the next)
1. **Overviews for anything coarse.**
   - `tiff.read_info` walks the whole IFD chain (it stops after the first today) and keeps reduced-resolution
     images: NewSubfileType bit 0, as GDAL and ArcGIS write them.
   - When `<file>.ovr` exists, it is opened as a TIFF and its IFDs are added as further levels.
   - `read_window(step=s)` uses the coarsest level whose decimation factor is at most `s`, scaling rows and columns
     to that level.
   - Levels are matched to the full grid by their width and height ratios. A level that does not divide evenly is
     still used, with cell centres mapped through the ratio.
   - A preview of 1,600 pixels from a 16x level of the FEMA file reads about 19 MB, against 4.97 GB now.
2. **Faster block decoding.**
   - If `imagecodecs` imports, its `lzw_decode` (C) replaces ours. It is optional and detected at run time, as rasterio
     is.
   - Our own decoder is rewritten so that each table entry is an (offset, length) slice of the output buffer, with no
     byte-string concatenation. The aim is 2 to 3 times faster. That is still slow, so it matters only as the last
     fallback.
3. **Parallel blocks.**
   - Reads that touch more than about 64 compressed blocks are split by block rows over a
     `concurrent.futures.ProcessPoolExecutor`. Workers get `cpu_count() - 1` processes, at most 16.
   - The workers are module-level functions that open the file themselves, so Windows `spawn` works.
   - Small reads stay in the calling thread.
   - The pool starts once per session and is shut down at exit.
   - `cancel.check()` runs between batches of blocks. The workers finish their current block and their results are
     dropped.
   - Keith's Ryzen 9 8945HX has 16 cores, so one pass over the FEMA file should take a few minutes instead of half an
     hour.
4. **Fast copy (optional, once per file).**
   - `oceanmeshstudio fastcopy <file>`, or the layer row's menu "Make a fast copy...", writes the grid as 512 x 512
     Deflate tiles with predictor 3 and internal overviews at 2, 4, ... 64.
   - The copy goes to the cache folder, `previews/` beside the current `.npy` previews, keyed by path, size and
     modification time.
   - The layer then reads from the copy, and the row says so.
   - The disk needed is shown before starting (about the decoded size times the Deflate ratio; for the FEMA file
     somewhere near 3 GB).
   - It is offered automatically when a file is LZW or uncompressed, is larger than 1 GB, and has no imagecodecs.
   - Never made without the user's say.

Previews from overviews are cached like the existing `.npy` previews. A second add of the same file is instant.

### Progress
- New `progress.py`, beside `cancel.py`: `start(label)`, `stage(text, total=None)`, `advance(n=1)`, `done()`, and a
  thread-safe `snapshot()` → `{label, stage, done, total, fraction, elapsed_s, eta_s}`.
- The estimate of time left uses the average rate over the current stage, and only after 3 s and 2 % of the stage.
- Long library loops call `advance`, often in the same places as `cancel.check()`: block decoding, the domain, the
  size function, generation, bathymetry, contours.
- `GET /api/progress` reads `snapshot()` without taking `State.lock`.
- `busy()` in the page polls it every 500 ms while the busy box is open. It shows a bar (indeterminate until a total
  is known), the stage text, "1:32 elapsed" and "about 4:10 left" (left out until there is an estimate).
- Generation keeps its own `/api/job` log but also reports through `progress`.

## C. Constraint segments recorded on the mesh
- `Mesh.constraints`: an (m, 2) int array of node pairs, empty by default.
- `derive()` and `subset_elements()` carry it through the node mapping. A segment survives if both nodes survive and
  are still joined by an edge. Otherwise it is dropped and counted in the operator's result.
- The flip guard in `operators.py` uses `mesh.constraints` in place of "both ends fixed".
- Constraint nodes stay `fixed`.
- Projects store `constraints`.
- fort.14 and 2dm writers optionally write `<name>.constraints.txt` (pairs of node numbers), and readers pick it up if
  present.
- The generation log prints "constraint edges: N of N after generation, N of N after cleaning". The second count
  names the operator that removed any.

## D. Checking size settings
`edgefx.check_options(nest, options, others) -> [Issue(level, field, message)]` is pure and fast, so it runs as the
user types (POST `/api/size_check`). Rules, each with its message:

| Rule | Level |
|---|---|
| Distance and feature size cannot both be on: the form offers one choice; old projects with both keep feature size and say so | (structural) |
| max_el < h0 | error |
| max_el_ns < h0 | error |
| max_el_ns >= max_el (it can never take effect) | warning |
| any elevation-range maximum < h0 | error |
| overlapping elevation ranges with different values | warning |
| size bounds by elevation with min < h0 (raised to h0) | warning |
| size bounds by elevation with max < min | error |
| channels min_el_ch < h0 (raised to h0) | warning |
| an attractor's min < h0 of every nest it lies in (raised to h0) | warning |
| an attractor's max < its min | error |
| Courant limit: in the deepest water the largest Courant number needs elements larger than h0, or larger than max_el; in shallow water the smallest Courant number needs elements below h0 (checked at build, with the elevation model) | warning, giving the size needed |
| outer nest's max_el < an inner nest's h0 | warning |
| gradation g so small that the step from a finer nest's h0 to this nest's h0 cannot fit inside the inner nest's blend width | warning |

The form header reads "Smallest size in this nest (h0): 30 m · sizes allowed: 30 m to 5,000 m". Errors disable
Build size function and list themselves above the button.

## E. Constraint sets
- `ConstraintSet` (constraints.py) gains:
  - `nest` (index);
  - `source` (layer ids and settings);
  - `built_from` (signatures of domain and size function);
  - `edited` (bool);
  - `to_shapefile()` / `from_shapefile()` (a line shapefile of the chains, attributes nest, chain and closed, plus
    a point shapefile of the nodes) and `geojson()` / `from_geojson()`;
  - edit methods that each return a new set: `move(i, xy)`, `insert(seg, xy)`, `delete_node(i)` (joins neighbours),
    `add_edge(i, j)`, `delete_edge(k)`, `split(i)`, `add_line(xy[])` (resampled by the size function).
- A `check()` recomputes, near the edit, the fates and three flags:
  - spacing against the size function: too dense below 0.5 h, too sparse above 1.5 h;
  - gap to the boundary;
  - crossings.
  This is so the colours update at once.
- The server keeps sets as layers (role `constraint set`) with their own undo stack while step 4 is open.
  Routes: `/api/constraints/build`, `/edit`, `/undo`, `/export`, `/import` (shapefile or GeoJSON).
- Hand-edit modes reuse the Edit by hand interaction:
  - drag, with arrow keys to nudge;
  - click to insert on an edge;
  - Delete key on a node or edge;
  - click two nodes to join;
  - draw a line.
  Space to pan and Esc to leave work as now.
- Generate mesh lists constraint-set layers with ticks (by default the up-to-date sets for each nest). `generate()`
  takes the merged set in place of building one.

## F. Lineage, grouped by mesh
- Every built layer and the mesh get `info["made_from"]` (layer ids) and `info["made_by"]` (`{step, settings,
  time}`). The server keeps each mesh's history (`mesh_history`: its built layers in build order, generation with its
  settings, then each later step). Kept in projects.
- The panel shows:
  - INPUTS: a flat list of input layers (as now, with their resolution and nests);
  - one branch per mesh (the current mesh first, then earlier meshes kept in the session or project), listing its
    history in order; built layers have their tick and settings in the branch, other steps are one line each;
  - "Current build (no mesh yet)": built layers not yet used by any mesh; on generation they move into the new
    mesh's branch;
  - Imagery and Other data, as now.
- Each step line names its inputs in small text ("from NY shoreline, ECGC outline"). Clicking an input highlights the
  steps that used it in every branch and expands those branches.
- Each layer appears once. A built layer that a later mesh reuses unchanged is listed in the newest branch, and older
  branches show it as one faded line ("same as in 'NY v3'").
- Collapsed or expanded state is kept per session; the current mesh's branch starts expanded, older ones collapsed.

## Decisions (Keith, 2026-12-20)
1. Distance and feature size: one exclusive choice.
2. Fast copy: in the cache folder.
3. Constraint set export and import: shapefile preferred (GeoJSON kept as well).
4. Layer tree: grouped by mesh (chosen over full rows under the first input with links elsewhere, and over input chips
   on each derived layer), so no layer is repeated.
