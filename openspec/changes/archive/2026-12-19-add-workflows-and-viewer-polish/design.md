# Design: workflows and viewer polish

## Decisions (Keith, 2026-12-19)
1. **Version:** part of 1.5.0 (unreleased; stays on `dev-v1.5`, pull request #1).
2. **Keys:** hold `Space` to pan, `L` for element quality labels, `X` for inspect mode.
3. **Mesh name:** renaming the mesh layer also sets the fort.14 title line (and the SCHISM and 2dm
   headers); the file name on disk is untouched.
4. **Wind scope:** NWS 8, 12 and 20 (and none). `aswip` is not ported: for NWS 20 we write the plain best
   track and tell the user it must be prepared with ADCIRC's `aswip` before the run. Wave coupling later.
5. **VRT files:** later. Stacks live in project files only for now.
6. **Nesting defaults:** blend zone 3 parent elements wide, smoothing locked beyond 2 x the nest's largest
   edge, as defaults only. Every setting is easy to adjust and shown on the map (see section 11).

## 1. Manning's n mapping (nodal.py, land-cover panel)
* `GET /api/landcover/table?name=nlcd|ccap|esa_worldcover|<path>` returns rows (class, name, n, canopy,
  z0) and the default row from `nodal.read_table`.
* The panel renders an editable table (numbers only; class and name read-only for built-in tables). Edits
  are held client-side and sent with Apply as `table_rows`; the server builds a `LandCoverTable` from them
  (new `nodal.table_from_rows`, validated the same way as files). Edited tables show "(edited)" and offer
  *Save table as…* (writes the same text format, so `read_table` round-trips) and *Reset*.
* Attribute defaults: the fort.13 default for each attribute (`nodal.attribute_info`) is shown next to the
  attribute selector and editable; it feeds `write_fort13(defaults=...)` and the value used for nodes no
  polygon or table covers.

## 2. Version and commit (`__init__.py`, server `meta`, `cli.py`)
`oceanmeshstudio.build_info()` returns `{"version", "commit", "dirty"}` from, in order:
1. `oceanmeshstudio/_commit.txt`: `.gitattributes` marks it `export-subst` and it holds `$Format:%h$`,
   so `git archive` and GitHub's zip downloads fill in the short hash. Ignored while it still reads
   `$Format`.
2. `git rev-parse --short HEAD` and `git status --porcelain` (standard-library `subprocess`, 2 s timeout,
   only when the package sits in a git checkout and `git` is on the path).
3. "unknown".
Computed once per process; sent in `/api/meta` as `build`; shown under "OceanMeshStudio" in the brand as
`1.5.0 · d014b12` (`· modified` when dirty), 10 px grey, with the full hash in the tooltip.
`oceanmeshstudio --version` prints the same. Project files already store `__version__`; add the commit.

## 3. Hold Space to pan (index.html)
`keydown` Space (not repeating, not in an input, textarea, select or contenteditable, not when a button has
focus) sets `S.spacePan = true`, `preventDefault()` (stops page scroll and button activation), cursor
`grab`. In the map `mousedown`, `S.spacePan` short-circuits every mode branch to the plain pan `drag`; the
click handlers in `mouseup` are skipped for that drag. `keyup` Space or window `blur` clears it. Listed in
the shortcuts panel.

## 4. `L` for element labels
Toggles `#labels` between `off` and the last non-off choice (default `quality`), dispatches `change`,
toasts "Values inside elements: quality / off". Added to `KEY_NAMES`, the shortcuts panel and the saved
display settings (already saved: `labels`).

## 5. Projection and resolution of layers (server `_register_layer`)
* Rasters: `info.resolution = {"dx", "dy", "units": "degrees"|"metres"|"US feet"…}` from the CRS; for
  degrees also `metres = dx * 111320 * cos(centre latitude)` and `dy * 110540`. Shown as "WGS 84
  longitude/latitude · 15 arc-seconds (0.00417°, about 430 × 460 m)".
* Vectors: segment lengths in native units from up to 1,000,000 sampled segments (median and 1st
  percentile as "smallest"; exact minimum would let one repeated point dominate). Degrees also given in
  metres at each segment's latitude.
* Inputs table rows gain a second small line; layer details (⋯) show the full CRS label and the notes.

## 6. Elevation model stacks (geodata.py, grid.py, server, new window)
* `geodata.RasterStack(name, members: list[RasterLayer], include: list[bool])`, `kind = "stack"`. Members
  share nothing; each keeps its own CRS and lazy reader. Order = precedence, last wins.
* `RasterStack.sample(lon, lat | x, y, crs)` and `grid_data` / `interp_depth` / `elevation_on_grid` accept a
  stack: members are visited **coarsest to finest in list order** and each overwrites where it returns a
  finite value (OceanMesh2D `msh.interp` with a cell array). Each member reads only the window under
  the query points (and skips query points outside its footprint), so memory is bounded by one window at
  a time: the VRT idea without a mosaic.
* `elevation_on_grid` today fills only where earlier layers had nothing (first wins). It becomes
  last-wins, and nests' `dems` lists are interpreted in that order. Default order when a stack is formed
  or a model is added: sorted by cell size in metres, coarsest first (ties: load order).
* Cell averaging (OceanMesh2D GridData `ca`) uses each member's own cell size for the nodes it covers.
* Viewer: when a second elevation model is added a stack "Elevation models" is created (one per project
  for now; more can be made). Window: rows with drag handle, include tick, name, cell size, CRS, footprint
  swatch; footprints drawn on the map while open; "Sort coarsest to finest" button. Nest cards, the
  bathymetry panel and nodal "from a raster" offer the stack (and single models).
* VRT files (GDAL virtual rasters) are deferred. Note for later: GDAL also paints later `<SimpleSource>`s
  over earlier ones, so a stack's precedence would carry over; members must share a coordinate system.

## 7. Wind forcing (new wind.py, fort15.py, Run control panel)
* `wind.read_best_track(path)`: ATCF best track (comma-separated: basin, cyclone number, YYYYMMDDHH,
  technique, forecast hour, latitude "283N", longitude "945W", maximum wind (knots), central pressure (mb),
  ..., radius of maximum winds (nautical miles), isotach radii); returns times, positions, Vmax, Pc, Rmax.
* `wind.write_fort22(path, track, start, end)`: the track rows within the run (plus one before and after)
  in the ATCF layout ADCIRC reads for NWS 8 and 20.
* `make_f15(..., nws=0|8|12|20, wtiminc=..., storm=..., nramp, dramp_met)`: WTIMINC line as Make_f15 writes
  it: NWS 8/20: `YYYY MM DD HH StormNumber BLAdj geofactor`; NWS 12: the OWI record interval in seconds.
  `NRAMP`/`DRAMP` set for a meteorological ramp. Refused for a projected mesh (same rule as tides).
* Viewer: *Wind* section in Run control: type, track file (drawn on the map as a line with 6-hourly dots
  and labels), boundary-layer adjustment (0.9), geofactor (1), ramp days; a check line ("track covers the
  run", "track starts 12 h after the run start", "mesh is geographic"); *Write fort.22…* with the fort.15.
* Exact option names and defaults to be checked against OceanMesh2D `Make_f15.m` when building.

## 8. Inspect mode
* `S.inspect` toggled by `X` or a toolbar button ("Inspect"); cursor crosshair; hover read-out replaces
  the usual tip while on.
* `/api/hover` gains `field` (the active colouring) and returns `value` for it: for element fields
  (`quality`, `size`, `courant`, `min_angle`, `size_ratio`, ...) the element's value; for node fields
  (`depth`/topobathymetry, `f13:<name>[:k]`) the three node values, the nearest node's value and the
  linear value at the cursor. Where the mesh has no depth and topobathymetry is shown from elevation
  models, the stack's value at the cursor.
* Click pins the read-out into the element box (with node and element ids). Esc or `X` leaves the mode.

## 9. Tab icon
Found when building: the page's inline icon was already a version of the globe, but the server answered
`/favicon.ico` with an empty 204, which Safari (and Chrome's icon cache) use instead. Now `gui/icons/` holds
favicon.ico (16, 32, 48, 64 px), icon-192.png and apple-touch-icon.png (on white) made from
`docs/logo/oceanmeshstudio_icon_universal.png`, served at the site root and linked from the page (the
1.1 MB SVG is too large to inline). A browser that cached the empty icon may need a reload.

## 10. Mesh layer: rename and display
* Click the name (or ⋯ → Rename) to edit in place; Enter saves, Esc cancels. `POST /api/mesh/title`
  sets `mesh.title`, undoable as a mesh-property change; saved in project files.
* A *Show* selector in the mesh layer details: colour and edges (fill on, edges on), edges only (fill off),
  edge lengths only (fill off, edges off, labels on), nothing (fill off, edges off, labels off). It sets the
  existing controls (`fill0`, `wire`, `edgelen`), so they stay in step; the mesh stays pickable and
  inspectable in every choice. The mesh tick box still hides everything.

## 11. Nested meshes with blend zones (meshops.py, new panel)
* Model: `NestPlan = [parent, (mesh, zone), (mesh, zone), ...]`, later on top. `zone`: `width` (in parent
  elements, default 3, or metres) or a `polygon` (drawn or from a layer) that must contain the nest's
  boundary; `grade` (size gradation across the gap, default 0.15), `smooth` iterations, `lock` distance.
* `meshops.merge(base, insert, zone=...)` generalises today's `gap`: parent elements within the zone (and
  under the nest) removed; the gap seeded at graded sizes; triangulated with both meshes' nodes; nodes
  inside the zone smoothed (existing direct smoother) with nodes beyond `lock` fixed, as OceanMesh2D
  `plus` locks beyond `lock_dis`. Depths and nodal attributes carried by nearest node, the nest winning
  ties (OceanMesh2D). Weirs carried; boundaries away from the zone kept, those cut by it re-made.
* Viewer: each mesh in the plan is a layer (wireframe in its own colour). On the map, for the selected
  step: the nest's footprint, the blend zone as a hatched band, and the lock distance as a dashed line
  beyond it (nodes outside it stay fixed). Both can be dragged directly on the map (handles on the band's
  outer edge and on the lock line), and every setting also has a control on the step's card that updates
  the drawing live: zone width (slider and number, in parent elements or metres), lock distance (x the
  nest's largest edge, or metres), gradation across the gap, smoothing iterations, and *Draw zone* to
  replace the band with a polygon (editable with the shape editor). *Reset to defaults* per step.
  *Preview* shows the stitched result for one step, the zone's elements coloured by quality, and its
  quality histogram against the inputs'; changing a setting marks the preview stale. *Merge all* applies
  the plan in order as one undo step; per-step report (elements removed, added, worst quality in the zone).
  Settings are saved with the plan in project files.
* Command line: `oceanmeshstudio merge parent.14 nest1.14 nest2.14 --zone 3 -o out.14`.

## 12. Element box
Two causes, both fixed. First, the issue-marker list (z-index 5) sat at the same top-right spot as the
element box (z-index 3), covering its buttons; both now stack in one top-right column. Second: `#info` sits inside `#map`, whose `mousedown`/`mouseup` handlers treat any click within the
map (`mapEl.contains(e.target)`) as a pick, so pressing *close* hides the box and the same click picks the
element again. Fix: stop `mousedown`, `wheel` and `dblclick` propagation on every floating box over the
map (`#info`, `#legend`, `#marklegend`, `#keys`, `#banner`, new inspect read-out), as `#island` already
does; *close* also clears `S.picked`; add a minimize button (collapse to the title row) and Esc closes it.

## Testing
Library tests (stack precedence and memory-bounded windows; table round trip; best-track parse and
fort.22; WTIMINC lines; merge with zone keeps quality and carries attributes; `build_info` sources),
`State` tests for each new route, and one headless-browser script per viewer part (Space pan in draw
mode, `L`, `X` read-out values, rename, close button, tab icon, Elevation models window) with no page
errors.
