# Tasks: workflows and viewer polish (branch dev-v1.5)

Each part is one commit with its tests, guide text and (for viewer work) a headless-browser check with no
page errors. All parts are built in one chat, in the order A, B, C, D, E, F.

## 0. Agreement
- [x] 0.1 Keith's decisions recorded in `design.md` (1.5.0; Space, L, X; mesh name is the fort.14 title; NWS 8, 12, 20 without aswip; VRT later; nesting defaults adjustable and visual)

## A. Viewer fixes and polish [2, 3, 4, 7b, 10]
- [x] A.1 Element box: stop click propagation on every floating box over the map; it no longer sits under the issue-marker list (both now stack at the top right); close clears the pick; minimize; Esc
- [x] A.2 Tab icon: `/favicon.ico` was answered empty, so Safari and Chrome's icon cache showed nothing useful; now favicon.ico (16-64 px), icon-192.png and apple-touch-icon.png from the universal icon are served
- [x] A.3 `build_info()` (`_commit.txt` with export-subst, git, unknown); `.gitattributes`; `/api/meta` `build`; label under the logo; `--version`; commit in project files
- [x] A.4 Hold Space to pan in every mode (not while typing); shortcuts panel
- [x] A.5 `L` toggles values inside elements (remembers quality or field); shortcuts panel
- [x] A.6 Tests: `build_info` sources; State `meta`; browser script (close button, Space pan in draw mode, `L`, icon)

## B. Layers and the mesh layer [5, 8b]
- [x] B.1 Raster resolution (native units, metres for degrees) and vector point spacing (median, 1st percentile) in layer info
- [x] B.2 Inputs rows and layer details show coordinate system and resolution
- [x] B.3 Rename the mesh layer (`/api/mesh/title`, undo, project file; written as the fort.14, SCHISM and 2dm title)
- [x] B.4 *Show* choice: colour and edges / edges only / edge lengths only / nothing
- [x] B.5 Tests: resolution numbers for a degree raster, a metre raster and GSHHS-like lines; rename round trip; browser script

## C. Manning's n mapping and inspect mode [1, 8]
- [x] C.1 `/api/landcover/table`; editable table in the land-cover panel; `nodal.table_from_rows`; Save table as; Reset
- [x] C.2 Attribute defaults shown and editable; used by fort.13 writing
- [x] C.3 Inspect mode (`X`, toolbar button): `/api/hover` with `field`; node and element values; click to pin
- [x] C.4 Tests: edited table used by Apply and round-trips through a file; hover values for depth, an f13 attribute, quality; browser script

## D. Elevation model stacks [6]
- [x] D.1 `geodata.RasterStack`; last-wins `elevation_on_grid`, `grid_data`, `interp_depth` over a stack; windowed reads per member
- [x] D.2 Default order coarsest to finest; nests' `dems` read in that order (behaviour change noted in the guide)
- [x] D.3 Elevation models window: reorder, include, sort, footprints; stack offered in nest cards, bathymetry and nodal "from a raster"
- [x] D.4 Stack saved in project files (VRT files deferred)
- [x] D.5 Tests: overlap precedence (fine over coarse, then reordered); holes in the fine model filled by the coarse; memory bound (no full read); ECGC numbers unchanged with one model

## E. Wind forcing [7]
- [x] E.1 `wind.py`: ATCF best-track reader; fort.22 writer clipped to the run
- [x] E.2 `make_f15` NWS 8/12/20 (and none), WTIMINC lines as Make_f15, meteorological ramp; geographic mesh required (Make_f15 stores the user's WTIMNC line and refuses NWS > 0 without one; the line layouts follow ADCIRC)
- [x] E.3 Run control *Wind* section (NWS 20 note: prepare fort.22 with aswip); track drawn on the map with times; coverage and mesh checks; Write fort.22
- [x] E.4 Tests: parse a published best track; fort.22 rows; WTIMINC for each NWS; refusal on a projected mesh; State route

## F. Nested meshes with blend zones [9]
- [x] F.1 `meshops.merge` with a zone (width in elements or metres, or polygon), grading, smoothing with locked nodes, attributes by nearest node, weirs and boundaries kept
- [x] F.2 Nest meshes panel: ordered plan, each mesh a layer; blend zone and lock distance drawn on the map and dragged by handles; card controls (width, lock, gradation, smoothing, draw polygon, reset) update the drawing live; Preview (stale on change); Merge all (one undo step); report; settings in project files
- [x] F.3 `oceanmeshstudio merge` command line
- [x] F.4 Tests: two-level and three-level plans; minimum quality in the zone; depth and f13 carried; weir kept; browser script

- [x] F.5 Found when building: boundary elements dropped by the midpoint test, and every parent node given to the gap
  filler (slow, too few gap nodes); both fixed (a small merge 8 s -> 1 s)

## G. Specs and docs
- [x] G.1 Guide sections for every part; pictures retaken on ECGC where they change
- [x] G.2 Archived on dev-v1.5 (as the 1.5 plan was): this change and fold the deltas into `openspec/specs/` (including the new `mesh-merging`)
