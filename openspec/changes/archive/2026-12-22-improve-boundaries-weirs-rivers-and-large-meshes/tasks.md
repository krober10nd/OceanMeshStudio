# Tasks

Each part: library and `State` tests, guide text, and for viewer work a headless-browser check with no page errors. One
commit per part.

## 0. Before building
- [x] 0.1 Keith: agreement and decisions (2026-12-21)
- [x] 0.1b The rest of item 5.3 (Keith, 2026-12-21: to be ignored)
- [x] 0.2 `CLAUDE.md` and `openspec/project.md`: branch is `dev-v1.6` (pull request #1 is merged)
- [x] 0.3 Version number: 1.7.0, with `use-several-cores` (1.6 is not released by itself)

## A. Boundaries: delete and colour
- [x] A1 `boundary.delete_strings` (indexes, type, all; weirs only when asked); command line
- [x] A2 `/api/bc/list`, `/api/bc/delete` with the mesh version; undo
- [x] A3 Boundaries panel: list with highlight, row delete, delete a type, delete all; Delete a boundary tool on the map
- [x] A4 River group and colour in `_bc_layers`; type 32 as a river; kept on reload and in projects
- [x] A5 Tests: one, a type, all, undo, a string off the mesh edge, river colour

## B. Vector points: select, move together, add
- [x] B1 Server: `select_box`, `select_clear`, `move_selection`, `delete_selection`; crossings of moved segments
- [x] B2 Page: Select and move as the default tool; box, Shift, Alt, group drag, arrows, Delete, Esc order; Space pans
- [x] B3 Add points tool: insert on a line (closing line of a ring too), extend an open end
- [x] B4 Tests: two lines, ring start, one undo step, out-of-date marks; browser test of a real mouse drag

## C. Weirs
- [x] C1 Failing tests first, from the measured cases: straight at 250, 100 and 30 m, bent, crossing (h0 500 m)
- [ ] C2 Compare with the 2019 paper (not reachable from the build machine; the OceanMesh2D code was followed)
- [x] C3 One function for paired faces with tips; used by domain, constraint sets and generation
- [x] C4 `Domain.sdf`: exact distance near weirs whatever the grid says (its cost on ECGC was not measured apart)
- [x] C5 Face edges always kept; weirs shown in the Constraints step; spacing along the weir in the size function
- [x] C6 `check_weirs`, marks, list, blocked generation, repairs with preview
- [x] C7 Drawing in both stages; weir details; per-weir lines in the log

## D. River discharge
- [x] D1 `rivers.py`: shares by flow area, checked against a copy of Riverflux_distribution
- [x] D2 Reading series (both layouts), dates, interpolation; storage on the boundary and in projects
- [x] D3 fort.20 writer; NFFR in fort.15; order kept after renumbering
- [x] D4 Panel: name, constant or series, table, plot, matching columns to rivers
- [ ] D5 If an ADCIRC executable is available on Keith's computer: a short run that reads both files

## E. Running generation
- [x] E1 Two-level stop; checks inside distance, size and cleaning; valid mesh kept
- [x] E2 Measure the wait from request to stop at 100 thousand and 1 million nodes, before and after
- [x] E3 Time estimate from earlier runs or a trial; time left including the final steps
- [x] E4 Message kinds, one progress line, Details; status strip
- [x] E5 Mesh name field; automatic saving; same stem for every file; no overwriting

## F. Out-of-date results
- [x] F1 One dependency list with a fingerprint of each step's inputs (made in the viewer from the request it would
  send; the server numbers the edits of each line layer, so an undone edit is recognised)
- [x] F2 Hide, restore on taking back, replace on rebuild; mesh hidden, not deleted (decision 1)
- [x] F3 Tests for each step and for hand-edited constraint sets; page reload while out of date

## G. Small fixes
- [x] G1 Add node tool (element, inner edge, mesh edge); boundaries and constraints updated
- [x] G2 Bilinear default in viewer, `grid_data` and command line; note for coarse meshes
- [x] G3 P and B in both stages; Shift+B for the basemap (decision 2); shortcuts panel
- [x] G4 Elevation options disabled per nest, with the reason
- [x] G5 Boundary spacing text
- [x] G6 Nothing more under 5.3 (Keith, 2026-12-21)

## H. Boxes and polygons
- [x] H1 Insert and delete vertices; box to polygon; resize that keeps the rectangle; lock; undo; projects

## I. Nest transitions
- [x] I1 Blending region and contours; size along a line; growth-rate flag
- [x] I2 Quick preview; controls per pair of nests, with dragging
- [x] I3 Sizes joined by cones, provably no faster than the growth set and without a step at nest edges (Keith, 2026-12-21:
  not bound to the earlier smoothing)

## J. Large meshes
- [x] J0 `tests/tools/large_mesh.py`: a synthetic coast with 190 islands, 4.6 million nodes and 9.2 million elements in
      under 2 minutes, standing in for Keith's mesh
- [x] J1 Profile opening, one edit, one patch and a walkthrough step on the synthetic mesh; recorded in design
- [x] J2 `workarea.py` and `gui/localedit.py`: take, put back, local checks and tiles; exact round trip
- [x] J3 Undo by changed parts; memory measured over 50 edits
- [x] J4 The walkthrough and hand edits use it by themselves (in place of Work here, Next area and a visited map)
- [x] J6 The Patch tool and "Remesh the drawn area" the same way; strings made again from the mesh's edge only
- [ ] J5 Timings on Keith's mesh and computer

## L. Channels one element wide (Keith, 2026-12-21)
- [x] L1 `channels.py`: refine or delete elements with all three nodes on the boundary; which one is suggested
- [x] L2 Walkthrough: suggestion and buttons in the area's card, and one button for all of them; command line `channels`
- [x] L3 Parts of the mesh worked out tile by tile, so cutting off is known at once at 5 million nodes

## K. Global meshes
- [x] K1 Trial (`tests/tools/global_trial.py`): two polar grids at 4 km; 1.5 million nodes in 8 minutes and 4.6 GB on 2 cores.
      Keith: go, but below 4 km a warning that pauses, not a refusal
- [x] K2 Longitude differences the short way round in lengths, areas, quality, checks, searches, drawing and edits
- [x] K3 `globe.py`: stereographic domain, size and generation; joined at 180 degrees and the pole; finer nests on top; the viewer's
      whole-globe nest; the question below 4 km or when memory is short
- [x] K4 The map in the mesh's own coordinate system, and Robinson, polar and longitude/latitude maps
- [x] K5 Coarse global tests in the suite; 4 km with a 500 m nest across 180 degrees on Natural Earth's shoreline (1.24 million nodes,
      3.5 minutes, 4.4 GB)
- [x] K6 Whole-globe meshes and nest smoothness up front: README and guide (`docs/tools/feature_pictures.py`)
- [x] K8 The map on a sphere (3D), as one of the projections; start dialog leads only to adding data or opening a mesh
- [x] K9 Domains anywhere: large, across 180 degrees, round a pole (`globe.own_plane`, `as_drawn`); no outline under a world shoreline is said,
      with a way on; outlines smoothed on a plane that suits them; line layers drawn in levels (Keith: a domain came out scrambled over the
      world, and the sphere was slow)
- [x] K10 *Estimate nodes* rewritten (it could be three times too low) and explained; the plot between nests redrawn and explained; the sphere up front
- [ ] K7 Keith: Example 7 with GSHHS and SRTM15+ on his computer

## Closing
- [x] Z1 Whole test suite; guide pictures; deltas folded into `specs/`; archived 2026-12-22 (open items: `openspec/changes/README.md`)
