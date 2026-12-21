# Tasks

Each part: library and `State` tests, guide text, and for viewer work a headless-browser check with no page errors. One
commit per part. Nothing is built until Keith agrees to the proposal.

## 0. Before building
- [ ] 0.1 Keith: decisions 1 to 4 in the proposal, the rest of item 5.3, and the 5-million-node mesh
- [ ] 0.2 `CLAUDE.md` and `openspec/project.md`: branch is `dev-v1.6` (pull request #1 is merged); version 1.6.0

## A. Boundaries: delete and colour
- [ ] A1 `boundary.delete_strings` (indexes, type, all; weirs only when asked); command line
- [ ] A2 `/api/bc/list`, `/api/bc/delete` with the mesh version; undo
- [ ] A3 Boundaries panel: list with highlight, row delete, delete a type, delete all; Delete a boundary tool on the map
- [ ] A4 River group and colour in `_bc_layers`; type 32 as a river; kept on reload and in projects
- [ ] A5 Tests: one, a type, all, undo, a string off the mesh edge, river colour

## B. Vector points: select, move together, add
- [ ] B1 Server: `select_box`, `select_clear`, `move_selection`, `delete_selection`; crossings of moved segments
- [ ] B2 Page: Select and move as the default tool; box, Shift, Alt, group drag, arrows, Delete, Esc order; Space pans
- [ ] B3 Add points tool: insert on a line (closing line of a ring too), extend an open end
- [ ] B4 Tests: two lines, ring start, one undo step, out-of-date marks; browser test of a real mouse drag

## C. Weirs
- [ ] C1 Failing tests first, from the measured cases: straight at 250, 100 and 30 m, bent, crossing (h0 500 m)
- [ ] C2 Compare the design with the 2019 paper and OceanMesh2D Example 5b
- [ ] C3 One function for paired faces with tips; used by domain, constraint sets and generation
- [ ] C4 `Domain.sdf`: exact distance near weirs whatever the grid says; check time on ECGC (no more than 5 % slower)
- [ ] C5 Face edges in the constraint sets; partner moves; spacing along the weir in the size function
- [ ] C6 `check_weirs`, marks, list, blocked generation, repairs with preview
- [ ] C7 Drawing in both stages; weir details; per-weir lines in the log

## D. River discharge
- [ ] D1 `rivers.py`: shares by flow area, checked against a copy of Riverflux_distribution
- [ ] D2 Reading series (both layouts), dates, interpolation; storage on the boundary and in projects
- [ ] D3 fort.20 writer; NFFR in fort.15; order kept after renumbering
- [ ] D4 Panel: name, constant or series, table, plot, matching columns to rivers
- [ ] D5 If an ADCIRC executable is available on Keith's computer: a short run that reads both files

## E. Running generation
- [ ] E1 Two-level stop; checks inside distance, size and cleaning; valid mesh kept
- [ ] E2 Measure the wait from request to stop at 100 thousand and 1 million nodes, before and after
- [ ] E3 Time estimate from earlier runs or a trial; time left including the final steps
- [ ] E4 Message kinds, one progress line, Details; status strip
- [ ] E5 Mesh name field; automatic saving; same stem for every file; no overwriting

## F. Out-of-date results
- [ ] F1 One dependency list with a fingerprint of each step's inputs, on the server
- [ ] F2 Hide, restore on taking back, replace on rebuild; mesh hidden, not deleted (decision 1)
- [ ] F3 Tests for each step and for hand-edited constraint sets; page reload while out of date

## G. Small fixes
- [ ] G1 Add node tool (element, inner edge, mesh edge); boundaries and constraints updated
- [ ] G2 Bilinear default in viewer, `grid_data` and command line; note for coarse meshes
- [ ] G3 P and B in both stages; Shift+B for the basemap (decision 2); shortcuts panel
- [ ] G4 Elevation options disabled per nest, with the reason
- [ ] G5 Boundary spacing text, and the rest of 5.3 once known

## H. Boxes and polygons
- [ ] H1 Insert and delete vertices; box to polygon; resize that keeps the rectangle; lock; undo; projects

## I. Nest transitions
- [ ] I1 Blending region and contours; size along a line; growth-rate flag
- [ ] I2 Quick preview; controls per pair of nests, with dragging

## J. Large meshes
- [ ] J1 Profile opening, one edit, one patch and panning at 5 million nodes (synthetic, then Keith's); record in design
- [ ] J2 `workarea.py`: take, put back, local checks and tiles; exact round trip
- [ ] J3 Undo by changed parts; memory measured over 50 edits
- [ ] J4 Work here, Next area, visited map; walkthrough inside an area
- [ ] J5 Timings on Keith's mesh and computer

## K. Global meshes
- [ ] K1 Trial: two polar grids in tiles at 4 km; memory and time; go or no-go with Keith
- [ ] K2 Longitude differences the short way round in lengths, areas, quality, checks, searches and drawing
- [ ] K3 Stereographic domain, size and generation; joined at 180 degrees and the pole
- [ ] K4 Robinson view
- [ ] K5 Coarse global test in the suite; Example 7 on Keith's computer

## Closing
- [ ] Z1 Whole test suite; guide pictures; fold the deltas into `specs/`; archive
