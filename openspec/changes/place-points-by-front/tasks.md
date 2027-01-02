# Tasks

One commit for each part, on a new branch from `main`. Nothing starts before Keith has reviewed the change.

- [x] Keith's review
- [x] A line for this change in `openspec/changes/README.md`

## A. Boundary nodes
- [x] The domain's boundary segments as chains, cut at corners sharper than 40 degrees; nodes by `resample_by_size`
- [x] Leave out crowded nodes, along the same shoreline only; at least three on an island
- [x] Tests: spacing, corners, a small island, a creek narrower than an element keeps both banks

## B. The front, in tiles
- [x] `KeptDelaunay.insert`: many points at once, by walking, splitting and flipping; compared with `triangulate`
- [x] `front.py`: one tile's rows; cutting, joining and the check against every point (a grid look-up, not a new tree each turn)
- [x] `cancel.check` every turn; helpers ended at once by *Stop now*
- [x] Tests: identical on 1, 2 and 5 cores; it always finishes; no seam where tiles met; sizes kept
- [ ] Time and memory at 50,000, 500,000 and 5 million nodes on 1, 2 and 4 cores, written into `design.md`

## C. Constraints
- [x] Fronts from both sides of constraint and weir edges; single points met by the front
- [x] No node in the circle over a constraint edge, in the front and in the forces
- [x] Tests: crossing lines, single points, weirs, hand-edited sets, constraints on tile borders
- [x] A test of 100,000 constraint points for every run, one of a million by hand (`docs/tools/constraints_at_scale.py`)
- [x] Lines that end at the shoreline leave room for an element

## D. The chain
- [x] Stop rule: from iteration 5 on after a front; the old rule for the random start
- [x] Evening out refuses edges shorter than 0.75 of their size
- [x] Worst-first as the last step, and its report of what is left
- [x] A script in `docs/tools/` that compares both starts: harbor, islands, lines, globe (`compare_starts.py`)
- [x] The same with real coasts: the ECGC example, the Mid-Atlantic Bight and the world ocean (GSHHS, ETOPO2)
- [ ] Every scenario of the spec as a test; those that need ECGC data by hand
- [x] The present tests of domains, sizes, nests, floodplain, weirs and globe pass; those that pinned what the random start gives say `start=random`

## E. Viewer, command line, guide
- [x] Setting *First points* (by front, at random) in Generate mesh, `--set start=random` for `build`, saved with the project
- [x] A project saved before this change opens with the default and says so once
- [x] Progress for the front, time left, both *Stop* buttons, run time estimate (`speed.py`)
- [x] Browser check, `State` test, guide and `PARALLEL.md` with sources, numbers and pictures retaken

## F. Lines that share nodes, and the 50% rule
- [x] `build_constraints`: longest first, sharing, joining, last check for crossing edges; the present way as a setting
- [x] Step 4 shows shared stretches in a colour of their own, and the share kept per layer
- [x] The share kept, before meshing and at the end; stop above half; `--set` for the share
- [x] Tests: junctions at 15 to 90 degrees, crossings, lines side by side, 100,000 line nodes in step with their number

## G. Exact arithmetic
- [x] Side and circle tests with an error bound; whole numbers for what it leaves open
- [x] Tests: nodes on edges, square grids, points far from the origin; time measured
- [x] All parts together on the domains of `design.md`, its tables made anew

## H. Technical note
- [x] `docs/MESHING.md`: how it differs from forces alone, the signed distance, the whole way through the program; its pictures by `docs/tools/meshing_pictures.py`

- [x] The method on the front page and in the guide; every picture of a generated mesh made anew

## After the merge
- [ ] A real mesh with estuaries: time step, channel check and a short ADCIRC run against the random start (needs Keith's data)
- [ ] `oceanmeshstudio cores` on more than 4 cores (needs Keith's desktop)
