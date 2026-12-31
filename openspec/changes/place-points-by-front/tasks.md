# Tasks

One commit for each part, on a new branch from `main`. Nothing starts before Keith has reviewed the change.

- [x] Keith's review
- [x] A line for this change in `openspec/changes/README.md`

## A. Boundary nodes
- [ ] The domain's boundary segments as chains, cut at corners sharper than 40 degrees; nodes by `resample_by_size`
- [ ] Leave out crowded nodes, along the same shoreline only; at least three on an island
- [ ] Tests: spacing, corners, a small island, a creek narrower than an element keeps both banks

## B. The front, in tiles
- [ ] `KeptDelaunay.insert`: many points at once, by walking, splitting and flipping; compared with `triangulate`
- [ ] `front.py`: one tile's rows; cutting, joining and the check against every point (a grid look-up, not a new tree each turn)
- [ ] `cancel.check` every turn; helpers ended at once by *Stop now*
- [ ] Tests: identical on 1, 2 and 5 cores; it always finishes; no seam where tiles met; sizes kept
- [ ] Time and memory at 50,000, 500,000 and 5 million nodes on 1, 2 and 4 cores, written into `design.md`

## C. Constraints
- [ ] Fronts from both sides of constraint and weir edges; single points met by the front
- [ ] No node in the circle over a constraint edge, in the front and in the forces
- [ ] Tests: crossing lines, single points, weirs, hand-edited sets, constraints on tile borders
- [ ] A test of 100,000 constraint nodes for every run, one of a million by hand

## D. The chain
- [ ] Stop rule: from iteration 5 on after a front; the old rule for the random start
- [ ] Evening out refuses edges shorter than 0.75 of their size
- [ ] Worst-first as the last step, and its report of what is left
- [ ] A script in `docs/tools/` that compares both starts: harbor, islands, many constraints, globe, ECGC
- [ ] Every scenario of the spec as a test; those that need ECGC data by hand
- [ ] The present tests of domains, sizes, nests, floodplain, weirs and globe pass unchanged

## E. Viewer, command line, guide
- [ ] Setting *First points* (by front, at random) in Generate mesh, `--set start=random` for `build`, saved with the project
- [ ] A project saved before this change opens with the default and says so once
- [ ] Progress for the front, time left, both *Stop* buttons, run time estimate (`speed.py`)
- [ ] Browser check, `State` test, guide and `PARALLEL.md` with sources, numbers and pictures retaken

## F. Lines that share nodes, and the 50% rule
- [ ] `build_constraints`: longest first, sharing, joining, last check for crossing edges; the present way as a setting
- [ ] Step 4 shows shared stretches in a colour of their own, and the share kept per layer
- [ ] The share kept, before meshing and at the end; stop above half; `--set` for the share
- [ ] Tests: junctions at 15 to 90 degrees, crossings, lines side by side, 100,000 line nodes in step with their number

## G. Exact arithmetic
- [ ] Side and circle tests with an error bound; whole numbers for what it leaves open
- [ ] Tests: nodes on edges, square grids, points far from the origin; time measured
- [ ] All parts together on the domains of `design.md`, its tables made anew

## After the merge
- [ ] A real mesh with estuaries: time step, channel check and a short ADCIRC run against the random start (needs Keith's data)
- [ ] `oceanmeshstudio cores` on more than 4 cores (needs Keith's desktop)
