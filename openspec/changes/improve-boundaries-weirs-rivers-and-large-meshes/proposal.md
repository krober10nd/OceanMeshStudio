# Change: Boundary deletion, group point editing, weirs as real barriers, river discharge, controlled stopping, large and global meshes

Status: proposed 2026-12-21 on `dev-v1.6` (from `main` at v1.5.0), at Keith's request. **Not built; waiting for Keith's
agreement and the decisions at the end.** Causes below were read in the code at 1d195ba; those marked *measured* were
also reproduced by running it.

## Why
1. **Weirs narrower than half of h0 are filled with elements** (*measured*). A straight weir in a 500 m nest:

   | width | element centres inside the weir | weir nodes on the mesh boundary |
   |---|---|---|
   | 250 m (default, h0/2) | 0 | all 38 |
   | 100 m | 36 | none |
   | 30 m | 36 | none |

   The signed distance is first read from a grid with h0/2 cells and the exact distance is used only where the grid
   says the boundary is near (`Domain.sdf`). A weir narrower than a cell is not on the grid, so the exact test never
   runs: the crest of a 200 m weir reads 4.6 km inside the water. The paired type 24 boundary is still written, over
   a filled gap. At the default width, two crossing weirs give missing face edges and elements inside, with no
   warning, and a bent weir gets one element inside. Weir faces are fixed points only, never constraint edges, which
   is why weirs do not appear in the constraint layer.
2. **River boundaries are drawn orange** (*measured*). `State._bc_layers` has groups for open, mainland, island and weir
   only, so type 22 falls into "mainland boundaries".
3. **A mesh with a river boundary gets an incomplete fort.15.** ADCIRC expects the number of flux frequencies (NFFR)
   when the mesh has a boundary of type 2, 12, 22, 32 or 52. OceanMesh2D writes it; `write_fort15` never does. There
   is also no fort.20, so a discharge cannot be given at all.
4. **Labelled boundaries can only be removed by retracing them** (type None between two clicks). There is no list, no
   delete for one string and no delete for all.
5. **Vector points move one at a time.** Adding a point is only a double-click on a line, with no tool
   of its own, and an open line cannot be extended.
6. **Adding a mesh node is hidden** in Create elements ("clicking empty space inserts a node") and leaves a loose node
   that belongs to no element.
7. **Stop throws the work away and can be slow.** Generation looks at the Stop flag once per iteration, and never
   during the final triangulation; a stopped run keeps nothing.
8. **Generated meshes are not saved.** They are only given the path `generated.14`, whatever the user calls them.
9. **Out-of-date results stay on the map** beside a red cross on their step.
10. **Every edit costs the whole mesh.** Whole-mesh operations recheck and redraw everything (`_replace_mesh`), which
    is what makes meshes of 4 million nodes and more slow to work on.
11. **Global meshes are not possible:** each nest works in one local projection and longitudes stop at 180 degrees.
12. Smaller gaps: no run time before generating; elevation-based sizing options can be ticked with no elevation model
    and fail at the build; nest transitions cannot be seen before meshing; "tight, h0/2, wide" is unexplained.

## What Changes
Lettered parts, one commit each, in this order (most useful and least risky first):

- **A. Boundaries: delete and colour.** A list of labelled boundaries; delete one, a type, or all; rivers blue.
- **B. Vector points: select, move together, add.** Drag a box to select points, drag to move them as a group; a
  visible Add points tool.
- **C. Weirs as internal boundaries.** No elements inside at any width; faces are constraint edges in the constraint
  set; crossing and invalid weirs found before meshing; weirs clearly drawn in both stages.
- **D. River discharge.** Series per river (typed or from a file), shared over its nodes as OceanMesh2D does; writes
  fort.20 and the missing fort.15 line.
- **E. Running generation.** Time estimate before, time left during; Stop after this iteration (keeps a valid mesh) or
  Stop now; clearer messages; a status strip; the mesh named beforehand and saved under that name.
- **F. Out-of-date results leave the map** and the Layers panel, and return when rebuilt.
- **G. Small fixes.** Add node tool; bilinear by default; P and B; elevation options disabled without a model;
  boundary spacing explained.
- **H. Boxes and polygons.** Insert vertices, resize by corners, lock.
- **I. Nest transitions.** See and adjust the blending region before meshing.
- **J. Large meshes.** Work on the part in view, move to the next, with only the changed part put back.
- **K. Global meshes.** Stereographic meshing, joined across 180 degrees and the pole, drawn on a Robinson map.

### Where each request went
| Request | Part | Request | Part |
|---|---|---|---|
| Delete labelled boundaries | A | 1.10 Remove outdated layers | F |
| Box-select and move points | B | 2.1 River boundary support | A, D |
| Add nodes to the boundary | B, G | 2.2 River colour | A |
| 1.1 Add nodes | G | 2.3 Time-varying rivers | D |
| 1.2 Bilinear default | G | 3.1 Weirs | C |
| 1.3 Global meshes | K | 4.1 Polygon and box editing | H |
| 1.4 Run time estimates | E | 4.2 P and B shortcuts | G |
| 1.5 Controlled stop | E | 5.1 No elevation model | G |
| 1.6 Messages | E | 5.2 Nest grading | I |
| 1.7 Process status | E | 5.3 Boundary spacing | G |
| 1.8 Large meshes | J | | |
| 1.9 User-defined name | E | | |

## Impact
- Specs: boundaries, vector-data, constraints, mesh-generation, run-control, viewer, sizing-and-domain,
  mesh-improvement, data-readers.
- Code: `gui/server.py`, `gui/index.html`, `boundary.py`, `domain.py`, `meshgen.py`, `constraints.py`, `fort15.py`,
  `geodata.py`, `operators.py`, `meshops.py`, `grid.py`, `edgefx.py`, `crs.py`, `mesh.py`, `cli.py`; new `rivers.py`
  (discharge, fort.20) and `workarea.py` (part J). numpy and scipy only.
- **Changed behaviour:** bathymetry is bilinear unless cell averaging is chosen, in the viewer, command line and
  Python, so repeating an old script gives different depths; B no longer toggles the basemap; dragging empty map while
  editing points selects instead of panning (Space still pans).
- Meshes already made with weirs narrower than h0/2 should be regenerated after part C.

## Needs Keith's computer or files
- The mesh of about 5 million nodes was not attached. Part J starts on a synthetic mesh of that size; its timings are
  accepted only on the real one.
- K needs GSHHS and SRTM15+ for the full 4 to 20 km run.
- The request list breaks off at "Consider replaci..." under 5.3; part G covers only what comes before it.

## Decisions for Keith
1. **Out-of-date meshes (F).** Proposed: hide the mesh and its row's tick, but never delete a mesh, as it may hold hand
   edits. Alternative: remove it like the other layers.
2. **B key (G).** Proposed: B draws a box and the basemap moves to Shift+B in both stages.
3. **Crossing weirs (C).** Proposed: generation stops until they are fixed, offering to cut one weir back at the
   crossing. Joined weirs (a shared node) are not supported in this change.
4. **Global meshes (K).** Proposed: last in this change, starting with a trial that sets the memory limit; it can move
   to a change of its own without affecting A to J.
