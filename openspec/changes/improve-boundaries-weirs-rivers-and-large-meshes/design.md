# Design

## A. Deleting boundaries
- `boundary.delete_strings(mesh, which)`; `which` is a list of string indexes, a type, or "all". It edits
  `Mesh.boundaries` directly, not through `loop_codes`, so an imported string that does not follow a loop can go too.
- Labels only: nodes, elements and the gap of a weir stay. Weir pairs hold crest heights, so "all" leaves them unless
  "weirs too" is ticked. A river's discharge goes with it and returns on Undo.
- Indexes are valid for one mesh version; the page sends the version and a mismatch reloads the list.
- `_bc_layers` gets a "river boundaries" group (#2f6fd6, as the button). Type 32 joins the river types in
  `_code_name`.

## B. Selecting and moving points
- While editing, the default tool is **Select and move**: drag on empty map draws a box, drag on a selected point moves
  the selection, drag on an unselected point moves that point alone, as now. Space pans.
- The server holds the selection (part and index arrays); `/api/vector/edit` gains `select_box`, `select_clear`,
  `move_selection` (dx, dy in map units) and `delete_selection`. Any other edit clears it, since indexes change.
- The shift is applied in map (Mercator) coordinates, so what was dragged is what is kept. A ring's repeated first and
  last points move together. One move is one undo step, using the existing `_replace_parts`.
- After a move, only the moved segments are checked for crossings; crossings are marked, not refused.
- **Add points**: one click on a line inserts a point there; a click beyond an open line's end extends it. Double-click
  keeps working.
- Applies to every line layer (shorelines, outlines, constraint lines, weir crests). Constraint sets keep their own
  editor.

## C. Weirs
Follows OceanMesh2D (`GenerateWeirGeometry.m`, `geodata.m`, `edgefx.m`, `meshgen.m`): a weir is a thin artificial island
with paired points on both faces and one point at each tip (a knife edge), all face edges fixed, and element size near
the weir set to the spacing along it.

- **The cause:** near a weir the exact distance must be used whatever the grid says. `Domain.sdf` marks points within a
  band of any weir crest (a tree of crest points) as near. A finer grid was rejected: a 5 m weir in a 1 km nest would
  need cells 200 times smaller.
- **One geometry.** Faces are now made twice, in `domain.py` (fine spacing) and `meshgen.py` (size spacing), so the hole
  and the fixed points differ on bends. One function makes the paired points, used for the hole, the constraint edges
  and the type 24 pairs. Offsets at bends use the mitre, limited where the bend is sharp.
- **Not in the editable sets (changed while building).** The plan was to add the faces to each nest's constraint set, with
  a face node moved by hand taking its partner along. But the hole is cut when the domain is built, so moving a face
  node afterwards would leave the mesh and the hole different. The crest line is therefore the one thing to edit;
  the Constraints step draws and names the weirs, and generation always keeps their faces.
- **Spacing** is constant along a weir (h0 unless given), as OceanMesh2D's `min_ele`, so the faces are known when the
  domain is built and the hole, the fixed edges and the pairs are the same points.
- **Three more causes found.** The boundary test looked 5 % of h0 to either side of a segment, straight through a thin
  weir; free points pushed onto a face split its edges; a weir's two tips were made into an island string of two nodes.
- **Checks** (`weirs.check_weirs`, run at the domain and constraints steps): weir crossing or closer than one
  spacing to another weir; crossing itself; crossing a constraint line, the shoreline or a nest's edge; shorter than
  three spacings; a bend too sharp for its width; wider than its spacing allows. All but the width are errors.
- Paper: the 2019 paper could not be opened here (fetch limit), so this part rests on the OceanMesh2D code (754d69a),
  including Example 5b (Jamaica Bay). Compare with the paper before building.

## D. Rivers
- As `Riverflux_distribution.m`: a node's share of the discharge is its flow area (trapezoids over half of each
  neighbouring edge, from depth) over the total; flux per metre is its share divided by its width.
- fort.20 is the time step, then one value per node per time, for flux boundaries in fort.14 order. fort.15 gets
  NFFR = 0. Both are written from the same mesh in one action because the order must match.
- Better than the original: real dates (it reads only the hour or day column), any even or uneven interval
  (interpolated to the chosen step), and series tied to the boundary by name, not column order.
- Input: comma-separated `year,month,day,hour,minute,second,flow...` (OceanMesh2D's file) or `date,flow...`; m3/s,
  positive into the mesh. Times are UTC unless an offset is given.
- Refused: a dry node (depth zero or less) on a river; a series that does not cover the run.
- Found while building: merging and remeshing gave each run of land one type, so a river beside mainland was lost. Rivers
  are now cut out of the run again, and keep their end nodes. Make boundaries starts afresh, so it replaces rivers; its
  message says so.
- The fort.20 page of the ADCIRC manual says the first values are at the start of the run (STATIM) and that a file that ends
  early stops the run; hence the extra time at the end.
- Discharge is stored on the boundary string and follows it through merge, remesh and renumbering; saved in the project.

## E. Generation
- `cancel` gains a second level: "after this iteration" and "now". The loop reads the first at its end and goes straight
  to the final triangulation, constraint recovery and orientation, skipping cleaning unless asked.
- "Now" is also checked between nests, inside distance and size evaluation (in blocks) and between cleaning patches. One
  scipy triangulation cannot be interrupted, so the wait can be as long as one triangulation; the strip says "Stopping:
  waiting for the triangulation to finish". Running it in a separate process was rejected for memory.
- Estimate: predicted nodes (existing estimate) x iterations x seconds per node per iteration. The rate comes from this
  computer's earlier runs in the cache folder, else a trial of about a second. Shown as a range and as "at most",
  because generation can stop early at the quality target.
- Name: a field in step 5, filled from the project. The file is `<name>.14` in the project's folder (else the last used
  folder); an existing file is never replaced: `<name>_2.14`. Constraints, fort.13, 15 and 20 use the same stem.

- **Measured** (2 cores, no other load), longest of six waits from "Stop now" to the end: 1.15 s to 0.21 s at 98,000 nodes,
  7.5 s to 2.5 s at 754,000. "After this iteration" then has to finish the mesh: that took 32 s at 744,000 nodes, because
  trimming loose elements rebuilt the neighbour tables on every pass (about 20). One table now serves every pass, with
  the same result to the bit, and it takes about 15 s including the iteration.
- ADCIRC's files keep the names it looks for; only the mesh, its constraints and the project share the user's name.
- Esc asks before discarding a mesh in the making, because Esc also leaves drawing tools.

## F. Out-of-date results
- One dependency list: inputs -> domain -> size function -> constraint sets -> mesh. A change hides everything after it.
- Results are taken off the map and panel at once but kept in memory until rebuilt. If the setting goes back to what
  they were built with, they return without a rebuild, so a mistyped h0 does not cost a long build.
- Constraint sets with hand edits are kept and named in step 4 ("14 hand edits kept; rebuild or use anyway"), as the
  constraints spec promises.

## G. Small fixes
- Add node: inside an element, 3 new elements; on an inner edge, 4; on the mesh's edge, 2, and boundary strings and
  constraint segments gain the node. Depths and attributes are interpolated. A weir face is refused.
- Bilinear samples single points, so where elements are much coarser than the elevation model it misses what lies
  between nodes; the panel says so and offers cell averaging when the median element is over 4 cells wide.
- Boundary spacing colours compare the distance between points with the target h0/2: blue below 0.75 times it, green
  near it, red over 1.5 times it.

## J. Large meshes
- **No separate mode.** The first plan had Work here and Next area buttons. Taking and putting back an area costs so little
  that every edit does it by itself, so there is nothing to press, and saving never has an open area to include. The
  walkthrough already moves from one area to the next, worst first.
- `workarea.py` takes the elements round an edit plus two locked rings as a mesh of their own and puts back only the rows that
  differ; applying a change returns the change that undoes it. `gui/localedit.py` runs the same code that edits a small
  mesh on that piece (a small `State`), checks that the locked rings are untouched (else a larger piece, else the whole
  mesh), then updates positions, tiles, node flags, colours and problems from the elements round the change.
- Elements at a node are found through the drawing tiles; the index of the whole mesh is no longer built for an edit.
- Islands and holes are looked for near the change only (they have few nodes). Cut-off parts: if the locked rings are joined
  to one another through the piece as before, nothing outside it can have changed; otherwise they are worked out tile by tile (part L).
- The quality panel's numbers and charts are added up per tile, so an edit only adds up its own tiles.
- Known limits: deleting removes hanging elements near the deletion only; with an edge shared by three elements anywhere in
  the mesh, the check still reads the whole mesh. An element of almost no
  area may be called inverted by one check and low quality by the other.

Seconds on the synthetic mesh (4.6 million nodes, 9.2 million elements, 2 cores, server only):

| | before | after |
|---|---|---|
| Walkthrough: improve one area, 1,671 elements | 9.7 | 0.3 (first edit 0.9) |
| Walkthrough: improve one area, 324 elements | 8.8 | 0.3 |
| One whole step: before, improve, after, numbers, list | about 25 | 0.8 (1.0 with a time step set) |
| Undo | 5 | 0.02 |
| Add a node; delete an element | 2.4; 23 | 0.06; 0.04 |
| Move a node; flip an edge | not timed; 0.3 | 0.05; 0.04 |
| Numbers after an edit (`meta`) | 6 to 12 | 0.16 |

In Chrome with software drawing on the same mesh: improve and show the review 0.9 to 1.4 s, Keep 0.3 to 0.5 s, Undo 0.9 s.
50 steps: about 1.0 s each, 1.3 s the slowest, memory unchanged at 2.46 GB, 0.1 MB kept for undo.
Patches (J6), in Chrome: preview 0.5 s and accept 0.6 s for 300 elements (server before: 23 and 39 s); 2.0 and 0.8 s for 3,500;
0.9 and 1.2 s at an island, where the labels are made again. Undo 0.7 s.
Not faster yet: opening (about 40 s after 13 s of reading), hand labelling of boundaries, and operations on the whole mesh.

- A patch is made on the elements within about 1.3 widths of the drawn area (sizes are read from the neighbours) by the same
  `meshops.patch`. If the mesh's edge did not move, every boundary string is kept as it was, at any mesh size (before, they
  were all made again from their labels). If it moved, they are made again from the elements that touch the edge.
- Counts can differ a little from a patch made on the whole mesh: the projection is centred on the piece.
- Mended on the way, at any mesh size: flat elements along a free edge of a patch; attributes with several values per node
  stopped a patch; depths of new nodes were read before the nodes were smoothed into place.

## L. Channels one element wide
- Improve can only move, flip and merge nodes; an element with all three nodes on the boundary needs a node between the banks,
  or has to go.
- Refine splits each such element in four of the same shape and the ones beside it to match; the banks do not move. Flips and
  smoothing over two rings follow, and may not bring such an element back. Sides halve, so the time step may have to.
- Delete takes the elements and any piece of up to 50 elements (settable) that this cuts off. Where two parts then touch in one
  node, the smaller side gets its own node, drawn back by at most a third, instead of eating further into the mesh.
- Suggested: refine what joins a part of more than 50 elements to the rest, or two such parts; delete everything else.
  Delete is refused where it would cut off more. Weir sides and constraint edges are never deleted.
- Parts of the mesh are labelled per drawing tile and joined through the tiles' outer sides (1.7 s the first time at 9.2 million
  elements, then only changed tiles). Deletions that split a mesh no longer need the whole-mesh check.
- Found on the way: following labels along a long loop needed memory in proportion to its length squared; now to its length.
- Synthetic mesh, 4.6 million nodes: one channel 1.1 s; 40 places with 367 such elements 2.6 s in one step.

## K. Global meshes
- As Example 7: extent -180 to 180 and -89 to 90, 4 to 20 km, stereographic for meshing, Robinson for drawing.
- One stereographic plane centred on the North Pole holds the whole ocean without a seam: the point it cannot show, the
  South Pole, is on land. It keeps angles, so triangles keep their shape; target sizes are multiplied by its scale.
- The plane's scale reaches about 15 at 60 degrees south, so one even h0/2 grid there is far too large. Distance and
  size are held on two grids, north and south, each centred on its own pole and meeting at the equator with an overlap.
  At 2 km cells that is about 160 million cells each, so tiles are needed; the trial (K1) sets the limit.
- Elements that cross 180 degrees keep ordinary longitudes in files. Lengths, areas, quality, the size check and drawing
  take longitude differences the short way round. A node on the pole is handled in the plane.
- **Trial (K1, 2026-12-21).** A made-up world, 70 % water, coast at every scale down to the cells (GSHHS cannot be fetched
  here), sizes 4 to 20 km growing 15 % with distance from the coast only, 2 cores. The ordinary generator ran unchanged in
  the one plane; only the domain stood in.

  | cells on the plane (true size: whole at the pole, half at the equator) | sizes | nodes | grids | whole run | memory, most |
  |---|---|---|---|---|---|
  | 16 km | 16 to 80 km | 157,000 | 6 s | 23 s | 0.5 GB |
  | 4 km | 4 to 20 km | 1,539,000 | 99 s | 8 min (60 iterations) | 4.6 GB |
  | 2 km | 4 to 20 km | - | does not fit in 7 GB without tiles | | |

  4 km run: mean quality 0.952 on the sphere, no element turned over; 1,471 elements across 180 degrees (mean 0.950) and 4,991
  north of 85 degrees (0.971); every boundary edge lies within 5 km of the coast, so there is no seam.
- 0.007 % of the elements are under quality 0.3 before Improve. Depth-based sizes and the real shoreline will add nodes.
- So: 4 km cells are the default for 4 km sizes (h0/2 at the equator, h0 at the poles), without tiles. Finer coasts belong in
  ordinary nests on top. Below 4 km the viewer asks and goes on if told to (Keith: a warning that pauses, not a guardrail).
- **As built.** `globe.GlobalDomain` stands in for `Domain`: two hemispheric halves on their own pole's plane, reaching 5 degrees past the
  equator, and one region for every group of finer nests, on the stereographic plane about its middle. A region's outermost nest is a
  cut of the global one, wide enough that at the edge of its core the finer nests no longer matter, so pieces agree where they meet. The
  mesh is generated on the North Pole's plane; distances and sizes are multiplied by the ratio of the stretches.
- Edits near 180 degrees use the work areas of large meshes, laid out in longitudes that run on past 180 and put back exactly.
- **The map.** Positions stay in Web Mercator everywhere. A projection is a function to the map's plane and back. The overlay uses it
  exactly; the graphics card reads it from a grid over the view (257 by 257 points for the globe, 97 by 97 for a region) and is
  within a fraction of a pixel. A mesh's own system comes from the server as a table round the mesh, so every system the tool can convert
  works, with or without pyproj.
- **Sphere.** Seen from far away, centred on the middle of the map. The graphics card works it out exactly for every vertex from
  differences to the middle, so it is steady at any zoom; what is past the horizon is cut away by its depth. A light and shade picture on
  top fades out once the map is flat.
- **Measured (2 cores).** Natural Earth 1:10 million, 4 to 24 km and a 500 m nest over Fiji: 1,243,441 nodes; domain 16 s, sizes 29 s,
  generation 163 s; 4.4 GB. Memory: 45 bytes a cell while sizes are built, then about 2.5 kB a node.
- Found on the way: the size function's GeoTIFF stored its row spacing with the wrong sign, so this tool read it upside down; fixed.

- **Domains anywhere.** An outline drawn at will showed three faults of ordinary domains: with a world shoreline and no outline the domain was
  laid on a transverse Mercator plane of the whole globe, and its lines came back scattered over the map; the shading of large domains did
  not match their boundary; coasts past 180 degrees were ignored. Now the plane is chosen by the outline (`own_plane`): transverse
  Mercator while it stretches by less than 15%, else stereographic about the outline's middle, with the shoreline cut there and the stretch
  taken out as for the globe's regions. More than 115 degrees from the middle is refused with the whole globe as the way on. Sides are straight on the web map, as
  drawn (`as_drawn`); the viewer keeps points every 60 degrees on long sides, so the way round is never guessed.
- **Lines in levels.** The sphere is drawn anew while it turns, 1.8 s a frame with a shoreline of 3.5 million points (software
  drawing). Line layers now have copies without the points closer than 1/2^20, 1/2^19, ... of the map, chosen so that nothing over half a pixel
  is lost, in blocks of 4,096 pieces of which only those in view are drawn: 0.13 s. Generation takes the same time whatever map is shown.
- **Estimate.** The old way (h0 raised, then the count carried back) was 7, 35 and 66% low on three designs; sizes as asked on a coarser
  grid are 4 and 11% low and right.
