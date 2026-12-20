## Part A: large elevation models, progress with elapsed time
- [x] `tiff.read_info` walks the IFD chain; reduced-resolution levels and `<file>.ovr` levels; `read_window` picks the
      coarsest level at or under the step
- [x] Faster built-in LZW (numpy: codes read in bulk, entries as output slices resolved by pointer doubling);
      imagecodecs used when importable
- [x] Parallel block decoding (process pool, spawn-safe workers, stop between batches)
- [x] Fast copy: `geodata.fast_copy()` (Deflate 512 tiles, predictor 3, overviews 2..64, in the cache), layer row
      menu, offer for LZW or uncompressed files over 1 GB, `oceanmeshstudio fastcopy`
- [x] `progress.py`; `advance` calls in raster reads, domain, size function, generation, bathymetry, contours;
      `GET /api/progress` without the state lock
- [x] Busy box: bar, stage, elapsed, time left; Stop works while adding a raster
- [x] Tests: overview selection against a full read; `.ovr` pickup; parallel read equals serial read; fast copy
      equals the original; progress snapshot counts; a `State` test adding a raster with overviews; browser check
      `progress.js`
- [x] Measure and record in the guide: decoder speeds and the fast copy on the test machine (35-45 MB/s numpy LZW
      against 3-8 MB/s; fast copy 160 MB/s, 3.7 times)
- [ ] Measure on Keith's machine: FEMA Region 3 file added (from its .ovr), from cache, fast copy (the file cannot
      be copied to the build machine)
- [x] Guide text

## Part B: empty start, plain step names
- [x] No group or layer row ticked, and explanations folded, while empty; rows tick when content arrives
- [x] "Mesh size" for step 3 and the size layer ("(edgefx)" removed everywhere a user sees it)
- [x] Browser check `empty_start.js`; guide text and the step table

## Part C: boundaries off by default; constraint segments kept with the mesh
- [ ] "make boundaries" unticked by default; Build step focus draws boundaries only when made
- [ ] `Mesh.constraints`, carried by `derive`/`subset_elements`, every operator, merge, extract, remesh, undo, projects
- [ ] Flip guard uses `mesh.constraints`; constraint counts after generation and after cleaning in the log
- [ ] Optional `.constraints.txt` sidecar for fort.14 and 2dm
- [ ] Tests: constraint edges survive cleaning and a project round trip; a non-constraint edge between two fixed
      nodes can flip; generation makes no boundaries by default
- [ ] Guide text (and the answer: cleaning does not move, delete or flip constraint nodes and edges)

## Part D: size settings checked against each other
- [ ] One choice for distance or feature size; old projects with both keep feature size and say so
- [ ] `edgefx.check_options` with the rules in design.md; `/api/size_check`
- [ ] Form: smallest size (h0) and allowed range per nest; flags beside fields; errors block Build size function
- [ ] Checks across nests when the size function is built
- [ ] Tests: each rule; browser check `size_conflicts.js`
- [ ] Guide text

## Part E: constraints as Build step 4
- [ ] Step 4 Constraints (Generate becomes 5, Next steps 6); badges and focus include it
- [ ] Constraint set layers per nest; build from the nest's constraint layers and the size function; drawn kept and
      dropped
- [ ] Hand editing: move, insert, delete node, add or delete edge, split, draw a line; live checks; undo
- [ ] Out-of-date marking; rebuild asks before discarding hand edits
- [ ] Projects keep sets; shapefile (and GeoJSON) export and import
- [ ] Generate mesh chooses sets by layer (default: the up-to-date sets); generation uses them as given
- [ ] Tests: build equals today's preview; each edit; checks; project round trip; generation keeps an edited set;
      browser checks `constraint_step.js`, `constraint_edit.js`
- [ ] Guide text and pictures (ECGC with a constraint)

## Part F: layer tree grouped by mesh
- [ ] `made_from` and `made_by` on layers; `mesh_history`; kept in projects
- [ ] Layers panel: flat inputs; one branch per mesh with its history in build order; "Current build (no mesh yet)";
      clicking an input highlights the steps that used it; reused layers shown once
- [ ] Tests: lineage after an ECGC build; project round trip; browser check `layer_tree.js`
- [ ] Guide text and pictures

## Finish
- [ ] `python -m pytest -q` passes; no page errors in any browser check
- [ ] Archive the change and fold the deltas into the specs
