## Part A: patches in Edit by hand
- [x] `meshops.patch(mesh, polygon, mode, size, domain, max_elems)`: removal, region to fill (mesh edges, meshing
      boundary, drawn edge), sizes (size function, neighbours, typed), fill, local flips and smoothing, stitch,
      boundaries, size warning above 20,000 elements (`allow_large`)
- [x] `patch(mode="remesh")` is `remesh_patch` (now with the size function, constraint segments kept, weirs left alone);
      Mesh operations calls `patch`, so both give the same result
- [x] Fill density fixed: the patch fill started with four times too many points, so remeshed areas came out about
      half the asked size; `fill_region(oversample=1)` for patches (the merge gap filler keeps 4)
- [x] `/api/patch` preview and accept; one undo step; mesh history entry
- [x] Edit by hand: Patch tool (mode, size, draw polygon or box, Preview, Accept, Discard, Esc)
- [x] `oceanmeshstudio patch mesh.14 out.14 --polygon poly.csv [--mode fill|remesh|both] [--size M] [--allow-large]` (sizes typed or
      from the neighbours; the size function and meshing boundary live in the viewer's build, and `meshops.patch` takes
      them as `size_fn` and `domain`)
- [x] Tests:
  - [x] fill a gap between a mesh and its meshing boundary: valid, edge to edge, follows the boundary
  - [x] remesh poor elements: smallest quality rises
  - [x] sizes follow the size function to within 25 %
  - [x] constraint edges kept (weirs: the existing remesh test keeps every boundary type and the weir)
  - [x] warning and confirmation above 20,000 elements
  - [x] `State` preview, accept, undo
  - [x] browser check `patch.js`
- [x] Guide text

## Part B: removing a layer removes everything about it
- [x] `remove_layer(lid, dry_run)` with `uses`; clean-up of nests, stack, fields, nest plan, checks, edit history, lineage
      (name marked removed); stale flags
- [x] Page: question naming the uses; `S.nests` and settings cleaned; nest dropped with its outline; red crosses
- [x] Tests:
  - [x] removed layer absent from `/api/state`, the reloaded page, the debug report and a saved project
  - [x] the project reopens with the nest holding neither layer
  - [x] browser check `layer_remove.js` (including a page reload)
- [x] Guide text (what removal does; fast copies stay in the cache)

## Part C: shoreline smoothing off by default
- [x] `window` default 0 in `domain.Nest`, the server and new nests on the page; tooltip
- [x] ECGC example follows the default (off): `newNest` gives every nest 0, the example included
- [ ] Measure the ECGC numbers again on Keith's machine (GSHHS and SRTM15+ are not on the build machine) and update
      the specs, the README and the guide (the guide says they are being measured again)
- [x] Tests: a new nest has window 0; a project with window 5 keeps it; browser check `nest_shorelines.js` updated
- [x] Guide text

## Part D: edit imported shorelines
- [x] .dbf attributes read and written; GeoJSON properties kept; records follow splits and deletions
- [x] `delete_range` and `delete_area` (server side, any size); 100 undo steps storing changed parts only
- [x] Page: Delete a section (two clicks, Shift for the other way), Delete in an area (polygon or box), counts in a toast
- [x] Save (beside as `<name>_edited` by default, over with a one-time backup, as), in the layer's own coordinate system; layer reads
      from the saved file
- [x] Projects embed unsaved edits; edits and saves mark steps out of date
- [x] Tests:
  - [x] section deletion on an open line and on a ring
  - [x] area deletion on a 1-million-point layer
  - [x] round trip of a UTM shapefile with attributes (same coordinates to 1 mm, same records)
  - [x] project keeps unsaved edits
  - [x] staleness
  - [x] browser check `shoreline_edit.js`
- [x] Guide text

## Part E: delete constraint sets
- [x] `/api/constraints/delete` (one nest or all), undoable; question for hand edits
- [x] Layer row cross, "Delete set" and "Delete all sets" in step 4; Generate mesh list and badges updated
- [x] Tests:
  - [x] delete and undo
  - [x] generation after deletion enforces no constraints for that nest
  - [x] an existing mesh keeps its constraint edges
  - [x] browser check `cset_delete.js`
- [x] Guide text

## Finish
- [x] `python -m pytest -q` passes; no page errors in any browser check
- [x] Archive the change and fold the deltas into the specs
