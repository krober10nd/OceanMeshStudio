## Part A: patches in Edit by hand
- [ ] `meshops.patch(mesh, polygon, mode, size, domain, max_elems)`: removal, region to fill (mesh edges, meshing
      boundary, drawn edge), sizes (size function, neighbours, typed), fill, local flips and smoothing, stitch,
      boundaries, size warning above 20,000 elements (`allow_large`)
- [ ] `remesh_patch` calls `patch(mode="remesh")`; Mesh operations uses it
- [ ] `/api/patch` preview and accept; one undo step; mesh history entry
- [ ] Edit by hand: Patch tool (mode, size, draw polygon or box, Preview, Accept, Discard, Esc)
- [ ] `oceanmeshstudio patch mesh.14 out.14 --polygon poly.csv [--mode fill|remesh|both] [--size M] [--project p.om2c] [--allow-large]`
- [ ] Tests:
  - [ ] fill a gap between a mesh and its meshing boundary: valid, edge to edge, follows the boundary
  - [ ] remesh poor elements: smallest quality rises
  - [ ] sizes follow the size function to within 25 %
  - [ ] constraint edges and weirs kept
  - [ ] warning and confirmation above 20,000 elements
  - [ ] `State` preview, accept, undo
  - [ ] browser check `patch.js`
- [ ] Guide text and a picture (a creek gap filled)

## Part B: removing a layer removes everything about it
- [ ] `remove_layer(lid, dry_run)` with `uses`; clean-up of nests, stack, fields, nest plan, checks, edit history, lineage
      (name marked removed); stale flags
- [ ] Page: question naming the uses; `S.nests` and settings cleaned; nest dropped with its outline; red crosses
- [ ] Tests:
  - [ ] removed layer absent from `/api/state`, the reloaded page, the debug report and a saved project
  - [ ] the project reopens with the nest holding neither layer
  - [ ] browser check `layer_remove.js` (including a page reload)
- [ ] Guide text (what removal does; fast copies stay in the cache)

## Part C: shoreline smoothing off by default
- [x] `window` default 0 in `domain.Nest`, the server and new nests on the page; tooltip
- [x] ECGC example follows the default (off): `newNest` gives every nest 0, the example included
- [ ] Measure the ECGC numbers again on Keith's machine (GSHHS and SRTM15+ are not on the build machine) and update
      the specs, the README and the guide (the guide says they are being measured again)
- [x] Tests: a new nest has window 0; a project with window 5 keeps it; browser check `nest_shorelines.js` updated
- [x] Guide text

## Part D: edit imported shorelines
- [ ] .dbf attributes read and written; GeoJSON properties kept; records follow splits and deletions
- [ ] `delete_range` and `delete_area` (server side, any size); 100 undo steps storing changed parts only
- [ ] Page: Delete a section (two clicks, Shift for the other way), Delete in an area (polygon or box), counts in a toast
- [ ] Save (beside as `<name>_edited` by default, over with a one-time backup, as), in the layer's own coordinate system; layer reads
      from the saved file
- [ ] Projects embed unsaved edits; edits and saves mark steps out of date
- [ ] Tests:
  - [ ] section deletion on an open line and on a ring
  - [ ] area deletion on a 1-million-point layer
  - [ ] round trip of a UTM shapefile with attributes (same coordinates to 1 mm, same records)
  - [ ] project keeps unsaved edits
  - [ ] staleness
  - [ ] browser check `shoreline_edit.js`
- [ ] Guide text

## Part E: delete constraint sets
- [ ] `/api/constraints/delete` (one nest or all), undoable; question for hand edits
- [ ] Layer row cross, "Delete set" and "Delete all sets" in step 4; Generate mesh list and badges updated
- [ ] Tests:
  - [ ] delete and undo
  - [ ] generation after deletion enforces no constraints for that nest
  - [ ] an existing mesh keeps its constraint edges
  - [ ] browser check `cset_delete.js`
- [ ] Guide text

## Finish
- [ ] `python -m pytest -q` passes; no page errors in any browser check
- [ ] Archive the change and fold the deltas into the specs
