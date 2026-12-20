# Design: patches, layer removal, smoothing default, shoreline editing, deleting constraint sets

## A. Patches (`meshops.patch`)

`patch(mesh, polygon_lonlat, mode="fill" | "remesh" | "both", size=None, domain=None, max_elems=20000)`

The steps, in the mesh's local projection (`_frame`, as `remesh_patch` does now):

1. **Elements removed.**
   - For `remesh` and `both`: the elements whose centres lie inside the polygon.
   - For `fill`: none.
   - Elements touching a weir face pair or a constraint segment's nodes are not removed. The constraint segment's
     nodes become fixed points of the patch, and its edges become fixed edges of the fill (`bedges`).
2. **Region to fill.** The region is the drawn polygon, intersected with the meshing region when a domain is built
   (`domain` signed distance below 0, as in generation), minus the elements kept. Its edge is made of three kinds of
   piece:
   - **mesh edges**: boundary edges of the kept mesh that lie inside the polygon or on its edge. Their nodes are
     reused as fixed points, so the patch joins edge to edge;
   - **meshing boundary**: the domain's boundary inside the polygon, resampled by the size function;
   - **drawn edge**: the polygon's own edge, in open water or where no domain is built, resampled by the size function.
   Pieces of the region smaller than one element of the local size are left alone, and so are pieces not touching
   the mesh when the mesh is not empty there. An empty result is reported ("nothing to fill: the area is already
   meshed or outside the meshing region").
3. **Sizes.** In order of use:
   - the built size function, if it is up to date with the domain (`self.build["efx"]`, sampled at the fill points);
   - else the sizes of the removed elements and of the kept elements next to the region (nearest four, as now);
   - else a typed size in metres.
   Sizes are graded from the fixed edge lengths with `boundary_graded_size`, as now.
4. **Fill.** `fill_region` as now: Delaunay with fixed boundary edges, up to four attempts with more clearance.
   - If an edge of the region is still lost, the patch is refused with the reason. It is never stitched with a gap.
   - After the fill, flips and smoothing run inside the patch only (the nodes on its edge stay put), to the mesh's
     quality target.
5. **Stitch** (`_stitch`, as now):
   - depths of new nodes from the elevation model stack when one is loaded and covers them, else barycentric from
     the old mesh, else the nearest node;
   - nodal attributes from the nearest node;
   - `mesh.constraints` carried.
6. **Boundaries.**
   - Strings away from the patch are kept (`_keep_bc`).
   - A land or island string whose nodes the patch removed, or whose edge the patch moved outward, is cut at the
     patch. The new outer edge of the patch is added to the neighbouring land string when that string runs on both
     sides of the patch.
   - Otherwise the viewer reports "boundaries changed near the patch: make boundaries again" and marks Boundaries.
7. **Limit.** More than `max_elems` (20,000) removed or added is estimated from the region's area and the mean size
   before the fill runs. The preview request then returns `large: N` without filling, and the viewer asks "This patch
   is large (N elements); Generate mesh or a nest may suit it better. Go ahead?". The fill runs only with
   `allow_large: true`. `oceanmeshstudio patch` needs `--allow-large`, and `meshops.patch(max_elems=None)` lifts the
   limit.

The result is checked before it is offered:
- no inverted elements;
- no edge used by three elements;
- no overlap with kept elements (each new element's centre outside every kept element).
The preview (`/api/patch` with `preview: true`) returns:
- the new elements, with their qualities;
- the removed element ids;
- counts, and the smallest and mean quality before and after.
Accept applies it as one undo step and adds "patch (fill / remesh) N elements" to the mesh's history.

**In Edit by hand:** the modes row gains **Patch**. Its options are:
- what to do (Fill empty space / Remesh / Both);
- size (size function / like the neighbours / a typed size, in m);
- Draw polygon and Draw box (the same drawing as Select an area);
- Preview, Accept and Discard.
The preview draws the new elements coloured by quality over the map, and the removed ones hatched. Esc discards.

## B. Removing a layer

`State.remove_layer(lid, dry_run=False)` returns `uses`:
- nests by number and role (outline, shoreline, elevation model, constraint);
- the elevation model stack;
- constraint sets made from it;
- nest plan steps (a mesh layer);
- generated layers made from it;
- unsaved edits.

The page calls it with `dry_run` first and asks only when `uses` is not empty. When the removal goes ahead:

**On the server:**
- `layers`;
- `dem_order`;
- `build["nests"]`: the ids are dropped from `outline`, `shorelines`, `dems` and `constraints`, and a nest whose
  outline was the layer is dropped;
- `fields["elevation"]` and the colourings made from the layer;
- `nest_plan` steps holding it;
- `_vcheck` and edit history.
- `made_from` of other layers, and the inputs recorded with the mesh, are replaced by `{"name": ..., "removed": true}`.
- The domain, size function and constraint sets the layer fed are marked stale (the same flags a nest change sets).

**On the page:**
- `S.nests`, `S.layerGL` (`dropLayer`), `S.vedit` and `S.vmarks`;
- the layer's settings in the layers panel;
- the selection if it was the layer;
- the Elevation models window and the constraint ticks;
- the recipe row state (so step 5 shows a red cross when its inputs changed).

Generated layers made from the removed layer (a smoothed copy, contours) are kept: they are layers of their own.
Their row no longer links to it. Fast copies in the cache folder are kept: they are a cache keyed by file, used if the
file is added again, and the guide says so.

**Test of "no longer persists":** add a shoreline and an elevation model, use both in nest 1, build the domain, remove
both, then:
- `/api/state`, a page reload, the debug report summary and a saved project hold no id or path of either;
- the project reopens with nest 1 holding neither;
- step 2 shows a red cross.

## C. Smoothing default

The default `window` becomes 0 in three places:
- `domain.Nest.window`;
- the server's `num("window", ...)`;
- `newNest` in the page (now `k === 0 ? 5 : 0`).

The field's tooltip says the default is off because smoothing moves the meshing boundary off the shoreline. Projects
store `window` per nest, so they open unchanged. The ECGC example is measured again with smoothing off, and the numbers in
the specs and the guide are updated.

## D. Shoreline editing and saving

**Attributes.** `read_shapefile` reads the .dbf (types C, N, F, L, D) into `L.records`, one record per part, kept with
the part through every edit:
- a split copies the record;
- a deleted part drops its record.
GeoJSON keeps `properties` the same way.

**Deleting.** New `vector_edit` operations:
- `delete_range` (part, i, j, `way`);
- `delete_area` (polygon in Mercator coordinates, applied to every part on the server in bounded strips, so a
  9.3-million-point layer works).
For a ring with its first point repeated, the run is taken with wrap-around and the ring becomes an open line starting
after the deleted run. The undo history stores only the parts changed (part id, old array, old record), so that 100
steps stay small on large layers.

**Saving.** `vector_save(id, mode="beside" | "over" | "as", path=None)`:
- `beside` writes `<stem>_edited<ext>`, with `_edited2` and so on if that exists;
- `over` copies the original files once to `<stem>.original.*`, then overwrites them;
- `as` writes to a chosen path.
The layer's own coordinate system is written back:
- built-in projections (UTM, transverse Mercator, Lambert conformal conic, Albers and the others in `crs.py`)
  project forward;
- any other coordinate system needs pyproj; without it the file is written in longitude/latitude with a WGS84 .prj,
  and the message says so.
The original .prj is copied as it was.
- Shapefile: rings as polygons, open lines as polylines, in a second `_lines` file when both exist (as now).
- GeoJSON: one file.
After saving, the layer's `path` points to the file written, "(edited)" is cleared, and the undo history is kept.

**Projects.** A layer with unsaved edits is embedded (parts, closed, records) like a drawn layer. On reopening, it shows
"edited, not saved to a file" and keeps its original path for Save.

**Staleness.** An edit or save marks a layer used by a nest as changed: domain, size function and constraint steps get
a red cross. A constraint layer marks only constraints.

## E. Deleting constraint sets

`/api/constraints/delete {nest | all}`:
- removes `build["csets"]["sets"]` entries and their layers;
- pushes them on the constraint undo stack (one step, restorable with Undo);
- returns the hand-edit counts for the question.
Generate mesh's list is rebuilt. A nest with no set shows step 4 unbuilt for it. When no nest has a set, step 4's badge
shows its number. `mesh.constraints` of a mesh already generated is not touched.
