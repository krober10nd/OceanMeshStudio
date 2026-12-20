# Change: Patches in Edit by hand, clean layer removal, smoothing off by default, shoreline editing and deleting constraint sets

Status: proposed 2026-12-20 on `dev-v1.5` (part of 1.5.0), at Keith's request. Decisions (Keith, 2026-12-20):
- Save writes `<name>_edited` beside the original by default;
- patches over 20,000 elements warn, then run;
- the ECGC example follows the new smoothing default;
- removing a nest's outline layer removes the nest.
Built 2026-12-20 on `dev-v1.5` in five commits (parts C, B, E, D, A). Still to do on Keith's machine: measure the ECGC
reference numbers again with smoothing off (GSHHS and SRTM15+ are not on the build machine).

## Why
1. **Small fixes need a quicker tool than Generate.** Coastal meshes often have a narrow gap between the mesh and the
   meshing boundary, or a handful of poor elements along a channel (for example a tidal creek where the mesh stops
   short of the beach and the elements left in the channel have quality 0.4 to 0.6). Today the user can:
   - remesh a drawn area, but only from Mesh operations, sized from the removed elements, not the size function;
   - make elements one at a time with Create elements.
   Nothing fills empty space inside the meshing boundary, and nothing does either job from Edit by hand.
2. **Removing a layer leaves traces behind.** The cross on a layer row removes the layer from the server's list and
   frees its drawing, and nothing else. The layer's id stays in:
   - the nests (outline, shorelines, elevation models, constraint layers) on the page, and in the copy the server keeps
     of the last domain build, so a page reload brings the references back;
   - the elevation model stack order (`dem_order`);
   - the build records (`made_from`, the inputs recorded with a generated mesh), so steps keep naming it;
   - the vector check markers and any edit session on it;
   - the next project save, through the nests.
   Build steps that used the layer are not marked out of date.
3. **Shoreline smoothing moves the meshing boundary.** The outer nest smooths shorelines with a 5-point moving
   average by default (OceanMesh2D's `window`). On a detailed shoreline this pulls the meshing boundary off the real
   shoreline, so the boundary is inaccurate. Nests after the first already default to off.
4. **Imported shorelines can only be edited point by point, and edits are easily lost.** Edit points drags, inserts
   and deletes single points (up to 30,000 points in view) and can delete a whole part. It cannot remove a stretch of
   shoreline. The edits are not kept safely:
   - **Save as** always writes longitude/latitude and drops the shapefile's attribute table (the reader never reads
     the .dbf);
   - a project saved after editing refers to the original file, because the file still exists, so reopening the
     project loses the edits;
   - editing a shoreline that a nest uses does not mark the domain out of date.
5. **A constraint set cannot be deleted.** Once step 4 has built a set for a nest, it can be rebuilt, edited or left
   unticked in Generate mesh, but not removed. The user may want no constraints for a nest, or to start that nest's
   set again from nothing.

## What changes
Five parts, one commit each (lettered as in `tasks.md`):

- **A. Patches in Edit by hand** (request 1).
  - A new tool, **Patch**, in Edit by hand. The user draws a polygon or box and chooses:
    - **Fill empty space**: meshes the part of the drawn area that is inside the meshing region and holds no
      elements;
    - **Remesh**: replaces the elements whose centres are inside the drawn area;
    - **Both**: does both in one step.
  - The new elements join the existing mesh edge to edge, reusing its nodes on the patch's edge. Where the drawn area
    reaches past the meshing boundary, the patch follows the meshing boundary.
  - Element sizes come from the size function when one is built and up to date. Otherwise they come from the
    neighbouring elements, or from a typed size.
  - The patch is previewed with its element qualities (Accept or Discard) and is one undo step.
  - For quick fixes and small areas: an area that would remove or add more than 20,000 elements asks first ("This
    patch is large (N elements); Generate mesh or a nest may suit it better. Go ahead?") and then runs.
  - Kept through a patch: constraint segments, boundary strings away from the patch, depths and nodal attributes.
  - "Remesh the drawn area" in Mesh operations uses the same code.
  - `oceanmeshstudio patch` and `meshops.patch()` mirror it.
- **B. Removing a layer removes everything about it** (request 2).
  - The cross on a layer row removes the layer and every reference to it, on the server and on the page:
    - nests: outline, shorelines, elevation models and constraint ticks;
    - the elevation model stack and its order;
    - vector checks and edit sessions;
    - per-layer settings in the page;
    - the server's copy of the nests.
  - A layer that builds depend on is removed only after a question that names its uses (for example "Used by nest 1
    (shoreline) and the elevation model stack. Remove it?"). A layer with unsaved edits says so in the question.
  - Steps that used it are marked out of date (red cross).
  - A nest whose outline layer is removed is removed with it.
  - Mesh history keeps only the layer's name, marked "(removed)", with no link to it.
  - After removal, a page reload, a project save and reopen, and a debug report show no trace of the layer apart from
    that history line.
- **C. Shoreline smoothing off by default** (request 3).
  - Every nest starts with shoreline smoothing 0 (off), the outer nest included: in the page, in the server's default
    and in `domain.Nest`.
  - Projects keep the value they were saved with.
  - The ECGC example follows the new default. Its reference numbers in the specs and the guide are measured again.
- **D. Edit imported shorelines: move points, delete sections, save** (request 4).
  - Edit points keeps moving, inserting and deleting single points, and adds:
    - **Delete a section**: click two points on the same line to delete the points between them (for a ring, the
      shorter way round; Shift takes the other way);
    - **Delete in an area**: draw a polygon or box to delete every point of the layer inside it, at any number of
      points (not limited to the 30,000 in view).
  - Deleting a section splits an open line in two and opens a ring into a line. Pieces left with fewer than two
    points are dropped.
  - Each deletion is one undo step. The layer keeps up to 100 undo steps.
  - **Save** writes the edited layer to a file in the same format and the same coordinate system (with the original
    .prj), keeping the attribute table. A piece split from a part copies that part's attributes. By default, Save
    writes a new file next to the original (`<name>_edited.shp`), and the layer then reads from that file. Saving
    over the original is an option, which keeps a one-time backup.
  - Projects keep unsaved edits: a project saved with an edited layer embeds the edited lines and says so.
  - Editing a layer that a nest uses marks the domain and later steps out of date.
- **E. Delete a constraint set** (added during this chat).
  - A constraint set can be deleted from its layer row (the cross), from step 4 for one nest ("Delete set"), or all
    at once ("Delete all sets").
  - A set with hand edits asks first ("Delete the set for nest 2 and its 14 hand edits?").
  - Deleting is one undo step.
  - The nest's step 4 badge goes back to unbuilt, and the set leaves Generate mesh's list. Generation then enforces no
    constraints for that nest until a set is built again.
  - A mesh already generated keeps its constraint edges.

## Impact
- Specs:
  - `mesh-improvement`: Patches in Edit by hand (added); Operators (modified: remesh shares the patch code).
  - `viewer`: Removing a layer (added); Build step status (modified: removal and shoreline edits mark steps).
  - `sizing-and-domain`: Multiscale nests (modified: smoothing off by default for every nest).
  - `vector-data`: Load vector layers, Edit points, Save layers (modified); Delete sections (added).
  - `mesh-io`: Project files (modified: removed layers gone; edited layers embedded).
  - `constraints`: Delete constraint sets (added); Constraint sets in generation (modified).
- Code:
  - `meshops.py`: `patch()`; `remesh_patch` becomes a call to it.
  - `gui/server.py`:
    - `/api/patch` (preview and accept);
    - `remove_layer` (full clean-up, a dry run that lists uses);
    - `vector_edit` (section and area deletion, deeper undo);
    - `vector_save` (Save next to or over the original);
    - `/api/constraints/delete`;
    - project save (embedded edits);
    - default `window` 0.
  - `gui/index.html`: Patch tool; removal question and page clean-up; Delete section and Delete in an area; Save on the
    layer row; constraint set delete buttons; smoothing default.
  - `geodata.py`: .dbf reader and writer of attributes; writing in the layer's own coordinate system.
  - `domain.py`: `Nest.window = 0`.
  - `cli.py`: `oceanmeshstudio patch`.
- Tests: library and `State` tests per part; browser checks `patch.js`, `layer_remove.js`, `shoreline_edit.js`,
  `cset_delete.js` (and `nest_shorelines.js` updated for the smoothing default); guide text and pictures retaken.
- Dependencies: none added. Writing back in a coordinate system the built-in projections cannot write needs pyproj
  (optional); without it Save writes longitude/latitude and says so.
- Behaviour change: new nests no longer smooth shorelines, so meshing boundaries, node counts and timings on the ECGC
  example change slightly.

## Decisions
1. **Saving an edited shoreline:** writes `<name>_edited` next to the original by default; overwriting (with a
   one-time backup) is an option.
2. **Patch size:** above 20,000 elements removed or added, the viewer warns and asks, then runs.
3. **ECGC example:** follows the new default (smoothing off); its reference numbers are measured again.
4. **Removing a nest's outline layer:** removes the nest with it, after the question that lists the layer's uses.
