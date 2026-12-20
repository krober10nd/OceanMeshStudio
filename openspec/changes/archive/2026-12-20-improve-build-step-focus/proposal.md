# Change: Build steps that keep the viewer focused and say when they must be run again

## Why
While building a mesh the viewer shows every input, built layer and the previous mesh at once, which is too
much to read. Opening the next Build step left it wherever it fell in the panel. And a change in an earlier
step (h0, a shoreline, a size setting) silently made later steps out of date.

## What changes
- A Build step that opens (clicked, or opened by the previous step finishing) scrolls to the top of the panel.
  Following a setting from a layer still scrolls to that setting.
- When a step finishes, only what it made is drawn: after the domain, the meshing boundary and region; after the
  size function, the size function and the meshing boundary; after generation, the mesh and its boundaries.
  Other layers are switched off (and can be ticked back on). Issue markers are hidden while building and come
  back with the new mesh if they were on. The mesh quality box is hidden until there is a mesh.
- Each step's badge shows its number before it is run, a green check when done and up to date, and a red cross
  when something it depends on has changed since, so it must be run again. Step 4's cross comes from the
  generated mesh's record of its inputs and nest settings.

## Impact
- Viewer only (`gui/index.html`); browser check `tests/browser/build_focus.js`; guide text.
