# Design

## Sample harbor
- **Made by code, not shipped.** `sample.py` draws the coast from a few curves and works the elevation out from the distance to it, so
  the elevation is 0 m exactly where the shoreline is. The files are the same on every computer, and the package does not grow.
- **Made up, and placed in the open Atlantic** (35 N, 60 W), so that nobody takes it for a real place or its depths for a survey. The basemap is
  switched off for it.
- **Floodplain and kept shoreline.** Both nests mesh the land up to 5 m, some 400 to 1,500 m inland, and the shoreline is a constraint in both. It is given a second time as lines, because the land polygon has far sides that are no
  shoreline. 944 of its 946 points are kept.
- **A levee as on the Gulf coast** (Keith's request, 2026-12-23), as a weir: around low ground (0.8 m) between the harbor and the river. The crest (4.5 m) is below the floodplain contour (5 m), so that a
  surge the mesh can hold can go over it. Its ends stop where the ground is 0.1 m above the crest. In the mesh, water gets round them only at 4.57 m; stopping at the
  crest's own height it was 4.43 m. A test keeps this true.
- **Real files.** The shoreline (GeoJSON), the waterline (GeoJSON), the levee (GeoJSON) and the elevation model (GeoTIFF) are written to `OceanMeshStudio sample` in the home folder and
  added as anyone's data is. A file the user has changed is never replaced: the next free folder is used.
- **Small.** About 10,900 nodes, so every step takes a few seconds at most.
- **Generation's two finishing touches are off for it**, so that the walkthrough, the last step, has something to fix (40 items, 26 left for a person to look at).

## Autosave
- **What is kept** is a project file plus arrays. The mesh and hand-edited lines go into `.npz` files: exact, and quick (5.3 million
  nodes: 0.07 s under the lock and 0.1 s to write, against 3.1 s for fort.14; measured on 2 cores); layers from files are kept by path, as in projects. Restoring is opening a project.
- **The mesh's tables are copied under the state lock and written after it is released**, because large meshes are edited in place.
- **It never makes anyone wait**: when the state is busy the autosave is skipped and tried again soon.
- **Unsaved work** is decided from the content (nests, drawn or edited lines, constraint sets, nodal attributes, discharge, the mesh), not from
  a count of clicks. Colours, the view and an added data layer alone are not work. The sample is not work until something is added to it.
- **Whole or not at all**: files are written beside the old ones and the project file is put in place last.
- **Which sessions have ended** is found with a lock on a file held for the life of the program. Process numbers are not used: they are
  used again, and asking about one ends the program on Windows.
- The five newest ended sessions are kept.
