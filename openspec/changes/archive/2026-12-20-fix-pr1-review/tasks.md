## Fixes (one commit)
- [x] Projects keep nodal attributes (fort.13 beside the project mesh, metadata, user defaults); undo keeps metadata;
      fort.13 read drops cached fields; history keeps built layers by name; command line keeps constraint sidecars
- [x] SCHISM overwrite of both files; WAVEWATCH III refuses planar meshes without longitude/latitude
- [x] WKT kept on parsed projections without EPSG; pyproj units
- [x] File text escaped in the viewer (names, paths, coordinate-system labels, notes, file browser)
- [x] Vector checks: shared frame, exact gaps, ordered duplicates, wrap only on rings, segment distance in
      Douglas-Peucker; ring closing edge in point editing
- [x] Land cover: halo, unlisted classes, tile budget; closed rings only for attribute polygons; raster attribute
      without a coordinate system; colouring reloaded; table dialogs; stack choice kept
- [x] Tides: window reads per constituent, complex wet test, time zones
- [x] Constraint nodes fixed; merge holds constraints; lock distance per loop; clipping at the box; transition segments;
      constraint ticks mark the domain; no sets ticked means none; extent outline in size checks; estimate factor
      and size h0; LZW self-reference; stack order in the recipe; nest zone race; screenshot script inputs
- [x] Tests (`tests/test_review_fixes.py`, browser check `escape_text.js`); `python -m pytest -q` passes
- [x] Reply to each review thread with the fix and resolve it
- [ ] Measure the ECGC estimate again on Keith's machine (with the other ECGC numbers)
