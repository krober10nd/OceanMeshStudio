# Tasks: OceanMeshStudio 1.5 foundations (branch dev-v1.5, pull request #1)

## 1. Coordinate systems
- [x] 1.1 Albers, polar stereographic, Mercator, CPP in numpy; EPSG table; WKT; optional pyproj
- [x] 1.2 Place a planar mesh (any system) and project meshes (viewer, undo, `oceanmeshstudio project`)
- [x] 1.3 Tests against Snyder's worked examples; round trips

## 2. Estimate before meshing
- [x] 2.1 `edgefx.quick_estimate` (h0 x f, 2f, 4f; log-log quadratic); Estimate nodes button
- [x] 2.2 ECGC check: 87,353 in 4 s against 85,115 (full) and 81,657 (mesh)

## 3. Vector data
- [x] 3.1 `vectors.py`: checks, fixes, Douglas-Peucker; strips for bounded memory (GSHHS full in about 1 minute)
- [x] 3.2 Viewer: Check for meshing, markers, Fixed copy, Edit points, Save as shapefile/GeoJSON

## 4. Nodal attributes (fort.13)
- [x] 4.1 `nodal.py`: attributes as node values; default, polygon, raster, tau0, land cover; read/write fort.13
- [x] 4.2 Directional wind roughness (ADCIRCModules algorithm, FFT), matching its loop to 1e-6
- [x] 4.3 Tables: NLCD, C-CAP, ESA WorldCover (text files); viewer panel; colour by attribute

## 5. Run control (fort.15)
- [x] 5.1 `tides.py`: UTide nodal factors (TideFac check); TPXO boundary interpolation
- [x] 5.2 `fort15.py`: Make_f15 defaults, writefort15 layout; viewer panel

## 6. Formats
- [x] 6.1 SCHISM hgrid.gr3 + hgrid.ll; WAVEWATCH III Gmsh .msh; Save as format choice

## 7. Review (Copilot, commits 7593b43 and 2791743)
- [x] 7.1 Albers longitude normalisation; projection, export and vector review fixes; 130 tests

## Left for later
- [ ] Internal tide friction and sponge layers calculated from data (settable by value/polygon now)
- [ ] NOAA station lists in fort.15; SCHISM vgrid and bctides; global meshes
- [ ] Merge pull request #1 and publish the v1.5.0 release (Keith)
