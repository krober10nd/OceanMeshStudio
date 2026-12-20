# Change: OceanMeshStudio 1.5 foundations (archived plan)

Status: all six parts are on `dev-v1.5`, tested and documented in the guide. Internal tide friction and
sponge layers can be set by value or polygon; calculating them from data is left for a later version.

Work happens on the `dev-v1.5` branch and reaches `main` by a pull request. Every feature comes with the
viewer controls, the command line and Python calls where they make sense, tests and a section in the guide.
Dependencies stay numpy and scipy; anything else is optional.

## 1. Coordinate systems and projecting meshes

* Built-in projections (numpy): longitude/latitude, UTM, transverse Mercator, Lambert conformal conic,
  Albers equal-area conic, polar stereographic, Mercator, and ADCIRC's equidistant cylindrical projection
  (CPP, "Carte Parallélogrammatique").
* Coordinate systems named by EPSG (European Petroleum Survey Group) code or read from a `.prj` file
  (well-known text). Codes for the built-in projections are recognised directly.
* When pyproj is installed it handles any coordinate system the built-in set does not cover.
* Project a mesh (and its boundaries, depths and attributes) to any coordinate system and back; save it
  that way; open meshes that are already projected.

## 2. Mesh size estimate before meshing

The node count is already estimated once the size function is built (85,122 estimated against 81,657 made
for the US East Coast and Gulf example). 1.5 adds a quick estimate from the nest settings alone, on a coarse
grid, shown on each nest card and in total, updated as h0, gradation, feature size or the outline change.
It gives a range calibrated against real runs, so designs can be compared before anything is built.

## 3. Vector files: check, edit, save

* A check for meshing: rings not closed, self-intersections, repeated points, spikes, slivers, rings
  crossing each other, gaps between pieces meant to join, holes, wrong ring orientation, and detail finer
  than the nest's h0. Each problem is marked on the map and listed with a fix.
* Fixes: close, remove repeats, untangle crossings, drop slivers and specks, simplify to h0, join pieces.
* Vertex editing: move, add and delete points; split and join lines; draw new pieces.
* Save as shapefile or GeoJSON, in the layer's coordinate system.

## 4. Nodal attributes (fort.13)

* Every attribute OceanMesh2D handles: quadratic friction coefficient, Manning's n, eddy viscosity,
  surface canopy coefficient, primitive weighting (tau0, including the OceanMesh2D calculations),
  surface submergence state, initial river elevation, advection state, subgrid barrier, elemental slope
  limiter, sea surface height above geoid, internal tide friction and sponge layers, and the directional
  wind roughness below.
* Ways to set them: a default, polygons drawn or taken from a layer with a value each (inside or outside),
  a calculation, or values from a raster.
* Land cover: NLCD (National Land Cover Database), C-CAP (Coastal Change Analysis Program) and ESA
  WorldCover out of the box. Each land-cover product is described by a plain text lookup table
  (class, Manning's n, canopy, roughness length, name), so any other region's land cover can be added by
  writing one file.
* Directional wind roughness (`surface_directional_effective_roughness_length`): the algorithm of
  ADCIRCModules (Z. Cobell, GPL-3): for each node, land-cover pixels within 10 km, Gaussian distance
  weights (sigma 6 km), grouped into twelve 30-degree upwind sectors.
* Read, show (as a fill, like depth) and write fort.13.

## 5. Run control (fort.15)

The OceanMesh2D `Make_f15` set-up: run times and options, tidal potential and boundary forcing for chosen
constituents from a global tide model (TPXO, TOPEX/Poseidon cross-over solution) read with numpy, nodal
factors and equilibrium arguments for the start date, stations, and a template the user can edit.

## 6. Mesh formats

SCHISM (Semi-implicit Cross-scale Hydroscience Integrated System Model) `hgrid.gr3` and `hgrid.ll`, and
Gmsh `.msh` as used by WAVEWATCH III, read and written, with their boundaries.

## Order

Coordinate systems first (land cover, wind roughness and the vector checks work in metres), then the
estimate, vector files, nodal attributes, run control and formats. Version 1.5.0 is released once all six
are in, tested and documented.
