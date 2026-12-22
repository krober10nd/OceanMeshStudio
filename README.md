![OceanMeshStudio](docs/logo/oceanmeshstudio_logo_universal.png)

**Build, check and fix coastal ocean meshes in your web browser.** OceanMeshStudio makes multiscale
triangular meshes with the OceanMesh2D sizing functions, then walks you through every problem area and
fixes the obvious ones for you. It runs on your own computer and needs only Python, numpy and scipy.

## New: meshes on the sphere, the whole globe, and nests that join smoothly

![One mesh of the world ocean on the sphere: the Atlantic, the Pacific across 180 degrees, and the North Pole](docs/sphere_view.png)

**See any mesh on the sphere.** Choose *Sphere (3D)* as the map projection and turn the globe with the mouse. Shorelines, sizes,
meshes and every drawing and editing tool work on it, and further in it becomes an ordinary map of the place. Robinson, North Pole
and South Pole maps are there too, and a mesh with a coordinate system of its own is shown in that system.

**Mesh the world ocean in one piece.** Set the first nest to *the whole globe*: one mesh with no seam, not at 180&deg; and not
at the North Pole, with ordinary finer nests on top wherever you need detail. Smaller domains can lie anywhere: across an ocean,
across 180&deg; or round a pole.

![One mesh of the world ocean on a Robinson map, and the same mesh over the North Pole](docs/global_mesh.png)

**You decide how smoothly nests join.** One number for each nest says how fast elements may grow away from it, and the size
function never grows faster. See the result on the map before you build. Below, the same domain and the same nest; only the
growth differs.

![The same domain and nest meshed with growth rates of 5, 12 and 35 percent away from the nest](docs/nest_smoothness.png)

**From the shoreline to the ready mesh.** The US East Coast and Gulf of Mexico at 1 km to 50 km, with New York at 30 m:

![The US East Coast and Gulf of Mexico example: a 1 km to 50 km mesh with a 30 m New York inset, shaded by topography and bathymetry](docs/hero.png)

## What it does

- **Mesh the whole globe**: one mesh joined across 180&deg; and the North Pole, 4 km and up as usual, with finer nests on top.
- **See it on a sphere**, or on a map laid out in the mesh's own coordinate system.
- **Build a mesh**: shorelines, a domain you draw (boxes you can rotate, edges you can bow into arcs) and
  nested finer regions; distance, feature size, wavelength, slope and channel sizing; gradation and a
  Courant number limit; lines kept as mesh edges; boundary conditions made for you.
- **Fix it with the automated walkthrough**: problem areas are visited worst first, each change is shown
  before and after, and changes that are clearly safe can be kept automatically (see below).
- **Estimate it first**: how many nodes a design will have, in seconds, before building it.
- **Check your data**: shorelines and outlines checked for meshing (crossings, gaps, spikes, specks), fixed
  copies, point editing, and saving as shapefile or GeoJSON.
- **Finish it**: interpolate topography and bathymetry from a stack of elevation models (coarsest to
  finest, the finest winning, nothing mosaicked), set boundaries by clicking, remesh or extract regions,
  nest finished meshes into a parent with blend zones you see and drag on the map, project to any
  coordinate system, and save as ADCIRC (Advanced Circulation model) `fort.14`, SCHISM `hgrid.gr3`,
  WAVEWATCH III `.msh` or SMS (Surface-water Modeling System) `.2dm`.
- **Inspect it**: hover to read the value of whatever the mesh is coloured by (press X), at nodes and elements.
- **Set up the run**: ADCIRC nodal attributes (fort.13) from defaults, polygons, rasters or land cover
  (Manning's n, canopy, directional wind roughness; NLCD, C-CAP, ESA WorldCover or your own table, shown
  and editable), and run control (fort.15) with tides from TPXO and hurricane winds (a parametric vortex
  from a best track, or Oceanweather wind files).

## The automated walkthrough

Press **N** to go to the worst problem area and **R** to improve it. Each change is shown before and after
with an estimate of how likely it needs your review (lower when it is in the interior and every measure got
better). **Fix the obvious ones** runs through every area, keeps the changes under the level you choose
and sets the rest aside for you to look at.

![Reviewing one change: before and after, and how likely it needs a look](docs/walk_review.png)

![After Fix the obvious ones: 69 changes kept automatically, 7 set aside for review](docs/walk_auto.png)

## Dependencies

| Needed | For |
|---|---|
| Python 3.9 or newer | everything |
| numpy 1.23 or newer, scipy 1.12 or newer | everything (installed for you by `pip`) |
| A current web browser with WebGL2 (Chrome, Edge, Firefox or Safari) | the viewer |
| *Optional:* rasterio | GeoTIFF compressions the built-in reader does not handle (JPEG, ZSTD) |
| *Optional:* pyproj | coordinate systems beyond the built-in ones (UTM, Albers, polar stereographic, Mercator, Lambert, CPP...) |
| *Optional:* pytest | running the tests |
| *Optional:* internet access | basemap tiles only; everything else works offline |

No GDAL, CGAL, MATLAB or compiler is needed. netCDF-4 grids such as SRTM15+ and GEBCO are read with numpy alone.

## Install and run

```
pip install .
oceanmeshstudio
```

Your browser opens the viewer. Open a mesh from **File**, or start one with **Add data** or
**File ▾ Example region: ECGC**. Press **?** for the keyboard shortcuts. To start with a mesh:
`oceanmeshstudio gui fort.14`.

## The example in these pictures

The pictures show OceanMesh2D's Example 3, the US East Coast and Gulf of Mexico (ECGC), set up from
**File ▾ Example region: ECGC** with the GSHHS (Global Self-consistent, Hierarchical, High-resolution
Geography) full-resolution shoreline and SRTM15+ (Shuttle Radar Topography Mission, 15 arc-second
topography and bathymetry). On a 2-core machine the domain builds in about 9 s, the size function in about 13 s
and the 81,657-node mesh in about 42 s.

## Coming next

Internal tide friction and sponge layers calculated from data, NOAA station lists in fort.15, SCHISM
vertical grids and boundary forcing files, and global meshes.

## Learn more

The [full guide](docs/GUIDE.md) covers every feature, the command line and the Python interface.

## Test

```
pip install ".[test]"
python -m pytest -q
```

## Licence

GPL-3.0-or-later. Keith Roberts.
