![OceanMeshStudio](docs/logo/oceanmeshstudio_logo_universal.png)

**Build, check and fix coastal ocean meshes in your web browser.** OceanMeshStudio makes multiscale
triangular meshes with the OceanMesh2D sizing functions, then walks you through every problem area and
fixes the obvious ones for you. It runs on your own computer and needs only Python, numpy and scipy.

![The US East Coast and Gulf of Mexico example: a 1 km to 50 km mesh with a 30 m New York inset, shaded by topography and bathymetry](docs/hero.png)

## What it does

- **Build a mesh**: shorelines, a domain you draw (boxes you can rotate, edges you can bow into arcs) and
  nested finer regions; distance, feature size, wavelength, slope and channel sizing; gradation and a
  Courant number limit; lines kept as mesh edges; boundary conditions made for you.
- **Fix it with the automated walkthrough**: problem areas are visited worst first, each change is shown
  before and after, and changes that are clearly safe can be kept automatically (see below).
- **Estimate it first**: how many nodes a design will have, in seconds, before building it.
- **Check your data**: shorelines and outlines checked for meshing (crossings, gaps, spikes, specks), fixed
  copies, point editing, and saving as shapefile or GeoJSON.
- **Finish it**: interpolate topography and bathymetry, set boundaries by clicking, remesh, extract or
  merge regions, project to any coordinate system, and save as ADCIRC (Advanced Circulation model)
  `fort.14`, SCHISM `hgrid.gr3`, WAVEWATCH III `.msh` or SMS (Surface-water Modeling System) `.2dm`.
- **Set up the run**: ADCIRC nodal attributes (fort.13) from defaults, polygons, rasters or land cover
  (Manning's n, canopy, directional wind roughness; NLCD, C-CAP, ESA WorldCover or your own table), and
  run control (fort.15) with tides from TPXO.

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
