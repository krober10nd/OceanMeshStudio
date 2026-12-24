![OceanMeshStudio](docs/logo/oceanmeshstudio_logo_universal.png)

**Build, check and fix coastal ocean meshes in your web browser.** OceanMeshStudio makes multiscale
triangular meshes with the OceanMesh2D sizing functions, then walks you through every problem area and
fixes the obvious ones for you. It runs on your own computer and needs only Python, numpy and scipy.

## New in version 1.8

- **Large meshes built in less than half the time**: 507,000 nodes in about 2 minutes instead of more than 4, on 4 processor
  cores. The mesh is worked on in tiles, a method that grew out of [SeismicMesh](https://doi.org/10.21105/joss.02687):
  [see how it works](docs/PARALLEL.md)

## New in version 1.7

- **The whole globe in one mesh**, shown on a sphere you can turn, with nests that join as smoothly as you choose
- **Better elements by themselves**: six neighbours at about nine in ten interior nodes
- **Problem areas fixed together**: 247 areas in about 12 seconds instead of 3 minutes, on 2 processor cores
- **Made for large meshes**: 4.6 million nodes read, checked and ready to draw in about 12 seconds
- **Weirs and rivers**: weirs as real internal boundaries, and river discharge written to fort.20

![One mesh, four views: the world ocean on the sphere, the north-west Atlantic, Long Island and New Jersey, and New York Harbor](docs/sphere_view.png)

*One mesh of 118,000 nodes, from 330 km in the open ocean to 100 m in New York Harbor. Nine of every ten interior nodes have six
neighbours, and the mean element quality is 0.986 (1 is equilateral). It was generated and cleaned by the software's automatic
steps; nothing was edited by hand.*

**See any mesh on the sphere.** Choose *Sphere (3D)* as the map projection and turn the globe with the mouse. Shorelines, sizes,
meshes and every drawing and editing tool work on it, and further in it becomes an ordinary map of the place. Robinson, North Pole
and South Pole maps are there too, and a mesh with a coordinate system of its own is shown in that system.

**Mesh the world ocean in one piece.** Set the first nest to *the whole globe*: one mesh with no seam, not at 180&deg; and not
at the North Pole, with ordinary finer nests on top wherever you need detail. Smaller domains can lie anywhere: across an ocean,
across 180&deg; or round a pole.

![The same mesh on a Robinson map, over the Pacific across 180 degrees, and over the Arctic](docs/global_mesh.png)

**You decide how smoothly nests join.** One number for each nest says how fast elements may grow away from it, and the size
function never grows faster. See the result on the map before you build. Below, the same domain and the same nest; only the
growth differs.

![The same domain and nest meshed with growth rates of 5, 12 and 35 percent away from the nest](docs/nest_smoothness.png)

**Cleaner elements by themselves.** After generation the connections are evened out: about nine in ten interior nodes end with
six neighbours (seven in ten without it), elements are close to equilateral, and the shoreline's nodes are spaced in step with the sizes. Inlets too narrow for
an element can be left out, with the shoreline exact everywhere else.

**From the shoreline to the finished mesh.** The US East Coast and Gulf of Mexico at 1 km to 50 km, with New York at 30 m:

![The US East Coast and Gulf of Mexico example: a 1 km to 50 km mesh with a 30 m New York inset, shaded by topography and bathymetry](docs/hero.png)

## What it does

- **Try it in a minute**: a small made-up harbor comes with it, with a tour from the data to a mesh that runs over the land to
  5 m wherever water can reach, keeps the shoreline as element edges and has a hurricane levee as a weir. Nothing to download.
- **Lose nothing to a crash**: unsaved work is copied every few minutes and offered again at the next start.
- **Mesh the whole globe**: one mesh joined across 180&deg; and the North Pole, 4 km and up as usual, with finer nests on top.
- **See it on a sphere**, or on a map laid out in the mesh's own coordinate system.
- **Build a mesh**: shorelines, a domain you draw (boxes you can rotate, edges you can bow into arcs) and
  nested finer regions; distance, feature size, wavelength, slope and channel sizing; gradation and a
  Courant number limit; lines kept as mesh edges; boundary conditions made for you.
- **Mesh the floodplain**: up to an elevation, only where water can reach (a bathtub fill from the open water and seeds you add), or inside a boundary
  you have drawn; finest at the shoreline, with its own largest size over land.
- **Put in weirs**: two faces of paired nodes with no element between them, however narrow the weir; crossings and sharp
  bends are found, with suggested repairs. Crests come from one number or from surveyed points (.xyz).
- **Even out the connections**: six neighbours at about nine in ten interior nodes, by itself after generation or on any mesh you open.
- **Fix it with the automated walkthrough**: problem areas are visited worst first, each change is shown
  before and after, and changes that are clearly safe can be kept automatically (see below).
- **Mend narrow channels**: where a channel is one element wide, refine it so that it can carry flow, or delete it; or leave out
  water too narrow for an element from the start.
- **Work on large meshes**: an edit touches only its surroundings, so a mesh of millions of nodes stays quick to work on.
  From about 40,000 nodes a mesh is generated in tiles, several at a time.
  All your processor cores are used, or as many as you choose, and the mesh is the same whatever the number
  ([how the cores are used](docs/PARALLEL.md)).
- **Estimate it first**: how many nodes a design will have, in seconds, before building it.
- **Build it again without the viewer**: `oceanmeshstudio build project.om2c --set harbor.h0=30` makes the same mesh as the viewer, for resolution
  studies and runs overnight.
- **See what the mesh keeps**: draw a transect to compare the elevation model with the mesh along it, with the flow area of both.
- **Know where it falls short**: every channel is compared with the elevation model, bank to bank, and those that lose too much of their
  flow are listed; and the few places that hold the time step down are shown, with what mending them gains.
- **Hand it over with a report**: one page with the numbers, pictures, checks, settings and data sources.
- **Make pictures for a report**: the map at up to four times the size of the screen, with title, colour bar and scale bar.
- **Get in and out quickly**: drop files onto the map, reopen recent projects, and save views to return to.
- **Check your data**: shorelines and outlines checked for meshing (crossings, gaps, spikes, specks), fixed
  copies, editing points one by one or as a group, and saving as shapefile or GeoJSON.
- **Finish it**: interpolate topography and bathymetry from a stack of elevation models (coarsest to
  finest, the finest winning, nothing mosaicked), set or delete boundaries by clicking, remesh or extract regions,
  nest finished meshes into a parent with blend zones you see and drag on the map, project to any
  coordinate system, and save as ADCIRC (Advanced Circulation model) `fort.14`, SCHISM `hgrid.gr3`,
  WAVEWATCH III `.msh` or SMS (Surface-water Modeling System) `.2dm`.
- **Inspect it**: hover to read the value of whatever the mesh is coloured by (press X), at nodes and elements.
- **Choose its look**: glass or solid boxes over the map, and motion on or off (**File ▾ Look and motion**).
- **Set up the run**: ADCIRC nodal attributes (fort.13) from defaults, polygons, rasters or land cover
  (Manning's n, canopy, directional wind roughness; NLCD, C-CAP, ESA WorldCover or your own table, shown
  and editable), and run control (fort.15) with tides from TPXO and hurricane winds (a parametric vortex
  from a best track, or Oceanweather wind files). River discharge, constant or as a time series, is shared over each river's
  nodes and written to fort.20.

## The automated walkthrough

Press **N** to go to the worst problem area and **R** to improve it. Each change is shown before and after
with an estimate of how likely it needs your review (lower when it is in the interior and every measure got
better). **Fix the obvious ones** runs through every area, keeps the changes under the level you choose
and sets the rest aside for you to look at. It works on many areas at once, on all your processor cores: 247 areas
of a 113,000-node mesh in about 12 seconds on 2 cores.

![Reviewing one change: before and after, and how likely it needs a look](docs/walk_review.png)

![After Fix the obvious ones: 241 changes kept automatically, 6 set aside for review](docs/walk_auto.png)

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
pip install https://github.com/krober10nd/OceanMeshStudio/archive/refs/heads/main.zip
oceanmeshstudio
```

Or, in a copy of this repository, `pip install .` in place of the first line.

Your browser opens the viewer. Press **Try the sample harbor** for a short tour, open a mesh from **File**, or start one with
**Add data** or **File ▾ Example region: ECGC**. Press **?** for the keyboard shortcuts. To start with a mesh:
`oceanmeshstudio gui fort.14`.

## The example in these pictures

The pictures of the viewer show OceanMesh2D's Example 3, the US East Coast and Gulf of Mexico (ECGC), set up from
**File ▾ Example region: ECGC** with its New York inset. The walkthrough's two pictures start from a mesh exactly as the iterations
leave it, with evening out and cleaning turned off, so that there is something to fix; the large picture shows the finished mesh of
112,000 nodes. On a 2-core machine the domain takes about 30 s, the size function about 20 s and the mesh about 80 s.

Shorelines: GSHHS (Global Self-consistent, Hierarchical, High-resolution Geography; Wessel and Smith 1996), full resolution.
Depths: ETOPO2 (2-minute global relief, NOAA National Centers for Environmental Information). The scripts that make the pictures are
in `docs/tools/` (`feature_pictures.py` and `front_page.js`).

## Coming next

Internal tide friction and sponge layers calculated from data, NOAA station lists in fort.15, SCHISM
vertical grids and boundary forcing files.

## Learn more

- The [full guide](docs/GUIDE.md) covers every feature, the command line and the Python interface.
- [Parallel processing in OceanMeshStudio](docs/PARALLEL.md): threads, worker processes, tiles, performance, and how to add
  parallel code.

## Test

```
pip install ".[test]"
python -m pytest -q
```

## Licence

GPL-3.0-or-later. Keith Roberts.
