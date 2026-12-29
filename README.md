![OceanMeshStudio](docs/logo/oceanmeshstudio_logo_universal.png)

**Build, check and fix coastal ocean meshes in your web browser.** OceanMeshStudio makes multiscale
triangular meshes with the OceanMesh2D sizing functions, then walks you through every problem area and
fixes the obvious ones for you. It runs on your own computer and needs only Python, numpy and scipy.

![A finished mesh in the viewer: the US East Coast and Gulf of Mexico, 1 km to 50 km, with New York at 30 m](docs/hero.png)

*The US East Coast and Gulf of Mexico, from 50 km offshore to 30 m in New York: 111,000 nodes, generated and cleaned by the
software's automatic steps, in just over a minute on 2 processor cores.*

## Coming in version 1.9

- **Match the mesh to its channels**: a channel that carries too little gets its flow back by small changes of depth, seen and adjusted
  on the map first; places where the elevation model itself closes a channel are marked
- **Make a mesh allow a larger time step**: the few places that hold it down are mended one by one or all at once, by moving, flipping
  or removing as little as it takes, or by a slightly shallower bed; seen and adjusted on the map first
- **Fix the obvious ones before opening the viewer**: one command for element quality, the time step and the channels. The viewer then
  shows with signs on the map what was changed, and what was left for you to decide

## New in version 1.8

- **The floodplain, meshed the way you would do it**: only ground that water can reach, sized by the shoreline and not by the
  floodplain's edge, with its own largest size over land
- **Levee and weir crests from surveyed points** (.xyz), set again by themselves whenever the mesh is made anew
- **Can the mesh be relied on?** What every channel carries, what holds the time step down, and a report to hand over with the mesh
- **A transect tool**: the mesh against the elevation model along any line
- **Try it in a minute**: a sample harbor with a short tour, nothing to download
- **Little lost in a crash**: unsaved work is copied every few minutes and offered again at the next start
- **Projects built from the command line**, with the same mesh as the viewer's, for resolution studies and runs overnight
- **Large meshes in less than half the time**: 507,000 nodes in about 2 minutes instead of more than 4, on 4 processor cores.
  The mesh is worked on in tiles, a method that grew out of [SeismicMesh](https://doi.org/10.21105/joss.02687)
  ([how it works](docs/PARALLEL.md))
- **A quieter look**: glass boxes over the map and gentle motion, or solid and still if you prefer
- **Small things**: files dropped onto the map, recent projects, saved views, and the map as a picture for a report

**The floodplain as it is meshed in practice.** Give an elevation, and the ground below it is filled from the open water, as in a
bathtub: low ground that water cannot reach stays out. Or use a floodplain boundary you have already drawn. Elements grow away
from the shoreline, never finer because the floodplain ends there, up to a largest size of their own over land (150 m unless you change it).

![The sample harbor's mesh: over the land up to 5 m, with the shoreline kept as element edges and a hurricane levee as a weir](docs/floodplain.png)

*The sample harbor that comes with the software, meshed up to 5 m. Red: the shoreline, kept as element edges. Purple: a hurricane
levee, a weir with paired nodes on its two faces.*

**Know what your channels carry.** A mesh can pass every check of its elements and still choke a channel. Cross-sections are placed
from bank to bank by themselves, and each is compared with the elevation model. Below, the creek in the east is too narrow for
50 m elements and loses up to half of its conveyance.

![The channels of the sample harbor checked: 24 cross-sections, 4 of them losing more than a fifth of their conveyance, and one place where the elevation model seems wrong](docs/channels_checked.png)

**And give a channel its flow back, without a new mesh.** Each flagged channel opens with its surroundings. The depths of its nodes are fitted
together, to follow the elevation model and carry the same flow, and you see the result before anything changes: on the map, along the
channel and across it. Drag the outline to reach farther or less far, drag the bed to set a depth yourself, then apply it or skip it. Nodes are added only where
none lies in the channel, and the time step is kept unless you say otherwise. In the sample harbor all four flagged sections come back within the
limit with 85 depths changed, by 0.6 m at most, and no node added.

![The mouth of the creek opened: its region, how much deeper each part would get, the bed along the channel, and a cross-section before and after](docs/channel_view.png)

*The mouth of the creek. The elevation model is suddenly shallow here (the question mark), so the view proposes to open the channel to the depth it has on both sides.*

Sometimes it is the elevation model that is wrong: a road over a culvert, or a gap in the soundings, closes a channel that is open. Such places are
marked with a question mark, and you decide whether to open the channel there. The elevation file itself is never changed.
([How it works](docs/GUIDE.md#matching-the-mesh-to-its-channels))

## Since version 1.7

![One mesh, four views: the world ocean on the sphere, the north-west Atlantic, Long Island and New Jersey, and New York Harbor](docs/sphere_view.png)

*One mesh of 118,000 nodes, from 330 km in the open ocean to 100 m in New York Harbor. Nine of every ten interior nodes have six
neighbours, and the mean element quality is 0.986 (1 is equilateral). Nothing was edited by hand.*

**Mesh the world ocean in one piece, and see any mesh on the sphere.** Set the first nest to *the whole globe*: one mesh with no
seam, not at 180&deg; and not at the North Pole, with finer nests wherever you need detail. Choose *Sphere (3D)* as the map
projection and turn the globe with the mouse; every drawing and editing tool works on it.

**You decide how smoothly nests join.** One number for each nest says how fast elements may grow away from it, and the size
function never grows faster. See the result on the map before you build. Below, only the growth differs.

![The same domain and nest meshed with growth rates of 5, 12 and 35 percent away from the nest](docs/nest_smoothness.png)

## What it does

- **Try it in a minute**: a small made-up harbor comes with it, with a tour from the data to a mesh that runs over the land to
  5 m wherever water can reach, keeps the shoreline as element edges and has a hurricane levee as a weir. Nothing to download.
- **Lose little to a crash**: unsaved work is copied every few minutes and offered again at the next start.
- **Mesh the whole globe**: one mesh joined across 180&deg; and the North Pole, 4 km and up as usual, with finer nests on top.
- **See it on a sphere**, or on a map laid out in the mesh's own coordinate system.
- **Build a mesh**: shorelines, a domain you draw (boxes you can rotate, edges you can bow into arcs) and
  nested finer regions; distance, feature size, wavelength, slope and channel sizing; gradation and a
  Courant number limit; lines kept as mesh edges; boundary conditions made for you.
- **Mesh the floodplain**: up to an elevation, only where water can reach (a bathtub fill from the open water and seeds you add), or inside a boundary
  you have drawn; sizes grow from the shoreline, with their own largest size over land.
- **Put in weirs**: two faces of paired nodes with no element between them, however narrow the weir; crossings and sharp
  bends are found, with suggested repairs. Crests come from one number or from surveyed points (.xyz).
- **Even out the connections**: six neighbours at about 85% of the interior nodes (65% to 70% without it), by itself
  after generation or on any mesh you open.
- **Fix it with the automated walkthrough**: problem areas are visited worst first, each change is shown
  before and after, and changes that are clearly safe can be kept automatically (see below).
- **Mend narrow channels**: where a channel is one element wide, refine it so that it can carry flow, or delete it; or leave out
  water too narrow for an element from the start.
- **Work on large meshes**: an edit touches only its surroundings, so a mesh of millions of nodes stays quick to work on;
  4.6 million nodes are read, checked and ready to draw in about 12 seconds.
  From about 40,000 nodes a mesh is generated in tiles, several at a time.
  All your processor cores are used, or as many as you choose, and the mesh is the same whatever the number
  ([how the cores are used](docs/PARALLEL.md)).
- **Estimate it first**: how many nodes a design will have, in seconds, before building it.
- **Fix the obvious ones on the command line**: `oceanmeshstudio fix fort.14 better.14 --target 2 --dem dem.tif`, then open the mesh to see
  on the map what was done and what is left.
- **Build it again without the viewer**: `oceanmeshstudio build project.om2c` makes the same mesh as the viewer, for resolution studies and
  runs overnight. Change a setting for one run by the name of its nest: `--set harbor.h0=30` gives the nest called *harbor* a smallest
  element of 30 m.
- **See what the mesh keeps**: draw a transect to compare the elevation model with the mesh along it, with the flow area of both.
- **Know where it falls short**: every channel is compared with the elevation model, bank to bank, and those that lose too much of their
  flow are listed; and the few places that hold the time step down are shown, with what mending them gains.
- **Give a channel its flow back**: the depths around a flagged channel are fitted to the elevation model and the flow, with a node added only where
  none lies in the channel. Adjust the region and the depths, apply or skip, one channel at a time or all at once. It is done again whenever the mesh takes its depths.
- **Make a mesh allow a larger time step**: at each place that holds it down, nodes are moved apart no farther than it takes, then edges flipped,
  then a node removed; or the bed made a little shallower, if you ask for it. See and adjust it on the map first, with what it costs the channel's flow, one place at a time or all at once.
- **Find where the elevation model is wrong**: channels closed by a road, a bridge or a gap in the soundings are marked, and can be opened without
  changing the file.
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
and sets the rest aside for you to look at. It works on many areas at once, on all your processor cores: 311 areas
of a 111,000-node mesh in about 13 seconds on 2 cores.

![Reviewing one change: before and after, and how likely it needs a look](docs/walk_review.png)

![After Fix the obvious ones: 276 changes kept automatically, 24 set aside for review](docs/walk_auto.png)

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

The large picture and those of the walkthrough show OceanMesh2D's Example 3, the US East Coast and Gulf of Mexico (ECGC), set up from
**File ▾ Example region: ECGC** with its New York inset. The walkthrough's two pictures start from a mesh exactly as the iterations
leave it, with evening out and cleaning turned off, so that there is something to fix; the large picture shows the finished mesh of
111,000 nodes. On a 2-core machine the data and the domain take about 20 s, the size function about 15 s and the mesh about 35 s. The
pictures of the floodplain and the channels show the sample harbor, a made-up place.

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
