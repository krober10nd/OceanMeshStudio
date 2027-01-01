![OceanMeshStudio](docs/logo/oceanmeshstudio_logo_universal.png)

**Build, check and fix coastal ocean meshes in your web browser.** OceanMeshStudio repairs your shorelines, makes multiscale
triangular meshes from them with the OceanMesh2D sizing functions on all your processor cores, then walks you through every
problem area and fixes the obvious ones for you. It runs on your own computer and needs only Python, numpy and scipy.

![A finished mesh in the viewer: the US East Coast and Gulf of Mexico, 1 km to 50 km, with New York at 30 m](docs/hero.png)

*The US East Coast and Gulf of Mexico, from 50 km offshore to 30 m in New York: 129,000 nodes, generated and cleaned by the
software's automatic steps, in about a minute and a half on 2 processor cores.*

## Start with a shoreline you can mesh

A mesh is only as good as its shoreline. Give the smallest element size you want, and every shoreline, outline or line is
checked for it: lines that cross themselves or each other, gaps, spikes, rings left open, repeated parts, and islands too small or
too narrow to mesh. Each problem is marked on the map.

- **Fixed copy** repairs them in one press and keeps your original. Crossings between two lines, and islands too narrow, are left for you to decide.
- **Edit by hand**: move points one by one or as a group, add them, or cut out a section or an area.
- **Save** as a shapefile or GeoJSON, in the file's own coordinate system and with its attributes.

![New York's shoreline checked for 35 m elements: the list of problems on the left, and each one marked on the map](docs/shoreline_checked.png)

*New York's shoreline, 43,820 points, checked for 35 m elements: 6 places where a line crosses itself (red), 15 spikes (orange) and
79 islands too small to mesh (grey). The fixed copy has none of them.* ([How it works](docs/GUIDE.md#checking-vector-data))

## Build the mesh, on all your processor cores

Building goes step by step, and each step shows whether it is up to date:

1. **Domain**: draw it or read it from a file, with finer nests inside it, each with its own shoreline and elevation models.
2. **Element sizes**: from distance to shore, feature size, wavelength, slope and channels, with limits on growth and on the time step.
3. **Lines to keep**: shorelines, channels or any other line that must stay as element edges.
4. **Mesh**: generated, evened out and cleaned, ready for its depths and boundaries.

**Large meshes are made in tiles, several at a time.** The mesh is split into tiles with about the same number of nodes. Every
processor core works on a tile of its own, and the tiles are cut elsewhere every ten iterations, so that no seam is left. A mesh of 507,000 nodes
takes about 2 minutes on 4 cores, and it is the same mesh whatever the number of cores.

![New York Harbor and its rivers in a mesh of the US East Coast and Gulf of Mexico, one colour for each tile, with a close-up of the boundary between two tiles in the East River](docs/parallel_hero.png)

*Part of a mesh of 228,000 nodes, from 35 m in New York Harbor to 60 km in the open Atlantic. Each colour is one tile.*

**Built on SeismicMesh.** The tiles descend from [SeismicMesh](https://github.com/krober10nd/SeismicMesh), the parallel mesh generator for
seismology by Keith Roberts, Rafael dos Santos Gioria and William Pringle
([Journal of Open Source Software, 2021](https://doi.org/10.21105/joss.02687)). It splits the domain into strips that exchange points after every
iteration. OceanMeshStudio takes that idea to coastal meshes, where most of the nodes crowd into a few harbors: it cuts in both
directions, by number of nodes, and exchanges points every ten iterations. ([How the cores are used](docs/PARALLEL.md))

## How a mesh is made

![A small bay in four stages: nodes along the shore and a line, the first row of points, three rows, and the finished mesh](docs/meshing_rows.png)

Earlier versions scattered points at random and let spring forces arrange them, as DistMesh and OceanMesh2D do. That gives the right sizes, but only
about 70% of the nodes get the six neighbours that equilateral triangles need, and forces cannot mend the rest. Now the points are laid in the right pattern first:

1. **Nodes along the shoreline** and the lines to keep, spaced by the size function.
2. **Rows of points** that advance from the shoreline and from both sides of every line (an *advancing front*). Each point goes where it makes the best triangle of the
   size asked for there. The signed distance to the shoreline keeps points in the water and off the shore.
3. **Forces**, as before but briefly, close the seams where rows from different shores meet.
4. **Evening out**: a node more or less, or a few edges flipped, wherever that makes the surroundings better.
5. **Worst elements first**: areas with small angles are improved, and what is left is listed with its place on the map.

It works with the same shorelines, nests and sizes as before, on one core or many with the same result, and keeps every constraint edge, 105,000 of them in our largest
test. On real coasts from the Mid-Atlantic to the whole globe it left a third or fewer of the small angles that the earlier method did, in less time. ([The method in full, with measurements](docs/MESHING.md))

## What's new

- **2.0**: more regular meshes from points laid in rows along the shoreline, constraint lines that share nodes where they meet, match a mesh to the flow its channels should carry, mend the places that hold the time step down, and fix the
  obvious problems from the command line before opening the viewer. For SCHISM, refine a mesh where it is too coarse for the time step. Runs with the packages of Debian and Ubuntu, without pip. Quit from the File menu, which offers to save first.
- **1.8**: floodplains, levee crests from surveyed points, checks of channels and time step with a report, transects, a sample
  harbor, projects built from the command line, and large meshes in less than half the time.
- **1.7**: the whole globe in one mesh, the view on a sphere, smooth joins between nests, and more even elements by default.

Every version in full: [release notes](https://github.com/krober10nd/OceanMeshStudio/releases).

## A closer look

**Floodplains.** Give an elevation, and only the ground below it that water can reach is meshed; or use a boundary you have drawn.
Elements grow away from the shoreline and are not refined along the floodplain's edge.

![The sample harbor's mesh: over the land up to 5 m, with the shoreline kept as element edges and a hurricane levee as a weir](docs/floodplain.png)

*The sample harbor, meshed up to 5 m. Red: the shoreline, kept as element edges. Purple: a hurricane levee, a weir with paired nodes.*

**Channel conveyance.** A mesh can pass every check of its elements and still choke a channel. Cross-sections are placed by
themselves and compared with the elevation model.

![The channels of the sample harbor checked: 24 cross-sections, 5 of them losing more than a fifth of their conveyance, and one place where the elevation model seems wrong](docs/channels_checked.png)

*The creek in the east is too narrow for 50 m elements and loses up to half of its conveyance.*

**Giving a channel its flow back.** The depths around a flagged channel are fitted to the elevation model and the flow. You see and
adjust the result before anything changes. ([How it works](docs/GUIDE.md#matching-the-mesh-to-its-channels))

![The mouth of the creek opened: its region, how much deeper each part would get, the bed along the channel, and a cross-section before and after](docs/channel_view.png)

*The mouth of the creek. The question mark is where the elevation model itself seems to close the channel; you decide whether to open it.*

**The whole globe, on a sphere.** One mesh with no seam at 180&deg; or the North Pole, and finer nests wherever you need detail.

![One mesh, four views: the world ocean on the sphere, the north-west Atlantic, Long Island and New Jersey, and New York Harbor](docs/sphere_view.png)

*136,000 nodes, from 330 km in the open ocean to 100 m in New York Harbor. Mean element quality 0.988 (1 is equilateral), with
nothing edited by hand.*

**Nests that join smoothly.** One number for each nest says how fast elements may grow away from it. Below, only that number differs.

![The same domain and nest meshed with growth rates of 5, 12 and 35 percent away from the nest](docs/nest_smoothness.png)

## What it does

- **Check your data**: shorelines and outlines checked for meshing (crossings, gaps, spikes, specks), fixed
  copies, editing points one by one or as a group, and saving as shapefile or GeoJSON.
- **Build a mesh**: shorelines, a domain you draw (boxes you can rotate, edges you can bow into arcs) and
  nested finer regions; distance, feature size, wavelength, slope and channel sizing; gradation and a
  Courant number limit; lines kept as mesh edges; boundary conditions made for you.
- **Try it in a minute**: a small made-up harbor comes with it, with a tour from the data to a mesh that runs over the land to
  5 m wherever water can reach, keeps the shoreline as element edges and has a hurricane levee as a weir. Nothing to download.
- **Lose little to a crash**: unsaved work is copied every few minutes and offered again at the next start.
- **Mesh the whole globe**: one mesh joined across 180&deg; and the North Pole, 4 km and up as usual, with finer nests on top.
- **See it on a sphere**, or on a map laid out in the mesh's own coordinate system.
- **Mesh the floodplain**: up to an elevation, only where water can reach (a bathtub fill from the open water and seeds you add), or inside a boundary
  you have drawn; sizes grow from the shoreline, with their own largest size over land.
- **Put in weirs**: two faces of paired nodes with no element between them, however narrow the weir; crossings and sharp
  bends are found, with suggested repairs. Crests come from one number or from surveyed points (.xyz).
- **Regular elements**: points are laid in rows from the shoreline and the lines you give, and the connections are evened out. 87% to 97% of the interior nodes get six
  neighbours in our tests ([how a mesh is made](docs/MESHING.md)). Evening out also works on any mesh you open.
- **Fix it with the automated walkthrough**: problem areas are visited worst first, each change is shown
  before and after, and changes that are clearly safe can be kept automatically (see below).
- **Mend narrow channels**: where a channel is one element wide, refine it so that it can carry flow, or delete it; or leave out
  water too narrow for an element from the start.
- **Work on large meshes**: an edit touches only its surroundings, so a mesh of millions of nodes stays quick to work on;
  4.6 million nodes are read, checked and ready to draw in about 12 seconds.
  From about 40,000 nodes a mesh is generated in tiles, several at a time.
  All your processor cores are used, or as many as you choose, and the mesh is the same whatever the number
  ([how the cores are used](docs/PARALLEL.md)).
- **Watch it form**: the rows of points and triangles on the map while the mesh is generated, at next to no cost even for large meshes.
- **Know how far it is**: the steps of a run with the time each takes, the quality as it rises, and about how long is left, in a box you can dock or put anywhere.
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
- **Refine for SCHISM's time step**: SCHISM (Semi-implicit Cross-scale Hydroscience Integrated System Model), and other models that follow the water back along its
  path, need elements that are not too large for their time step. Say so, and those that are get refined, round by round, until they are fine enough.
- **Find where the elevation model is wrong**: channels closed by a road, a bridge or a gap in the soundings are marked, and can be opened without
  changing the file.
- **Hand it over with a report**: one page with the numbers, pictures, checks, settings and data sources.
- **Make pictures for a report**: the map at up to four times the size of the screen, with title, colour bar and scale bar.
- **Get in and out quickly**: drop files onto the map, reopen recent projects, and save views to return to.
- **Finish it**: interpolate topography and bathymetry from a stack of elevation models (coarsest to
  finest, the finest winning, nothing mosaicked), set or delete boundaries by clicking, remesh or extract regions,
  nest finished meshes into a parent with blend zones you see and drag on the map, project to any
  coordinate system, and save as ADCIRC (Advanced Circulation model) `fort.14`, SCHISM `hgrid.gr3`,
  WAVEWATCH III `.msh` or SMS (Surface-water Modeling System) `.2dm`.
- **Inspect it**: hover to read the value of whatever the mesh is coloured by (press X), at nodes and elements.
- **Choose its look**: glass or solid boxes over the map, and motion on or off (**Settings and help ▾ Look and motion**).
- **Set up the run**: ADCIRC nodal attributes (fort.13) from defaults, polygons, rasters or land cover
  (Manning's n, canopy, directional wind roughness; NLCD, C-CAP, ESA WorldCover or your own table, shown
  and editable), and run control (fort.15) with tides from TPXO and hurricane winds (a parametric vortex
  from a best track, or Oceanweather wind files). River discharge, constant or as a time series, is shared over each river's
  nodes and written to fort.20.

## The automated walkthrough

Press **N** to go to the worst problem area and **R** to improve it. Each change is shown before and after
with an estimate of how likely it needs your review (lower when it is in the interior and every measure got
better). **Fix the obvious ones** runs through every area, keeps the changes under the level you choose
and sets the rest aside for you to look at. It works on many areas at once, on all your processor cores: all 45 areas
of a 130,000-node mesh in about 4 seconds on 2 cores.

![Reviewing one change: before and after, and how likely it needs a look](docs/walk_review.png)

![After Fix the obvious ones: 35 changes kept automatically, 3 set aside for review](docs/walk_auto.png)

## Dependencies

| Needed | For |
|---|---|
| Python 3.9 or newer | everything |
| numpy 1.23 or newer, scipy 1.10 or newer | everything (from `apt`, or installed for you by `pip`) |
| A current web browser with WebGL2 (Chrome, Edge, Firefox or Safari) | the viewer |
| *Optional:* rasterio | GeoTIFF compressions the built-in reader does not handle (JPEG, ZSTD) |
| *Optional:* pyproj | coordinate systems beyond the built-in ones (UTM, Albers, polar stereographic, Mercator, Lambert, CPP...) |
| *Optional:* pytest | running the tests |
| *Optional:* internet access | basemap tiles only; everything else works offline |

No GDAL, CGAL, MATLAB or compiler is needed. netCDF-4 grids such as SRTM15+ and GEBCO are read with numpy alone.

## Install and run

**Debian and Ubuntu** (Debian 12, Ubuntu 24.04 or newer), with the system's own packages and no pip:

```
sudo apt install git python3-numpy python3-scipy
git clone https://github.com/krober10nd/OceanMeshStudio
cd OceanMeshStudio
python3 -m oceanmeshstudio
```

Run it from that folder; wherever these pages say `oceanmeshstudio`, type `python3 -m oceanmeshstudio`. `git pull` updates it. The
optional packages are `python3-pyproj` and `python3-rasterio`.

**Windows and macOS**, or any system with Python and pip:

```
pip install https://github.com/krober10nd/OceanMeshStudio/releases/download/v2.0.0/oceanmeshstudio-2.0.0-py3-none-any.whl
oceanmeshstudio
```

What is not released yet: `pip install https://github.com/krober10nd/OceanMeshStudio/archive/refs/heads/main.zip`, or `pip install .` in a
copy of this repository.

`oceanmeshstudio app` starts it as an app does: started again it shows the viewer that is running, and it ends by itself ten minutes after
you close its last page. A Windows app that needs no Python is made with each release ([how](packaging/README.md)); it is not in the Microsoft Store yet.

Nothing about you is collected ([privacy](docs/PRIVACY.md)).

Your browser opens the viewer. Press **Try the sample harbor** for a short tour, open a mesh from **File**, or start one with
**Add data** or **Settings and help ▾ US East and Gulf coasts (ECGC)**. Press **?** for the keyboard shortcuts. To start with a mesh:
`oceanmeshstudio gui fort.14`.

## The example in these pictures

The large picture and those of the walkthrough show OceanMesh2D's Example 3, the US East Coast and Gulf of Mexico (ECGC), set up from
**Settings and help ▾ US East and Gulf coasts (ECGC)** with its New York inset. The walkthrough's two pictures start from a mesh exactly as the iterations
leave it, with evening out and cleaning turned off, so that there is something to fix; the large picture shows the finished mesh of
129,000 nodes. On a 2-core machine the data and the domain take about 28 s, the size function about 19 s and the mesh about 35 s. The
pictures of the floodplain and the channels show the sample harbor, a made-up place.

The shoreline picture and the one of the tiles show New York from the shorelines of New York City, New York State and NOAA (National Oceanic and
Atmospheric Administration), as they come with the [scaling test](docs/PARALLEL.md#scaling-test).

Shorelines: GSHHS (Global Self-consistent, Hierarchical, High-resolution Geography; Wessel and Smith 1996), full resolution.
Depths: ETOPO2 (2-minute global relief, NOAA National Centers for Environmental Information). The scripts that make the pictures are
in `docs/tools/` (`feature_pictures.py`, `front_page.js` and `parallel_pictures.py`).

## Coming next

Internal tide friction and sponge layers calculated from data, NOAA station lists in fort.15, SCHISM
vertical grids and boundary forcing files.

## Learn more

- The [full guide](docs/GUIDE.md) covers every feature, the command line ([a first run from start to finish](docs/GUIDE.md#a-first-run-from-start-to-finish)) and the Python interface.
- [How OceanMeshStudio makes a mesh](docs/MESHING.md): rows of points, forces, the signed distance, and the way from data to model files.
- [Parallel processing in OceanMeshStudio](docs/PARALLEL.md): threads, worker processes, tiles, performance, and how to add
  parallel code.

## Test

```
pip install ".[test]"
python -m pytest -q
```

## Licence

GPL-3.0-or-later. Keith Roberts.
