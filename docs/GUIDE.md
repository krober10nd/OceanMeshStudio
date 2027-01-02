![OceanMeshStudio](logo/oceanmeshstudio_logo_universal.png)

# OceanMeshStudio: the full guide

**OceanMeshStudio** &middot; Keith Roberts

Coastal ocean mesh generation and mesh improvement in one browser viewer, using numpy and scipy only. The
pictures in this guide follow one example from start to finish: OceanMesh2D's Example 3, the US East Coast
and Gulf of Mexico (ECGC), with a New York inset (section 2, *Global elevation models and the ECGC example*).

**New in this version:** [points laid in rows from the shoreline](MESHING.md), [any mesh on the sphere](#the-sphere-3d), [meshes of the whole globe](#meshes-of-the-whole-globe) in one
piece, [domains anywhere](#large-domains-across-180-degrees-or-round-a-pole), [nests that join as smoothly as you
choose](#stage-1-build-a-mesh) (*Between nests*), [six neighbours at nearly every node](#evening-out-the-connections), [a map in the coordinate system of the mesh](#the-maps-projection), and [channels that carry too little given their flow
back](#matching-the-mesh-to-its-channels).

![One mesh, four views: the world ocean on the sphere, the north-west Atlantic, Long Island and New Jersey, and New York Harbor](sphere_view.png)

![The same mesh on a Robinson map, over the Pacific across 180 degrees, and over the Arctic](global_mesh.png)

![The same domain and nest meshed with growth rates of 5, 12 and 35 percent away from the nest](nest_smoothness.png)

1. **Build a mesh** as OceanMesh2D and oceanmesh do: shorelines (vector files or an elevation contour),
   floodplains, nested regions with their own resolution (multiscale), every sizing function from both
   packages, gradation and Courant number limits, and generation by rows of points and forces ([how a mesh is made](MESHING.md)) with fixed points, constraint
   lines and weirs. Boundary conditions follow automatically.
2. **Improve a mesh**: check it for the usual problems and fix them with operators run one at a time or as a
   hill-climbing sequence; move nodes, flip edges, delete and create elements by hand; interpolate
   topobathymetry; remake boundaries; remesh, extract or merge regions; limit the Courant number; renumber.

Everything is done in the viewer, which handles meshes of several million nodes, with basemaps, a layer list,
issue markers and a floating quality panel showing what each edit changed. The same functions are available
from Python and the command line.

* **Dependencies:** Python 3.9 or later, **numpy** (1.23 or later) and **scipy** (1.10 or later). No CGAL, GDAL,
  MATLAB or compiler. The page is one self-contained file using WebGL2 (current Chrome, Edge, Firefox and
  Safari). Optional: **rasterio**, used automatically for GeoTIFF compressions the built-in reader does not
  handle (JPEG, ZSTD); **imagecodecs**, used automatically to decode LZW-compressed GeoTIFFs faster; **pytest** for
  the tests; internet access for basemap tiles only.
* **Platforms:** Windows and macOS (and Linux).
* **Mesh formats:** ADCIRC (Advanced Circulation model) `fort.14` / `.grd` / `.gr3` with open, land, island and
  weir boundaries, SMS (Surface-water Modeling System) `.2dm`, SCHISM (Semi-implicit Cross-scale Hydroscience
  Integrated System Model) `hgrid.gr3` with land (0) and island (1) boundaries and `hgrid.ll` beside it for a
  projected mesh, and WAVEWATCH III (WW3) unstructured grids in Gmsh `.msh` (longitude/latitude, open
  boundary nodes as points), read and written. ADCIRC fort.13 nodal attributes and fort.15 run control are
  written too (sections below).
* **Licence:** GNU General Public License, version 3 or later (as OceanMesh2D and oceanmesh).

![The finished ECGC mesh by its depths: 1 km to 50 km, with the New York inset at 30 m](hero.png)

---

## 1. Install and start

On Debian 12, Ubuntu 24.04 or newer, the system's own packages are enough. Nothing is installed with pip, and there is nothing to build:

```
sudo apt install git python3-numpy python3-scipy
git clone https://github.com/krober10nd/OceanMeshStudio
cd OceanMeshStudio
python3 -m oceanmeshstudio       # wherever this guide says "oceanmeshstudio", type this, in this folder
```

(Optional there: `sudo apt install python3-pyproj python3-rasterio`.) On Windows, macOS and elsewhere, with pip:

```
cd OceanMeshStudio
python -m pip install .          # adds the "oceanmeshstudio" command; installs numpy and scipy if missing
oceanmeshstudio                  # start empty: build a mesh, or open one from the page
oceanmeshstudio gui fort.14 --dt 2 --layer shoreline.shp --layer dem.tif
```

Or run it in place: `python -m oceanmeshstudio ...` from this folder. On Windows double-click
`start_viewer_windows.bat`; on macOS double-click `start_viewer_mac.command` (the first time, right-click it and
choose Open). The page opens at `http://127.0.0.1:8765/` and only your own computer can reach it. Files are
chosen with the page's file browser (**File &#9662; Open mesh&hellip;**, **Add data&hellip;**, **Save as&hellip;**).

The import name is `oceanmeshstudio`, so it installs alongside the CGAL-based `oceanmesh` package.

### Try it: the sample harbor

**Try the sample harbor** in the start dialog (later: *Settings and help &#9662; Sample harbor*) opens a small harbor with everything a mesh needs and starts
a tour of nine steps, from the data to a finished mesh of about 10,900 nodes. Each step takes a second or a few. Nothing is downloaded.

![The sample harbor at the first step of the tour](sample_start.png)

![The finished mesh: over the land up to 5 m, finest at the shoreline (red), which is kept as element edges, and a levee (pink) as a weir](sample_mesh.png)

* **Over the land, with the shoreline kept.** The mesh goes up to 5 m (*over land* on each nest's card), as a mesh for storm surge does, wherever water can get to: a hollow in the hills north-east of the harbor is just as low, but nothing
  leads there, so it stays out. Sizes grow away from the shoreline to at most 150 m over land; the edge of the mesh up there is not refined. And the shoreline is a *constraint*: all of its pieces are element edges, so
  no element is half beach and half water. Any contour works the same way: change the 5 on both cards and build again.
* **A levee, as on the Gulf coast.** Between the harbor and the river lies low ground, about 1 m high, behind a hurricane levee. The levee is a *weir* (pink): pairs of nodes on its two faces, 25 m
  apart, with a crest at 4.5 m, about 2 m above the ground it stands on. Its two ends run up to ground as high as the crest, so water reaches the low ground only over the top. That is worth checking on
  any levee: an end that stops short on low ground lets water round it. The crest is on the levee's row under *Inputs*; section 4 says how weirs work.
* **The harbor is made up.** Its coast is drawn from a few curves and its elevations are worked out from the distance to the coast, so the two
  agree. It lies in the open Atlantic at 35&deg;N 60&deg;W, where there is no harbor, and the basemap is switched off for it. Do not use its depths for anything.
* **The tour** says what a step does and why, puts an orange ring round the button it is about and can press it for you. Press the button yourself
  and the tour goes on just the same. The viewer stays free to use; &#10005; ends the tour and leaves everything built.
* **Something to fix.** *Even out the connections* and *clean afterwards* are switched off for the sample, so that the last step, the issue walkthrough, has
  problems to work on (40 of them; 14 are fixed and 26, at the edges and on kept lines, are left for you to look at). They come back on when you start over.
* **The files** are in `OceanMeshStudio sample` in your home folder: `harbor_shoreline.geojson` (land polygons), `harbor_waterline.geojson` (the same shoreline as lines, for the
  constraint), `harbor_levee.geojson` (the crest line of the levee), `harbor_elevation.tif` (25 m cells) and the meshes you make. A file you changed is never replaced: the sample then goes to `OceanMeshStudio sample 2`.

`oceanmeshstudio sample [folder]` writes the four files and a project, `harbor.om2c`, to open in the viewer or to [build on the command line](#a-first-run-from-start-to-finish). In Python, `sample.nests(sample.write())` gives the two nests, ready for `Domain`.

## 2. The viewer

The **version and the commit** the copy was made from are shown in small text under the name in the title bar
(*2.0.0 &middot; 94bbc80*; *modified* when a git checkout has uncommitted edits); `oceanmeshstudio --version` prints
the same. The commit comes from git in a checkout, or is written into the package by `git archive` and GitHub's zip
downloads; otherwise it reads *commit unknown*. The browser tab and bookmarks show the OceanMeshStudio icon.

**Look and motion** (*Settings and help &#9662; Look and motion&hellip;*). The boxes over the map are glass: what lies behind them shows
through, blurred, and their text is dark enough to read over anything. Windows grow from the button that opened them,
menus unfold, and buttons give when pressed; the map itself never gets added motion, and a click counts at once, also
while a window is still fading. Choose **Solid** for the same boxes without the glass, and turn **motion** on or off;
by default it follows the computer's own setting for less motion. The computer's settings for less transparency or
more contrast give solid boxes too, and so does a browser that draws the map without a graphics processor, where the
blur costs time. A choice of your own always wins and is kept in the browser. The map's colours, the legends and the
charts are the same in every choice.

**Clicking an element** opens the element box at the top right (below the issue-marker list when it is shown):
nodes, quality, angles, size, valence, depths and issues. Its &#8211; button folds it to its title; &#10005; or Esc
closes it and clears the highlight.

A **task bar** (stages; then undo, redo, save, save as, fit and measure, which stay visible however narrow the window; then **File** (open and save projects and meshes, export, quit), **Settings and help** (autosave, processor cores, look, examples, shortcuts, debug report), add data), the **layer list** on the left, the map,
and the **tools of the current stage** on the right in sections that open one at a time. **Drag the border of
either side panel to resize it** (double-click the border to reset; widths are remembered). The **floating
quality panel** (drag it, minimise it) shows nodes, elements, OceanMesh2D's quality summary (mean, mean minus
three standard deviations, minimum), the share of elements under 0.3, the smallest angle, the largest interior
valence, invalid elements, warnings and the Courant number, each with the change made by the last edit and
since the start.

**Clicking a layer's name** brings its settings into view in the right-hand panel, highlighted for a moment (a
shoreline's row under Inputs, a nest outline's card, an attractor's row, the constraints, the size function, the
boundaries; the stage changes if needed). Untick *show settings on click* at the top of the layer list to stop it.
**Removing a layer** (&#10005; on its row) removes it and everything about it: it is taken out of every nest (a nest
whose outline it was is removed with it), the elevation model stack, constraint ticks, checks and edits, and project
files saved afterwards. When something uses the layer, you are asked first, with its uses listed (for example "nest 1
(shoreline); the elevation model stack"); a layer nothing uses goes at once. The steps it fed show a red cross. The
mesh's branch in the layer list keeps only its name, marked *(removed)*, so the history stays true. Layers made from
it (a smoothed copy, contours, the meshing boundary) are kept. A fast copy of a raster stays in the cache folder and
is used again if the same file is added later.
**Latitude and longitude lines** (Imagery group; **G**) are drawn faintly with labels on the left and bottom edges.
The spacing is *automatic* (about 90 pixels apart, every 30&deg; down to every second) or one you choose, from 30&deg;
to 1&Prime;; when a chosen spacing is too dense for the zoom, a round multiple of it is drawn until you zoom in.

<a id="the-progress-box"></a>**The progress box.** Every long action (adding a large file, building the domain or the size function, generation, improvement, bathymetry, contours, a fast copy) shows how far it is:

![The progress box below the map in the middle of a run: a bar divided into the steps, the time each step took or will take, the numbers so far, and the quality after every iteration](progress_box.png)

- **The bar** has one part for each step of a generation, as wide as the step is long: green is done, blue is under way. What an action of unknown length has done is not guessed; its bar moves back and forth.
- **The steps** have a tick and the time they took, or about how long they will take. That comes from earlier runs on this computer, so the first run is the least certain. For other actions the stages they have been through are listed.
- **The numbers**: time so far and about how long is left, points or nodes, elements, mean quality, cores used, and for longer runs about when it will be ready.
- **The curve** is the quality after every iteration, the number that *stop at mean &minus; 3&sigma; of* is about. The dashed line is that number: the iterations end when the curve reaches it, or no longer rises.
- **Move it** by its title. Let go **above the side panel** or **below the map**, where a frame shows while you drag, and it is docked there: the panel or the map makes room, so it covers nothing. Anywhere else it **floats**. The square button offers the
  same three places without dragging, and a double-click on the title puts it back above the side panel. The small triangle folds the details away. All of this is remembered in your browser.
- **Stop now** (and **Esc**) ends an action at its next step and changes nothing: results are only put in place when an action finishes (a raster stopped while it is added is not added).

At the end it turns green and says what each step took. It goes by itself after a while, but not while the pointer is on it.

**When something goes wrong: a debug report.** Every action is recorded as it happens (its settings in short, how
long it took, how it ended), with every error and its details and the page's own errors, in a session log in the
cache folder (`~/.cache/oceanmeshstudio/logs`, the last 20 sessions; the terminal prints its path at start). Every
error message has a **Save a debug report&hellip;** button (also under **Settings and help** and in **Messages**): it asks what you
were doing and saves one zip with that note, the system (versions, cores, optional packages), the last actions and
errors in full, a summary of the mesh, layers (names and files), nests and constraint sets, and the log. It holds
no data files and no mesh; it is a plain zip, so you can read it before sending it with your question. If the
viewer itself will not start, `oceanmeshstudio report` packs the recent session logs the same way.

The **layer list** is grouped by what each layer is for, and each group folds away and shows or hides all of its
layers with one tick (a group with nothing in it is unticked: on an empty viewer nothing is ticked, the mesh and
issue-marker rows cannot be ticked until there is a mesh, and a row ticks itself when its first content arrives): **Mesh** (issue markers, the mesh, *Made from*, and its open, mainland, island and weir
boundaries), **Mesh inputs** (what the next build uses, in four sections: *Domain* — shorelines and nest outlines;
*Elevation* — the elevation models the nests read; *Refinement* — attractors and channels; *Kept as mesh edges* —
constraints and weirs), **By mesh** (described below),
**Other data** (layers set to *not used* or *contours (display)*) and **Imagery** (the basemap). Under each layer's
name is a picker for its role, so a layer moves to its section as soon as its use changes (an elevation model's
picker chooses all nests or none; each nest's card can choose nest by nest); Build › 1 Inputs lists the layers under the same headings.
The small picture in each row says what kind of data it is, in the colours it has on the map: a **line** for shorelines, outlines and other lines (it follows the colour and width you give them), **dots** for points, **coloured cells** for a grid
(an elevation model in its blues, greens and browns; the size function in the colours of its sizes; the meshing region in one colour for each nest), and **triangles** for the mesh, in the colour map it is drawn with, or white when only its edges show.

**By mesh** keeps the inputs a flat list and groups what was made from them by mesh, each layer listed once. The
mesh in view has a branch that lists, in the order they were made, its meshing boundary and region, its size
function and its constraint sets (each with its tick and settings), then the generation with its settings, then
every later step (bathymetry and the elevation models it came from, boundaries, improvements, hand edits counted
together, renumbering). Each step names the inputs it used ("from domain, coarse"). Built layers that no mesh has
used yet are the **Current build**; when a mesh is generated from them they move into its branch, and a step
replaced by a newer build stays in the older branch as a faded line. A mesh replaced by a new one (generated again,
or another file opened) is kept as a folded **Earlier mesh** with its history. Clicking an input's name highlights
every step that used it, in every branch, and opens those branches; clicking it again clears the highlight. Project
files keep the branches.

A generated mesh remembers what it was **made from**: the layers with their roles and settings (attractor min, max
and rate, weir crest and width), the nests and the nest options. The *Made from* row under the mesh lists them with
a tick, or a warning when a layer's role or settings, or the nests, changed since (the layer's row shows the same mark,
&#9638;, next to its name); ticking it shows only those layers on the map, and **Put these inputs back** gives the
layers and nests the roles and settings they had, ready to build again. The record is kept in the project file.

**Projects.** *File &#9662; Save project* writes an OceanMeshStudio project file (.om2c, JSON) to come back to the work
later: the data layers with their roles and display settings (each file by its full path and by its path relative
to the project, so a project folder can be moved or copied to another computer together with its data; lines drawn
on the map are kept in the project file itself), the nests and every size, generation, boundary and display
setting, the view, and the mesh, written next to the project as *name*_mesh.14 with its depths and boundary
strings, and its nodal attributes as *name*_mesh.13 (with each attribute's units and any default you set). *Open project* restores all of it, rebuilds the domain and size function if they had been built, and
lists any file it cannot find. Ctrl+Alt+S saves the project again.

**Autosave, and restoring unsaved work.** While there is work that is not saved, a copy of it is kept every 3 minutes (*Settings and help &rsaquo; Autosave*: every 1, 3,
5 or 10 minutes, or off; the menu shows the time of the last one). If the viewer ends without the work being saved (the terminal closed, the computer
restarted, the program crashed), the next start shows what was kept and when, with **Restore**, **Discard** and **Not now**. *File &rsaquo; Restore unsaved
work&hellip;* shows it again.
- **What is kept:** the mesh with its depths, attributes, boundaries, weirs, constraint edges and discharge, every number exactly; the nests, sizes and other settings; lines drawn
  on the map and edits of shorelines that were not saved. Data files stay where they are and are found again by their path.
- **What counts as unsaved:** nests, drawn or edited lines, constraint sets, nodal attributes, discharge, or a mesh, that differ from what you last opened or saved. Looking
  at a mesh, adding a data layer or changing colours is not work, nor is the sample harbor until you add something to it. Saving the mesh saves only the mesh: for the nests, save the project.
- **When it goes away:** when everything is saved, or when you start over or open something else. The five newest copies of ended viewers are kept.
- **It does not get in the way.** It waits while something runs, and a mesh of 5 million nodes is held for less than a tenth of a second (then written while you work, about 250 MB).
  If the disk is full you are told once, and the copy before stays whole.
- **After Restore** nothing of yours has been written over. *Save project* writes to the project's own file again, if it had one.
- **If the viewer will not start:** `oceanmeshstudio recover` lists the copies, and `oceanmeshstudio recover 1 mesh.14` writes the mesh of the newest to a file.

It is no replacement for saving: the copies are in the cache folder (`~/.cache/oceanmeshstudio/recovery`), not beside your work, and hold at most the last few minutes.
Reloading the page while the viewer runs is another matter: the mesh and layers are still there, with the settings of the last build.

**Running generation.** Before you press *Generate mesh*, step 5 shows the expected number of nodes and the time it can take
at most on this computer. The time comes from the last runs here (kept in the cache folder), or from a trial of about a
second until there has been one; it is usually shorter, because generation ends when the quality target is reached. While it
runs, [the progress box](#the-progress-box) shows its steps, in both stages and however far the panel is scrolled. It has two buttons:
- **Stop after this iteration** (*after the points* while the rows are laid, *Finish early* later on) finishes what is in hand and keeps the mesh: the points so far are triangulated,
  constraint and weir edges put in place and loose elements trimmed. It is not cleaned (*Automatic improvement* does the
  same later). During cleaning it ends after the change in hand and keeps what has been improved.
- **Stop now** ends as soon as it can and changes nothing: the earlier mesh stays. Esc asks first. The one step that
  cannot be interrupted is a triangulation of every point (a few seconds for a million nodes); the box then says what
  it is waiting for.

Warnings and errors stay in view under the button and are counted in the closing message; everything else is under
*Details*.

**Name and saving.** Give the mesh a name in step 5 (the project's name unless you type one). The finished mesh is saved
by itself as *name*.14 in the project's folder, or the folder last used; *change folder* picks another. A file that is there
already is never replaced: *name*_2 is used. The name is also the layer's name, the first line of the file, and the start
of the constraint and project files' names. fort.13, fort.15 and fort.20 keep the names ADCIRC looks for and are offered in the same
folder. If the disk is full or the folder cannot be written, the mesh stays open and a warning says that it is not saved.

**Quitting.** *File &#9662; Quit* ends the program itself, not only the page. Closing the browser window leaves it running, so that you can come back to it at the same address.
- With unsaved work it says what is not saved and offers **Save and quit**, **Quit without saving** and **Cancel**. *Save and quit* saves to the file you used before, or asks for one, and ends only once the file is written.
- While a mesh is being made it asks whether to stop that.
- *Quit without saving* also removes the autosave copy, so the next start does not offer it.

#### As an app
The Windows app, and `oceanmeshstudio app`, have no window of their own to stop them from:
- Started again, they show the viewer that is running, and open the file you gave, rather than starting a second one.
- They end by themselves ten minutes after the last page is closed. Not while a mesh is being made, and not with unsaved work when autosave is off. Unsaved work is copied once more first, and offered at the next start.
- On Windows, `.14`, `.grd`, `.gr3`, `.2dm` and `.om2c` files offer OceanMeshStudio under *Open with*.
- What the program would print goes to `app.log`, beside the session logs.

With `oceanmeshstudio gui`, Ctrl+C in the window the viewer was started from still ends it at once; unsaved work is then offered at the next start.

**Clearing.** *File &#9662; Clear the mesh* removes the mesh and its boundary layers but keeps the data layers,
nests and size function, and the view fits what is left; *File &#9662; New project* also removes every layer and everything
built, and the view goes back to the whole world. Both ask first when the mesh has unsaved changes; files on disk
are never touched.

**Saving domains.** *File &#9662; Domains* (or *Save domains* under Nests) writes the nests' outlines as polygons
(with name, order and h0; a nest using the data's extent gets its box) to an ESRI shapefile (.shp with .shx, .dbf
and .prj) or GeoJSON, in longitude/latitude (WGS84), and, once the domain is built, the boundary used for meshing,
after clipping, filtering and smoothing, as lines to *name*_boundary. The outlines can be added again as outline
layers, or used in other software.

**Dropping files.** Drop files anywhere on the window: data is added, a mesh or a project is opened. Several data files can be dropped together, and a shapefile's parts
make one layer. A browser does not tell a page where a dropped file is, so the viewer looks for it by name, size and date where you chose files last, and below Downloads, Desktop and Documents. What it finds is used where it is.
Only a file it does not find is copied, to `OceanMeshStudio files` in your home folder, and a message says so. For a large elevation model on another disk *Add data&hellip;* is the better way: nothing is copied.

**Recent files.** The projects and meshes you opened or saved last are listed in the start dialog and under *File*, for as long as they are where they were.

**Saved views** (the star in the task bar): type a name to keep the place, zoom and map projection; click a name to come back to it. The same name again replaces the view. They are kept when you save the project.

**The map as a picture.** *File &rsaquo; Map as a picture&hellip;* saves what the map shows, with its layers, markers, transect line and labels, as a PNG file: as large as on the screen or two to four times larger, drawn anew at that size, so lines
and text stay sharp. A title, the colour bar, the scale bar and the basemap's credits can be put on it or left off. *Copy* puts it on the clipboard. The panels over the map are not in it. Basemap tiles are the ones on the screen, enlarged.

**Measure** (in the task bar, or M) draws a line of points on the map, snapping to nodes (Alt places freely), and
shows each segment's length and the total: great-circle distances for geographic meshes, as the mesh statistics
measure edges. Zoomed in, **each edge shows its length** along it; the **Lengths** button in the task bar (or E)
turns them on and off, and they fade in as you zoom in, faint where they first appear and clear once the edges are
long on screen. The hover read-out gives an element's three edge lengths and its equal-area size.

**Transect** (in the task bar, or **T**) shows what lies along a line. Click its points and double-click to end it; a plot opens along the bottom of the map.

![A transect across the inlet of the sample harbor: ground, beach and dredged channel](transect.png)

- **Top:** the elevation model (brown) and the mesh (blue, a dot at every element edge the line crosses, straight between them: what a model on this mesh sees). Red is
  water the mesh leaves out, because it is shallower there than the elevation model.
- **A weir or levee** the line crosses stands in the plot (pink) from the ground to its crest, since the mesh has no elements there. Set the water level to a surge height to see whether it goes over.
- **Bottom:** the size of each element crossed, and the size function when one is built.
- **Flow area:** what lies below the water level (0 m unless you type another) for the mesh and the elevation model, over the part both cover, with the difference; and the deepest point of each. Look at both numbers and at the shape:
  a mesh can keep the area of a channel and still lose its depth. The model's water where there is no mesh is given apart.
- **Pointing at the plot** gives the values there and marks the place on the map; A and B are the ends of the line. **New line** draws another, Esc closes it. The plot follows every edit of the mesh.
- Without depths the mesh is drawn with those its nodes would take from the elevation models, so a design can be judged before *Interpolate*. Before there is a mesh it shows the elevation model alone.
- **Save table&hellip;** writes a comma-separated file: distance, longitude, latitude, elevation model, mesh, element, sizes, and the crest of a weir where one is crossed. The line is read at up to 4,000 places, no closer than
  the cells of the elevation model; draw a shorter one to see a small feature.

On the command line: `oceanmeshstudio transect fort.14 section.csv --line "-60.02,35.012 -59.98,35.012" --dem dem.tif`. In Python: `oceanmeshstudio.transect.transect(mesh, line, [dem])`.

**Inspect** (the magnifier in the task bar, or **X**) reads the values of the colouring under the cursor. For
quantities held at the nodes (topobathymetry, depth, any nodal attribute) it gives the value at the cursor
(linear in the element), the nearest node and its value, and the element's three nodes with theirs (all twelve
values of the nearest node for directional wind roughness); the colour itself is each element's mean of its
nodes. For element quantities (quality, size, Courant number, angles, size against the size function, issues) it
gives the element's value. Clicking pins the read-out in the element box; Esc closes the box, then leaves
Inspect. Change the colouring (the Fill buttons or *Colour by*) to read another quantity.

**Fill** in the task bar shades the mesh by **Quality**, by **vs size** (mesh size over the size function, once
one is built: blue finer, white as intended, red coarser), by **Size** (each element's equivalent edge length, with
logarithmic colours from its 1st to 99th percentile) or **Off** (element edges only). With the Size fill on, each
edge length label sits on the colour of its own length on the same scale, so labels and shading read together.
**Topobathy** (shown once the mesh has depths or an elevation model is loaded) shades each element by its
elevation, positive up with the vertical datum (0 m) as the shoreline: blues below it, from pale in the shallows
to dark at depth, and greens, tans and browns above it, to near white at the highest ground. Water fills the lower
half of the colour bar and land the upper half, each on a square-root scale of its own range (so shallow water and
low ground keep detail), with a sharp step at 0 m. Elevations come from the mesh's depths when it has them (not
all zero), otherwise from the elevation model stack sampled at the nodes (later models first, see below); elements
beyond them are grey. The range is set from the 1st and 99th percentiles and can be typed in under the mesh layer.

**Several elevation models: the stack.** When two or more elevation models are loaded they form a stack, as
OceanMesh2D's `interp` with a list of models: they are applied in order and **each later model takes precedence
wherever it has data**, the earlier ones filling the rest (holes and cells without data in a fine survey are filled
from the coarser models below it). A new model goes in by its cell size, so the default order is **coarsest to
finest**. *Order&hellip;* (under Build &rsaquo; 1 Inputs, in the bathymetry panel, or in a nest's card) opens the
**Elevation models** window: one row per model with its cell size and coordinate system, a tick to leave it out of
the stack, &#9650;/&#9660; (or drag a row) to reorder, and *Sort coarsest to finest*; while it is open each model's
footprint is drawn on the map, numbered and coloured as its row. Nothing is merged or copied (the idea of a GDAL
virtual raster): every look-up reads only the windows it needs from each model, the highest-precedence model first,
and stops once every point has a value, so a global grid and a 3 m survey work together without memory trouble. The
stack serves bathymetry (*the stack* in the model list, each model cell-averaged at its own cell size), the
topobathymetry colouring of a mesh without depths, nodal attributes *from a raster*, and each nest (its card ticks
which models it reads; they are used in stack order). The order and the ticks are kept in project files. Before
1.5, where models overlapped in a nest the first one loaded won; now the finest does unless you reorder them.

**Less to read while building.** The Build stage keeps its notes to the key facts; hover over a note (or a
control) for the full explanation, which is also in this guide.

**One step at a time.** Opening a Build step moves it to the top of the panel. When a step finishes, the map
shows only what it made and switches the other layers off (tick them back on in the Layers panel if you want
them): after **Build domain**, the meshing boundary and meshing region; after **Build size function**, the size
function and the meshing boundary; after **Generate mesh**, the mesh and its boundaries. Issue markers are
hidden while building and come back with the new mesh; the mesh quality box appears once there is a mesh.

**Which steps need running again.** Each step's badge shows its number until it has been run, a **green check**
when it is done and up to date, and a **red cross** when something it depends on has changed since: changing a
nest (h0, outline, shorelines, smoothing) or an input puts crosses on Nests and domain and on Mesh size; changing
a size setting puts one on Mesh size; Generate mesh gets one when the inputs or nest settings differ from those
the current mesh was made with (the mesh's own record under the Mesh layer lists what changed).

**Out-of-date results leave the map at once**, and the Layers panel with it, so what you see always belongs to the
settings in the panel:

| Change | What leaves |
|---|---|
| a nest or an input (h0, outline, shoreline, weir) | meshing boundary, meshing region, size function, constraint sets |
| a mesh size | size function, constraint sets |
| a constraint line, its nests, the collar | constraint sets |

A message names what left. **Put the setting back (or undo the edit of a line) and it all returns, with nothing built
again.** Building again replaces it. A **mesh** made with other settings is only *hidden* while you build, never
deleted: its row says *made with other settings*, ticking the row shows it, and so does the Improve stage. A mesh opened
from a file is left alone. A constraint set with **hand edits** stays listed in step 4 with their number; to use an
out-of-date set as it is, tick it under Generate mesh, which also shows it on the map. Changing a nest's name, or which
nests a constraint line applies in, does not ask for a new domain. Reloading the page brings back the nests and
settings of the last build with its results; changes made after that build are lost.

**The mesh layer** (its &#8943;) has the mesh's **name**, also reached by double-clicking the name in the layer
list; it is the title line written in fort.14, SCHISM hgrid and 2dm files and is kept by projects, and a rename
can be undone. **Show** chooses what is drawn: *colour and edges*, *edges only*, *edge lengths only* (no fill, no
edges, lengths along the edges once zoomed in) or *nothing*; the mesh can still be clicked and inspected in every
choice, and the mesh's tick box hides it altogether. The choice follows the Fill buttons and the switches below it.

**Coordinate system and resolution of the data.** Each vector and raster row under Build &rsaquo; 1 Inputs, and
each layer's details, gives its coordinate system and its horizontal resolution in its own units: an elevation
model's cell size (in degrees, with arc-seconds and the size in metres at the model's middle latitude, or in
metres or feet), and a line layer's point spacing, the median and the smallest (the 1st percentile, so a single
repeated point does not decide it), with metres alongside degrees. Large layers are measured on up to a million
evenly spread segments.

**Shortcuts** (the button in the task bar, or **?**; it scrolls, and Esc closes it) lists every key, mouse and trackpad action, your platform's keys first (tick to see the other's too), for
Windows/Linux and Mac, your own highlighted. On a **Mac trackpad**, swipe with two fingers to pan and pinch to zoom
at the fingers; a mouse wheel zooms (the panel can make scrolling always zoom or always pan). **Hold Space and
drag** to pan in any tool, even while drawing a polygon, selecting or moving nodes: nothing is drawn or picked by
that drag, and the tool carries on when Space is let go (Space typed in a field is just a space). Double-click
zooms in (Alt/Option: out); arrow keys pan, + and &minus; zoom, F fits the mesh, 1 and 2 switch stage, M measures,
**P** draws a polygon and **B** a box for whatever you are working on: a nest in the Build stage; an area to improve, or
the patch area with Patch on, in the Improve stage; the points to delete while editing the points of a line. The same key
or Esc cancels.
W, E, I, H, L, Shift+B and Q show or hide element edges, edge lengths, issue markers, the hover read-out, the values inside
elements (L remembers whether they were qualities or the colouring field), the basemap and the quality panel; N and Shift+N step through the problem areas, worst first, and R improves the current one; Ctrl/&#8984;+Z, Y, S, Shift+S, Alt/&#8997;+S and O undo, redo, save, save as, save the project and open a
project. An orange dot on Save means there are unsaved changes, and the browser warns before closing the page.

**Large meshes.** The mesh and the data layers are drawn once for each view into an off-screen picture. Hovering,
measuring, drawing and other cursor feedback reuse that picture. While you pan or zoom, the viewer measures how long the picture takes on
your computer. Where that is quick (20 milliseconds or less) it is drawn in every frame; where it takes longer, several times a second,
moved and scaled with you in between. Only where it takes very long is it drawn sharp again a sixth of a second after you stop; until then the
last wider picture fills in what comes into view. On a 1.5 million node mesh (3 million
elements, software rendering) a frame while panning, zooming or hovering takes about 12 ms instead of 500 to 850 ms;
only the redraw after stopping takes the full time. Values and edge lengths inside elements are asked for only
when few enough elements are in view.

**Editing large meshes.** Above 150,000 elements, every hand edit, every operator on a selected area, every patch and every step of the
walkthrough is worked out on a small piece of mesh around it, and only what changed goes back into the full mesh. There
is nothing to switch on. Undo keeps the last 50 edits. On a mesh of 4.6 million nodes (9.2 million elements, 2 cores), *Improve
here* shows its result for review in about 1 s, *Keep* takes about 0.4 s and *Undo* about 0.9 s; adding, moving or deleting a
node or element takes about 1 s with the page brought up to date. A **patch** of 300 elements is previewed in 0.5 s and accepted
in 0.6 s; one of 3,500 takes 2 s and 0.8 s. A patch that leaves the mesh's edge alone leaves the boundary labels alone too. The problems listed are always those a check of the
whole mesh would find. Some things still take the whole mesh, and tens of seconds at this size: opening it, a change of thresholds and operations on the whole mesh. On a large mesh,
deleting removes elements left hanging by one edge only near the deletion.

**Contours.** An elevation model's details (&#8943;) draw isocontours at the levels you give (one, a list such as
*0, -20, -50, -200*, or *from:to:step*), in a colour and width you choose, labelled with their levels along the
lines; the result is a line layer, which can also be given the role *constraint*. Any line layer's colour and
width can be changed in its details.

**The quality panel** draws, for element quality, smallest angle, element size (logarithmic) and, with a time step,
the Courant number, a small histogram above a box-and-whisker plot (box 25th to 75th percentile, whiskers 5th to
95th, median line, mean diamond, minimum and maximum dots), with the 0.3 quality line, OceanMesh2D's mean minus three
standard deviations and the starting mesh as a dashed outline, so the effect of edits shows at a glance (compare with **the mesh before the last change**, the default, which
draws the before and after box plots one above the other, or with **the start**); interior
node valence is a bar chart (6 in green). Counts of invalid elements, warnings and elements under 0.3 sit above;
all the numbers, with the change by the last edit and since the start, fold out below.

### Stage 1: build a mesh

| Step | What it does |
|---|---|
| 1 Inputs | Give each line layer a role: **shoreline** (closed land polygons), **outline** (of a nest), **feature** (refinement toward the line: size h and growth rate), **channel** (thalweg for the channel function), **constraint** (kept as mesh edges), **weir** (a barrier drawn as its crest line: crest elevation, width between its two faces, and spacing of the nodes along them; see *Weirs* below) or not used. Elevation models are listed too. |
| 2 Nests and domain | **Nest 1** is the outer domain; each later nest is a finer region inside it. Add one by drawing a box or polygon on the map, or from an outline layer. A drawn box or polygon opens in the **shape editor** first: drag a corner to move it (a box stays a rectangle at its tilt, with the opposite corner still; with **Alt**, that corner alone moves and the box becomes a polygon); drag a side to move the whole outline; click the handle in the middle of an edge to bow it outwards as a **circular arc** and drag it (or use the slider) to set the curvature, from straight to a half circle, inwards too, while the other edges stay straight; a box has a **rotation handle** above it, and a **dial** at its centre shows the tilt in degrees (anticlockwise from east) as you turn it (Shift: 15&deg; steps; or type the angle). **Enter** creates the nest, **Esc** cancels; **reshape** on the nest card opens it again later (the shape is kept in the project). More on this under *Shaping an outline* below. Each nest has its own h0, shoreline source (its shoreline layers, or an **elevation contour**), **over land** choice (see *Over land* below), shoreline smoothing, minimum polygon area and elevation models. **Each nest uses only the shoreline layers ticked in its card**, as each nest in OceanMesh2D has its own geodata: inside a nest, its outline and its own shorelines alone decide what is meshed (the finest nest containing a point decides it), so the meshing boundary there follows them, and other shoreline layers are not drawn inside it. By default the outer nest uses every shoreline layer; a shoreline layer that lies inside a later nest's outline becomes that nest's shoreline (in place of the one it had from the nest before it), and the Inputs list says which nests use each shoreline. (Before 1.5 every nest took every shoreline layer; where a coarse and a detailed shoreline overlapped, the land between them came out as water.) **Shoreline smoothing** is a moving average over that many points (OceanMesh2D's window): **0 or 1 turns it off**. It is **off by default in every nest**, the outer one included, because a moving average pulls the meshing boundary off the shoreline (most on detailed shorelines); projects keep the value they were saved with. (Before 1.5 the outer nest smoothed over 5 points.) A drawn outline (or any outline) can be **smoothed and resampled** from its nest card: a smooth curve through the clicked corners (periodic cubic spline), or corner cutting for dense jagged outlines (Chaikin), with a point every so many metres; a dashed preview shows the result first and the original layer is kept. Choose how sizes pass between nests: **grade** them (OceanMesh2D smooth_outer) or **blend** over a width (oceanmesh; left empty, the width is set at each place to cover the size difference at the nest's gradation rate, with smooth weights, and the rate is enforced afterwards). **Invert** meshes the land instead. **Build domain** picks the shoreline polygons near each nest by their bounding boxes (kept with the layer, so a
global file such as GSHHS full resolution is not scanned point by point), cuts polygons that reach far beyond the
nest (a continent) to its surroundings in longitude/latitude before projecting them (they stay closed rings; the
cut runs outside the nest), then clips, filters, smooths and resamples them, combines the nests (the finest containing a point decides) and computes the signed distance. |
| 3 Mesh size | For each nest: from the shoreline, **one** of **distance** (dis) or **feature size** (fs, R elements across, or automatic) or neither (both set sizes from the shoreline and the smaller would hide the other, so they are one choice; a project saved with both opens with feature size and says so), **wavelength** (wl, elements per M2 wavelength, period), **slope** (slp, with the bathymetry filtered first by Rossby radius, baroclinic Rossby radius, low-, band- or high-pass), **channels** (ch, bank angle, smallest channel size), **feature lines**, **max_el** (everywhere or by elevation range), **max_el_ns** near the shore, **size bounds by elevation** (oceanmesh), **gradation** g (everywhere or by elevation range) and the **Courant number** limit (dt, or automatic, with a largest Courant number, or for SCHISM a smallest one: see [what the mesh is for](#models-that-need-a-fine-enough-mesh-such-as-schism)). Values marked &#8597; take elevation ranges: `value zmin zmax; ...`. **Attractors** (all nests): points clicked on the map, a drawn line, or any point or line layer, each with its own minimum, maximum and growth rate (size = min + rate &times; distance, up to max, as oceanmesh's distance_sizing_from_point/line_function); point attractors show a dashed ring where they reach their maximum. Tick **edges** on an attractor (or *also keep it as mesh edges* under Inputs) to make the same line a high-fidelity constraint as well; a constraint layer can likewise *also refine toward it*. The result is shown as a layer in **whole-metre bands** (a step that divides the range from the minimum to the maximum exactly, or one you type) with a legend giving the minimum and maximum, or in smooth logarithmic colours; the size under the cursor, and the mesh element's size there once a mesh exists, are in the status bar. **Compare** flags where the mesh differs from the size function by more than a tolerance (circled patches, and a *vs size* fill). **Save as GeoTIFF** writes the size function in metres (EPSG:4326 or the UTM zone, chosen cell size, nodata outside the region). **Settings checked against each other**: the top of the form gives the nest's smallest size (h0, from its card) and the range of sizes its settings allow; as you type, a setting that conflicts with another or can never take effect is flagged beside it with the reason. Errors (marked &#10006;: a largest size, nearshore largest size or upper size bound below h0, an upper bound below its lower one, an attractor whose largest size is below its smallest) keep **Build size function** off until fixed; warnings (&#9888;: a nearshore limit not below the largest size, overlapping elevation ranges with different values, a lower bound, smallest channel size or attractor minimum below h0, which is raised to h0) do not. When the size function is built, checks across nests and against the elevation models are listed with it: an outer nest whose largest size is below a finer nest's h0, a blend width too narrow for the size step at the gradation rate, and Courant number limits that cannot keep h0 in deep water, the largest size in the deepest water, or h0 in shallow water. |
| 4 Constraints | A step of its own between the sizes and generation (high-fidelity meshing). **Each constraint layer applies only in the nests ticked in their cards** (by default the finest nest whose outline holds the layer's centre, else the outer nest; Inputs says where each is enforced): it is kept as edges only where those nests decide the domain (inside the outline, outside finer nests), and its lines are cut to the nests' surroundings before resampling, so even a national shoreline used as a constraint costs only the part near its nest. Line layers with the role constraint are resampled by the size function into fixed points (a 1-D mesh of each feature), cleaned (points within half a size of the boundary and pieces too short are dropped) and kept as element edges. **Lines that meet** share nodes: where a line meets, crosses or runs beside a longer one, closer than 0.8 of the size, it uses the longer one's nodes (blue-green). *Are kept apart* is the way before version 2.0: points within the *collar* of another constraint or crossing it are dropped, the shorter constraint giving way. The panel says what share of the length is kept. **Build constraint sets** makes one set of nodes and edges per nest (the constraint layers ticked in its card, resampled and cleaned) and shows exactly what will be in the mesh: kept pieces in solid green with their fixed points, and every dropped piece by reason: dashed orange within half a size of the boundary, dashed red in a conflict (within the collar of another constraint, or crossing it; a cross marks each dropped point), dotted grey too short. The panel gives the counts with the same colours and a table per constraint layer (points kept and dropped for each reason; *all kept* or *all dropped* is said). While the preview is shown the original constraint lines are hidden (tick *the original lines* to see them; *collars* draws each kept point's collar). After generation, any kept segment that is not an edge of the final mesh (changed by cleaning, or where elements were removed) is marked in thick purple and counted. Each set is listed with its nodes and edges, its checks and its status: a green check, or a red cross when the domain or size function it was built from has changed. **Edit** a set by hand with the same feel as Edit by hand: **Move** (drag a node), **Insert** (click an edge), **Delete** (a node: its neighbours are joined; an edge: the chain is cut there), **Join** (click two nodes), **Draw a line** (resampled by the size function; ends near a node join it). Every edit is checked at once and flagged on the map: edges closer than half the local size (orange) or longer than 1.5 times it (blue), edges crossing another (red), nodes within half a size of the boundary (orange ring). Ctrl/&#8984;+Z undoes, Esc stops. Rebuilding a set that has hand edits asks before discarding them. **Save&hellip;** writes a set as a shapefile or GeoJSON of lines (their vertices are the nodes); **Read a set&hellip;** reads one back without resampling, so hand edits survive; project files keep the sets. **Delete set** (or &#10005; on the set's row in the layer list) deletes one nest's set, and **Delete all sets** every set; a set with hand edits asks first ("Delete the set for nest 2 and its 14 hand edits?"), and **Undo delete** brings the last deletion back. A nest with no set keeps no constraint edges when the mesh is generated (with every set deleted, generation keeps none, and does not build sets by itself as it does when none were ever built); step 4 shows its number again. A mesh already generated keeps its constraint edges. |
| 5 Generate mesh | Points are laid in rows from the shoreline and the constraint lines, then evened out by forces ([how a mesh is made](MESHING.md)), with progress. *First points: at random* gives the way of version 1.8; optional cleaning (*clean afterwards*, on) and boundaries (*make boundaries*, **off by default**: look at the mesh first, then make them under Next steps or Boundaries; weir pairs set in the nests are always made). **Constraint edges stay edges**: the mesh records its constraint segments, and cleaning and every later operator leave them alone (their nodes are not moved or removed and their edges are not flipped; other edges between fixed nodes may flip). The log says how many are edges after generation and after cleaning. Saving a fort.14 or .2dm offers *also save the constraint edges*, a file `<name>.constraints.txt` beside it (pairs of node numbers) that is read back when the mesh is opened, so the edges stay protected in later sessions; project files keep them too. **Constraint sets to keep as element edges** lists the sets made in step 4, the up-to-date ones ticked; an out-of-date set can be ticked and is used as it is (the log says so). With no sets built, the constraint layers are resampled when the mesh is generated, as before. **Stop if more than 50% is lost**: when more than this share of the length of the constraint lines (or of the single points, by number) is not kept, generation stops, or does not start when the sets show it already, and the earlier mesh stays. The closing messages say how many elements have an angle under 30 degrees; *show* goes to them, the worst first. |
| 6 Next steps | Interpolate bathymetry, check the boundaries, go to stage 2. |

**Shaping an outline.** *Add corner*, then press on a side and drag, or double-click a side, puts a new corner there; the
others stay where they are, and an arc keeps its curve as two arcs. A box with a new corner becomes a polygon at the same
tilt. Click a corner and press Delete (or *Delete corner*, or Alt+click a polygon's corner) to take it out, down to three.
Each change is one step of the editor's Ctrl+Z and Ctrl+Y. An outline that crosses itself is refused. *Reshape* on a nest's
card changes the outline of an existing nest: the steps built from it leave the map, and the arrow beside *reshape* undoes
it, which brings them back. An outline whose points were edited by hand (Edit points) can no longer be reshaped.

**Lock** (in the editor, or on the nest's card, for outlines read from files too) keeps an outline from being moved,
resized, smoothed or edited by accident. A locked outline has a padlock on the map; dragging it pans the map and lights
the padlock up. Projects keep the lock.

**Between nests.** Sizes grow steadily away from the edge of each finer nest, at a rate you set for each one under *Around
nest 2*, *Around nest 3* and so on. The slider runs from gradual to quick. The same setting can be typed as

* the **growth**, in percent: how much larger each element may be than the one before it, going away from the nest (a growth
  of 20% is a rate of 0.2 metres of size per metre). Empty takes the gradation of the nest around it; or
* the **distance** within which the change is complete, from which the growth is found.

The pictures at the top of this guide show one domain with one nest, meshed three times with growths of 5, 12 and 35 percent: a low
growth spreads the change over a wide area and takes more nodes (7,026 against 3,917 there), a high one keeps it short.

*Why this is certain to be smooth.* Every place on a nest's edge asks for a size that grows with distance from it at the
rate set; a size field is the smallest of all these and of the nests' own sizes. Each of them changes by at most its rate per
metre, and the smallest of such functions does so too, so between any two places the size changes by no more than the rate
times their distance, across every nest edge and however large the step between the nests. It is also the largest field with that
property that is nowhere above the sizes asked for, so no element is smaller than smoothness needs. Sizes on both sides of an
edge are the same: where the outer sizes are the smaller ones, they grow into the finer nest in the same way. Beside a nest the
sizes are held on cells as fine as its own, and on cells twice as wide each time further out, so the growth is followed from
the first element. In the tests the field as defined keeps to the rate within 3%, and as held on the cells within 10%, for steps
from 30 m to 5 km. (A Courant number limit can still raise sizes afterwards in its own nest, and the generated elements follow
the size function closely but not exactly.)

**Preview** shows this before anything is built: the region in which the nest changes the sizes around it is shaded, with
contours of size.

![The preview of a 500 m nest in a 2 km one: the shaded region where sizes grow, the blue line across the nest's edge, and the plot of element size along that line](between_nests.png)

The plot, *Element size along the blue line on the map*, is a walk along the blue line, from inside the finer nest (left) out into the
coarser one (right). Its height is the size of the elements there. The flat part on the left is the nest, the dotted upright line is
the nest's edge, and the climb over the shaded part is where elements grow: a steeper climb means quicker growth. The dashed grey line
is the size there would be without the finer nest, and the two meet where the change is complete. In the picture the elements grow
from 1 km at the edge to 24 km, 196 km further out.

Growth faster than the coarser nest's own gradation is flagged in red, with the distance it would need. Click near
the nest's edge to move the line. Drag the dashed edge of the region outwards for slower growth, inwards for quicker: twice as
far is half the growth. The first preview takes a few seconds and later ones about half a second or less. Changing a growth puts
the size function out of date, not the domain.

This replaces the two ways of versions before 1.6 (OceanMesh2D's `smooth_outer` and oceanmesh's blend over a width), which held
the sizes outside a nest on the coarser nest's cells and could step at its edge: beside a 30 m nest in a 1 km one, from 65 m to
200 m at once. The same design therefore gives a slightly different mesh around its nests, usually with some more nodes. A
project that blended over a width opens with that distance on every nest.

**Points along the meshing boundary** are coloured once you zoom in, and the text under *Build domain* gives the numbers
in metres for each nest. The target distance between them is half the nest's h0: blue points are closer than 0.75 times
the target (more points than needed, which can force small elements on the coast), green ones are on target, and red ones
are over 1.5 times it (the coast is simplified and may cut corners).

**Without an elevation model in a nest**, its wavelength, slope, channel, Courant number and size-by-elevation settings are
greyed out, with the reason and a link to choose or add a model. What was typed stays in the form, is not used, and comes
back when the nest has a model. A largest size or gradation typed as elevation ranges is left out in the same way.

**Estimating the number of nodes.** *Estimate nodes*, beside **Build domain**, answers one question: *if I meshed this design now, how
large would the mesh be?* Use it while you choose h0, the largest sizes and the nests, before you wait for a build. It takes a few
seconds, builds nothing and changes nothing. All it needs is a nest with its shoreline, and an elevation model if a size function uses one.

![The answer: about 35,900 nodes, how sure that is, the nodes of each nest, and the count with every h0 halved or doubled](estimate_nodes.png)

How to read the answer:

* **About 35,900 nodes (likely 32,300 to 39,500).** The estimate, and the range the finished mesh should fall in. Elements number a
  little under twice the nodes.
* **One line for each nest**: where the nodes are. Here the New York nest takes three quarters of them, so that is the nest to change
  if the mesh is too large.
* **With every h0 halved, or doubled**: how much the smallest sizes matter. If doubling h0 hardly lowers the count, as here, the nodes come
  from something else: the largest size, the gradation, the growth around a nest or a wavelength setting. Change those instead.

*How it works.* A mesh with elements of size h has about one node for every 0.87 h&sup2; of water. The size function is worked out over
the domain with your own settings, but on a coarser grid (about 2 million cells), and these nodes are added up. It is done again on a
still coarser grid, which shows how much the grid matters and gives the likely range, and with every h0 halved and doubled. A small
design is worked out on its full grid.

*How close it is.* Three designs were estimated and then meshed: two nests at 1.5 km and 500 m, 137,000 against 142,900 nodes in the mesh (4% low); the
same at 900 m and 300 m, 316,000 against 357,400 (11% low); and the whole globe at 4 km with a 500 m nest, 1,247,000 against 1,243,400. Each
took 5 to 10 s. It tends to be low where a coast is full of inlets narrower than the coarser grid can show. Nodes added
along constraint lines are not counted. Once the size function is built, a closer estimate from its full grid appears under
*Mesh size*, with the time to expect under *Generate mesh*. (Versions before 1.6 could come out three times too low where largest sizes were set.)

![Nests and domain: the ECGC outer domain and the New York inset, with the meshing region shaded](build_nests.png)
![The size function in whole-metre bands, from 30 m in the New York inset to 50 km offshore](build_edgefx.png)
![Step 4: a river, a tributary and a levee as one constraint set. Where the lines meet they share nodes; blue-green shows the lines as they were drawn there](build_constraints.png)
![The shape editor: a box over Chesapeake Bay turned 24 degrees, with one edge bowed outwards as an arc](shape_editor.png)
![The generated ECGC mesh (99,926 nodes), coloured by quality, with the few places left to look at marked](build_generated.png)

### Watching the mesh form

Tick **show the mesh as it forms** in *Generate mesh* to see a run on the map. It is off at first, and can be switched on and off while the run goes on.

![The sample harbor while its mesh forms: rows of points coming in from the shoreline, the levee and the edge of the nest, the newest in orange](mesh_forming.png)

- **Rows first, then forces.** Points come in from the shoreline and the constraint lines, the newest rows in orange; then the forces move them a little. Evening out and cleaning show only their result.
- **Zoom in for the triangles.** With up to 12,000 points on the map the triangles are drawn, without them only points, one in each of at most 250 by 160 places. A mesh that is in the viewer already waits out of sight.
- **It costs little.** Pictures are made only of what is on the map, and only so often that they take about a twentieth of the time at most. A mesh of 248,000 nodes took 12.8 and 13.4 s without them, and 12.6 and 13.0 s with them, on 2 cores. The mesh
  is the same.
- **It goes in steps.** Large meshes are worked on in tiles that report after 8 rows or 10 iterations. A small mesh is done before there is much to see.

### Evening out the connections

In the best triangular mesh every interior node has six neighbours and every element is nearly equilateral. The iterations of
generation leave about seven nodes in ten that way from random points, and eight to nine in ten when the points are laid in rows from the shoreline; the others sit in pairs of five and seven neighbours that smoothing alone cannot
remove. *Even out the connections (six neighbours)*, on by default under *Generate mesh*, removes most of them.

* **How it works.** Around each irregular node a small patch is tried in another way: a node more, a node less, or a shake, then edge
  flips and smoothing. The new patch is kept only where it scores better in neighbours, element quality, steps in area and closeness to
  the sizes asked for. When the points were laid in rows, no edge is made shorter than 0.75 of its size. Many patches are tried at once, for 60 rounds, and the result is the same for any number of processor cores.
* **Along the shoreline** the nodes slide on the domain's own boundary until their spacing follows the sizes. Corners of more than 40
  degrees, fixed nodes and constraint lines stay where they are, and no node moves if that leaves a poor element.
* **What it brings.** With points laid at random, on the example of the front page (then 111,000 nodes), nodes with six neighbours went from 65% to 85%, mean quality from
  0.947 to 0.977. With *clean afterwards* on as well, the mesh came out with 54 flagged items in place of 863. It adds roughly half as much time as the iterations take, and the
  *Generate mesh* estimate counts it.
* **On a mesh you open:** the operator *Even out the connections* in stage 2 (`regularize` on the command line and in Python) does the
  same with the sizes the mesh has. Boundary nodes, fixed nodes, constraint edges and weirs stay. In Python,
  `regular.finish(mesh, domain, size)` does what the viewer does after generation, and `regular.even_edge` only the shoreline.

### Water too narrow for an element

Each nest has the setting *leave out water narrower than (&times; h0)*, 0 (off) by default. With 1, inlets and channels narrower than one
smallest element are not meshed, which avoids the strings of elements with every node on land that no smoothing can mend. The shoreline
stays exact everywhere else: this does not smooth it. The domain's notes say how much was left out. Look at the domain before
generating: a narrow channel that matters for the flow needs a smaller h0 there, or 0 here.

### Large domains, across 180 degrees, or round a pole

An outline can be drawn anywhere and at any size up to a little more than a hemisphere, on any of the maps: a whole ocean, a box across 180&deg;, a ring
round the Arctic. What is meshed is what you drew. A side is straight on the web map; on the sphere and the polar maps it goes the short way
round. Coasts are cut to the outline, and it does not matter whether a shoreline file splits its land at 180&deg;.

* **Without an outline**, a domain covers everything its shoreline does. For a world shoreline that is the whole globe, so **Build domain** stops,
  says so, and offers to make nest 1 [the whole globe](#meshes-of-the-whole-globe). The same happens for an outline that reaches more than about 115&deg; from its middle.
* **How it works.** A domain is meshed on a flat plane. While that stretches lengths by less than 15%, it is the usual one (transverse Mercator
  about its middle). Otherwise it is a stereographic plane about its middle, which keeps angles true, and the stretch is taken out of
  every size, distance and area, so sizes are true metres.
* **Longitudes** run on evenly over a domain across 180&deg; (172 to 188, say), so its elements are not torn there. Check that your model accepts longitudes above 180. Round a pole
  they go from -180 to 180.
* On the web map, shorelines and basemaps go on past 180&deg;, so both sides of such a domain can be seen.

### Meshes of the whole globe

Choose **the whole globe** as the outline of nest 1 (or press **+ Nest: whole globe** in step 2, *Nests and domain*; nests you have already become finer nests on top). The result is one mesh of
the world ocean with no seam: elements lie across 180&deg; and over the North Pole like anywhere else. Later nests are ordinary ones,
drawn on the map or taken from an outline layer; they may lie across 180&deg; or round the pole too.

* **Shoreline.** It must cover the world and include Antarctica (GSHHS levels 1 and 6, or Natural Earth's land). Nothing is meshed
  south of the **southern limit** (89&deg;S unless you change it). If there is still water there, the domain notes warn you and the mesh
  gets an open boundary along that circle. Polygons cut at 180&deg;, as these files have them, are joined.
* **Sizes.** 4 km is the usual smallest size of this nest; put finer nests on top for detail. **Below 4 km**, or when the mesh would need
  much of this computer's memory, **Build domain** first says how many nodes, how much memory and how long to expect, and asks whether to
  continue. It never refuses. Without a largest size (*max_el*), five times h0 is used, because sizes in mid-ocean would otherwise
  depend on coasts half an ocean away.
* **How it works.** The mesh is made on the North Pole's stereographic plane, which keeps angles true and shows every place but the
  South Pole. Lengths are stretched there, by 2 at the equator and by much more in the far south, so shorelines, distances and sizes are
  worked out on planes where they are nearly true: one for each hemisphere, and one about each group of finer nests. The result is
  carried over with the stretch taken out, so sizes are true metres everywhere.
* **Depths, checks and edits** work as on any mesh. An elevation model of the whole globe is read across 180&deg; without a gap.
  Edits near 180&deg; are made on a small piece laid out in one range of longitudes, and put back in the mesh's own.
* **Files.** Longitudes are saved from -180 to 180. Check that your model accepts elements that cross 180&deg;: ADCIRC needs one of
  its rotated or global coordinate settings for a mesh over a pole.

Measured on 2 cores with Natural Earth's 1:10 million shoreline, 4 km at the coast, 24 km offshore and a 500 m nest over Fiji: domain
16 s, size function 29 s, 1,243,441 nodes in 163 s (20 iterations, not cleaned); at most 4.4 GB of memory. All elements are the right way round and joined.

From Python: `Nest("ocean", globe=True, shorelines=[...], h0=4000, size=SizeOptions(dis=0.2, max_el=20000))` as the first nest, then
`oceanmeshstudio.globe.make_domain(nests)` in place of `Domain(nests)`; `build_size` and `generate` are the same.

### The map's projection

**Map projection** in *Layers, Imagery* says how the map is laid out. **Automatic** follows what is open: a mesh with a coordinate system
of its own (a UTM zone, a state plane, any EPSG code, CPP or a `.prj` file) is shown in that system, so its grid is square and its north is
up; a mesh of the whole globe, or a design for one, is shown on the North Pole's plane it is meshed on; other meshes on the web map.
You can also choose **Web map**, **Longitude / latitude**, **Robinson** (the whole world), **Sphere (3D)**, **North Pole** or **South Pole**. Meshes, colours,
shorelines, pictures of sizes and elevation, basemaps, markers and all editing tools work in each of them. Lines that are straight on the
web map bend as they should, a dragged box is a box on the screen, and longitude and latitude lines carry their values. The scale bar holds for the
middle of the map. The choice is kept in the project.

#### The sphere (3D)

**Sphere (3D)** shows the mesh on a lit globe, as at the top of this guide. Drag to turn it (north stays up), scroll to zoom in on the place under the pointer; further in it
becomes a flat map of that place. The far side is hidden. It is for any mesh in longitude and latitude, and shows a whole-globe mesh
without the distortion of a flat map. Editing works on it too. A mesh of more than 1.5 million elements is redrawn when you let go.

**Large shorelines** (GSHHS at full resolution, say) are drawn in levels: from far out, points that would fall on the same half pixel are left
out, and close in only the part in view is drawn. Meshing always uses every point.

### Large elevation models (regional 10 m grids)

A regional model such as the FEMA Region 3 elevation model (`FEMA_R3_DEM_v1_10m_NAD83_2011.tif`, 32,556 &times;
38,159 cells of 32-bit floats, LZW compression, 4.4 GB, with a 1.2 GB `.ovr` file beside it) used to take about
half an hour to add: drawing it needed a preview, which decoded every block of the file with a plain Python LZW
decoder. Now:

* **Overviews.** The reduced-resolution levels a GeoTIFF carries, inside the file or in a `.ovr` file beside it
  (as GDAL and ArcGIS write them), are found when the file is added (its details list them) and used for
  anything read at reduced resolution, previews first: the coarsest level that is still fine enough is read, so
  the preview of the FEMA file reads a 1/16 level of about 2,000 &times; 2,400 cells instead of the whole grid.
* **A faster LZW decoder.** LZW is decoded with numpy: 35&ndash;45 MB/s on elevation data on the test machine,
  against 3&ndash;8 MB/s before (6 to 13 times). If the optional package **imagecodecs** is installed, its
  decoder (written in C) is used instead.
* **Several cores.** Reads that touch many blocks are decoded in parallel worker processes, one for each
  processor core (as many as set under *Settings and help, Processor cores*, at most 16; `OCEANMESHSTUDIO_WORKERS` sets another number for this, 1 turns it off).
* **Fast copy.** A large LZW-compressed or uncompressed file can be copied once into the cache
  (`~/.cache/oceanmeshstudio/fastcopy`, or `$OCEANMESHSTUDIO_CACHE`) as Deflate-compressed 512 &times; 512 tiles
  with overviews at 1/2 to 1/64. After that the layer reads from the copy (about 160 MB/s on the test machine,
  3.7 times the LZW decoder) and the copy is used again whenever the same file is added. Values are copied
  exactly. A large slow file opens its details at the offer when it is added; **Make a fast copy&hellip;** shows
  the disk space it needs (for the FEMA file about 3 GB) and asks first. From the command line:
  `oceanmeshstudio fastcopy FEMA_R3_DEM_v1_10m_NAD83_2011.tif`.

### Global elevation models and the ECGC example

**SRTM15+** (Tozer et al. 2019; 15 arc-second topography and bathymetry, 86,400 &times; 43,200 cells) and
GEBCO are netCDF-4 files; OceanMeshStudio reads them with numpy alone, decompressing only the chunks a request
touches (in parallel threads). Opening the 6 GB SRTM15_V2.7.nc takes about a second; reading a region the size
of the US East Coast and Gulf of Mexico takes well under a second. The first time the whole grid is drawn on the
map, every chunk is read once to make its preview (tens of seconds); the preview is then kept in
`~/.cache/oceanmeshstudio/previews` (or `$OCEANMESHSTUDIO_CACHE`) and later sessions open at once. Contours of grids over
25 million cells are drawn for the area in view. To get it:

```
curl -L -C - -o SRTM15_V2.7.nc https://topex.ucsd.edu/pub/srtm15_plus/SRTM15_V2.7.nc
```

**Settings and help &#9662; US East and Gulf coasts (ECGC)** sets up OceanMesh2D's Example 3: the greater US East Coast and Gulf of
Mexico (the example's polygon), h0 1 km, largest element 50 km, feature size 3 elements across, 30 elements per
M2 wavelength, gradation 0.35 and an automatic time step, with the GSHHS full-resolution level-1 shoreline and
SRTM15+, which it looks for near the viewer's folder (or browse to them). The New York inset (30 m to 1 km,
240 m nearshore) can be added as nest 2; Example 3 meshes it with the PostSandyNCEI data, which are not included.
With GSHHS_f_L1 (180,000 polygons, 9.3 million points; shown at every 5th point, all used for meshing) the domain
of the outer nest and the New York inset builds in about 8 s, the size function in about 18 s and the mesh (99,926 nodes, 174,513 elements, mean quality 0.972) in
about 45 s on 2 cores, evening out and cleaning included. The domain notes end with where the time went. The pictures in this guide use ETOPO2 (NOAA, 2 minutes) in place of SRTM15+, with a finer grid of the US East Coast for
the New York inset.

![The example region: US East and Gulf coasts](ecgc_example.png)
![The New York inset with its depths, shaded by topobathymetry](ny_topobathy.png)

### Stage 2: improve a mesh

The panel has six sections, in the order they are usually worked through. While the depths or the time step are missing, the top of *Flagged issues* says so, with a button that goes there.

**Mesh quality**

| Tool | What it does |
|---|---|
| Flagged issues | The problems of the mesh grouped into areas (issues on the same or neighbouring elements), areas with errors first, then by a weighted count. **N** / **Shift+N** go to the next or previous area (zoomed, its flagged elements outlined), with the counts, the worst quality and a suggested fix; **Improve here** (R) runs the hill climb on it; after each change the view goes to the worst area left. With *show each change before keeping it* (on by default), a change made from the walkthrough (Improve here, Delete flagged) waits for review: a card compares the area before and after (flagged elements, worst and mean quality, smallest angle, element count, elements changed), the map draws the new edges in green and the removed ones dashed red, **V** switches to the mesh as it was, and **Enter** keeps the change (then moves on) while **Backspace** undoes it. Each change also gets an estimate of **how likely it needs your review**, with its reasons, from what the server records about it: the elements it replaced and added, the area they cover (a change means a hole or deleted elements), whether the mesh boundary along them moved, how many node rings the new elements are from the boundary, whether fixed, constraint or weir nodes are involved (and the boundary strings, when the boundary itself changes), whether any measure got worse, and its size. A change in the interior where every measure is as good or better is about 2%; touching the boundary without moving its edges about 20%; moving the boundary or deleting elements 50% or more. **Keep automatically** keeps changes at or under the chosen level without showing them (*obvious*, 12%: interior changes; *routine*, 30%: also those touching the boundary), with a note in Messages; Ctrl/&#8984;+Z undoes them. **Fix the obvious ones** goes through all areas, worst first, in rounds of up to 48 that do not touch, on all processor cores (section 7). Changes under the level are kept; the run stops at the first that needs review, or, with *set aside*, leaves it out, lists it and goes on. Each round is one step of Undo. Stop or **Esc** ends the run. A badge in the task bar shows whether every **checked** kind of issue is clear (with depths a time step is needed so the Courant number is checked too), and Save asks before writing a mesh that is not ready. **One tick per kind of issue**: ticking a kind in the issue-marker list (layer list, Mesh) or under *Checked before simulating* (the same ticks) draws its markers, has the walkthrough visit it and counts it for the badge; unticking it accepts it as it is, so it is neither drawn nor suggested for fixing (all are ticked to start; the choice is remembered). Kinds unticked while they still have issues are listed under the badge, and errors among them are named when saving. A **marker legend** on the map (top right, in this stage) shows each kind's marker shape and colour with its count (click a row to step to the next one); the walkthrough's area card and both lists use the same symbols. |
| Flagged issues: narrow channels | An element with all three nodes on the boundary spans a channel by itself, and no moving or flipping can mend it. The area's card then offers **Refine channel** (its elements are split so that there is a node between the banks; the banks stay where they are; the shortest side halves, so check the time step) and **Delete channel** (the elements go, with any small piece this cuts off), with a suggestion and its reason: refine where the channel joins a part of more than 50 elements to the rest of the mesh, delete otherwise. **Fix narrow channels** below does all of them in one step, *as suggested*, all refined or all deleted; the number of elements that may be cut off and removed can be set. Deleting never cuts off a larger piece, and never takes a weir's side or a constraint edge: those are left, and the message counts them. The command line has `python -m oceanmeshstudio channels in.14 out.14 --method auto --small 50`. |
| Select an area | Draw a polygon or box; tools can then work on it. |
| Edit by hand | **Move nodes** (live quality in every element around the node; moves that lower quality can be refused), **flip edges** (both qualities before and after), **create elements**, **delete** by clicking or the drawn area, and **Patch** for quick fixes in small areas: draw a polygon or box and choose *fill empty space* (mesh the part of the area inside the meshing region that has no elements, such as a gap between the mesh and the shoreline in a creek), *remesh* (replace the elements whose centres are inside) or *both*. Sizes come *from the size function* (when one is built; otherwise from the neighbours, and the message says so), *like the neighbouring elements*, or *this size* in metres. The new elements join the mesh edge to edge, reusing its nodes, and follow the meshing boundary where the area reaches past it. The preview colours the new elements by quality and gives the smallest and mean quality before and after; **Accept** adds them as one undo step, **Discard** (or Esc) drops them. Constraint segments stay edges, elements touching a weir are left alone, and new nodes take their depths from the elevation models when there are any (else from the old mesh). An element that would overlap the mesh where the area meets it at a sharp corner is left out, and the message counts it. Above 20,000 elements the viewer asks first, since generation or a nest suits large areas better. |
| Edit by hand: Add node | Point at the mesh to see the elements a new node would make, coloured by quality; click to add it. Inside an element it makes three of it; close to an edge it goes on the edge, which makes four of two; on the mesh's edge it makes two of one, and a labelled boundary or constraint line along that edge gains the node in order. *Flip edges nearby* (on) improves the elements around without moving any node. Depths and nodal attributes are interpolated. A node on a weir's face is refused, because its nodes are in pairs. One node is one undo step. In Python: `operators.insert_node(mesh, xy)`. |
| Automatic improvement | Hill climb or one operator on the drawn area, the issues in view, all issues, the view or the whole mesh; renumber nodes (reverse Cuthill&ndash;McKee). |

**Depths and heights**

| Tool | What it does |
|---|---|
| Bathymetry from an elevation model | Interpolate from an elevation model, bilinearly (the default) or by OceanMesh2D's GridData cell averaging. Bilinear reads the model at each node only: when the elements are more than four cells wide the panel says that what lies between nodes is skipped, and offers cell averaging. The mesh's history records the method, a project keeps it, and nodes added by Patch use it too. |
| Crests and heights from points | Weir crests and node heights from a survey: see [below](#crests-and-heights-from-points). |

**Time step and channels**

| Tool | What it does |
|---|---|
| Time step and Courant number | What the mesh is for (ADCIRC, or [a model such as SCHISM](#models-that-need-a-fine-enough-mesh-such-as-schism)), the time step of the run and the largest Courant number (for SCHISM the smallest), set in one place, and **Check the mesh**: nodes above the limit are flagged like any other issue. Below that, the largest time step the mesh allows, the places that hold it down, and what to do about them (see [below](#time-step-channels-and-report)). *Remove nodes on short edges* works as OceanMesh2D's CheckTimestep, optionally also along the coast where the shoreline turns less than a set angle; mending the places one by one changes less. |
| Channel conveyance | The flow each channel of the mesh can carry against the elevation models ([below](#time-step-channels-and-report)), and [matching the mesh to a channel](#matching-the-mesh-to-its-channels). |

**Model input**

| Tool | What it does |
|---|---|
| Boundaries | OceanMesh2D make_bc: ocean where deeper than a depth, or on a nest outline for meshes built here; open boundaries (type 0), mainland (20), islands (21) and weir pairs (24). Mark a drawn area ocean or land to override. Or **set them by clicking**: pick a type (ocean, mainland, island, river inflow with type 22, or none), click a boundary node and then another; the boundary between them, the shorter way round, takes the type (Shift for the other way, the same node twice for a whole loop such as an island), with the path and its length shown as you move. The rest keeps its types; **Make the rest land** gives any edge still without a type mainland or island. Boundaries are shown as layers, rivers in blue. **Labelled boundaries** lists them by type with their nodes and length: click a row to see it on the map, press its cross to delete it, or delete a whole type or all of them (weir pairs are kept unless *weirs too* is ticked). **Delete a boundary** does it by clicking on the map. Deleting removes the label, never nodes or elements, and Ctrl+Z brings it back. Command line: `oceanmeshstudio bc-delete mesh.14 out.14 --type island`; with no option it lists them. |
| Nodal attributes (fort.13), River discharge (fort.20), Run control (fort.15) | The other input files of an ADCIRC run. |

**Remesh and merge**

| Tool | What it does |
|---|---|
| Remesh or extract an area | **Remesh the drawn area** (OceanMesh2D remesh_patch: new elements join the old edge to edge; the same code as the Patch tool's *remesh*), **extract** (keep or remove the drawn area; a cut through water becomes open boundary). All of them carry the boundary strings over: each boundary node keeps the type (open, mainland, island, weir pair) of the old node at its place, and new boundary takes the depth rule or its neighbours' type. |
| Nest meshes | Finished meshes merged into the open one, each with a blend zone. |

**Checks and reports**

| Tool | What it does |
|---|---|
| Check limits | What counts as an issue, and the mesh against the size function. |
| Statistics | The OceanMesh2D summary and histograms for the whole mesh, the drawn area or the view. |
| Quality report | One page to keep with the mesh or to send on. |

On the ECGC mesh as the iterations leave it, **Fix the obvious ones** with *routine* changes kept automatically visited all 45 areas
in about 4 s on 2 cores: 35 changes were kept, 7 areas had nothing to gain and 3 were set aside for review (flagged items 72 to 26). From random points, as before version 2.0, the
same mesh started with 780 flagged items in 312 areas.
`oceanmeshstudio fix` does the same from the command line and lists where the changes left for review are.

![The walkthrough's review card: the area before and after, and how likely the change needs a look](walk_review.png)
![After Fix the obvious ones: the run's summary, with the changes set aside for review listed as links](walk_auto.png)
![Stage 2: the time step and the largest Courant number, with the largest time step the mesh allows and the places that hold it down](improve_sections.png)

## 3. Command line

Everything that needs no map can be done without the viewer: `oceanmeshstudio <command> ...`. The viewer and the command line make the same meshes, so you can go back and forth between them.

- `oceanmeshstudio --help` lists the commands, and `oceanmeshstudio check --help` explains one of them with all its options.
- Without installing: `python -m oceanmeshstudio ...` from the program's folder.
- **Nothing is replaced.** The mesh you start from stays as it is, and a file that is there already is only written over with `--overwrite`.
- **The ending says what kind of mesh file it is**: `.14`, `.grd` or `.gr3` (ADCIRC), `.2dm` (SMS), `.msh` (WAVEWATCH III), for reading and for writing.
- `--cores 8` before the command sets how many processor cores are used: `oceanmeshstudio --cores 8 build harbor.om2c`.

### A first run, from start to finish

This makes a finished mesh of the made-up sample harbor, with nothing to download. It takes about 20 seconds. Each command can be copied as it is.

**1. Get the sample.** It is a shoreline, a levee, an elevation model and a project, `harbor.om2c`, which says how they become a mesh. For your own work, set up a project in the viewer once and save it (*File*, *Save project*).

```
oceanmeshstudio sample harbor
cd harbor
```

**2. Build the mesh.** First ask how large it will be, then build it. The mesh is written beside the project as `harbor.14`, with its depths and boundaries.

```
oceanmeshstudio build harbor.om2c --estimate
oceanmeshstudio build harbor.om2c
```

The last line sums it up: `wrote harbor.14: 11,746 nodes, 22,912 elements, mean quality 0.970, 6 area change, 1 low valence`.

**3. Check it.** `check` lists the issues, and `timestep` says what time step the mesh allows and how many nodes have to be fixed for a larger one.

```
oceanmeshstudio check harbor.14
oceanmeshstudio timestep harbor.14 --target 3
```

Here the mesh allows 2.81 s, and 10 nodes are in the way of 3 s.

**4. Fix it.** One command does what needs no person: element quality, then the time step, then the channels against the elevation model. It writes a new mesh and lists what it left for you, with the place of each.

```
oceanmeshstudio fix harbor.14 better.14 --target 3 --dem harbor_elevation.tif
```

Now the mesh allows 3 s, and the channel that lost most of its flow loses 27% instead of 56%.

**5. Check again, and write the report.** `left.csv` has every issue that is left, one in a row. `report.html` is one page to keep with the mesh or to send on; it opens in any browser.

```
oceanmeshstudio check better.14 --dt 3 --csv left.csv
oceanmeshstudio quality better.14 report.html --dem harbor_elevation.tif --dt 3 --title "Sample harbor"
```

**6. Look at it.** The map shows what was fixed and what was left.

```
oceanmeshstudio gui better.14
```

**A mesh from elsewhere** has no project. Start at step 3, and give it depths and boundaries first if it has none:

```
oceanmeshstudio interp harbor.14 harbor_elevation.tif with_depths.14
oceanmeshstudio bc with_depths.14 ready.14 --depth 10
```

**Several resolutions** of one project, for a study:

```
oceanmeshstudio build harbor.om2c harbor_30m.14 --set harbor.h0=30
oceanmeshstudio build harbor.om2c twice_as_fine.14 --scale 0.5
```

### The commands

In the order of the viewer. What stands in square brackets can be left out. Options that several commands share are [at the end](#options-that-several-commands-share).

**Build a mesh**

| Command | What it does |
|---|---|
| `sample [folder]` | Writes the sample harbor: data and project. |
| `build project.om2c [out.14]` | Makes the mesh of a project ([more](#building-a-project-without-the-viewer)). `--set harbor.h0=30` changes a setting for this run, `--scale 0.5` every element size, `--estimate` only says about how many nodes. `--fix`, with `--target 2` for the time step (and `--model schism` for such a model), fixes the mesh as well. `--no-depths` and `--no-boundaries` leave those out. |
| `app [file]` | Opens the viewer the way the Windows app does: with a mesh or a project if you name one. Only one runs at a time, and it ends by itself ten minutes after its last page is closed ([more](#as-an-app)). |
| `gui [mesh]` | Opens the viewer. `--layer shoreline.shp` shows a file (as often as you like; `dem.tif@EPSG:26918` if the file does not say its coordinate system). `--crs "utm 18N"` (or `--utm`) says which one the mesh is in. `--port 8765` and `--host 127.0.0.1` are where the page is served, `--no-browser` does not open it. |

**Mesh quality**

| Command | What it does |
|---|---|
| `check mesh` | Counts the issues. `--csv issues.csv` writes every one with its place. |
| `fix mesh [out]` | Fixes the obvious ones ([more](#fixing-the-obvious-ones-before-opening-the-viewer)). `--target 2`: the time step to reach, at a largest Courant number of `--cr` (0.5), or with `--model schism` at a smallest one (0.4). `--dem dem.tif`: match the channels, at a water level of `--level` (0). `--keep 30`: also changes that are routine rather than obvious (12). `--dry-run` only lists them. |
| `improve mesh out` | Many small trials, each kept only where the mesh gets better (*Hill climb*). `--ops flip_valence,direct_smooth`: with these operators only. `--rounds 4`. `--strategy first` keeps the first improvement, `best` the best of each round. `--max-patch-elems 50000`: the largest area worked on at once. |
| `apply mesh out operator` | One operator, such as `direct_smooth`, `regularize` or `delete_dangling`. `--param rounds=30` changes one of its settings (`list` shows them). |
| `channels mesh out` | Channels one element wide: `--method auto` refines those that join a large part of the mesh to the rest and deletes the others; or `refine`, `delete`. `--small 50`: the most elements that may go with a deleted one. |
| `list` | The operators with their settings, and the kinds of issues. |

**Depths and heights**

| Command | What it does |
|---|---|
| `interp mesh dem.tif out` | Depths from an elevation model. `--method linear` takes the value at each node, `ca` the mean of the cells around it, in a box `--N 1` elements wide. `--offset 0.3` is added to the model's values. `--min-depth` and `--max-depth` hold the depths between limits. `--ignore-overland` leaves out cells on land, `--fill` gives a node that is left without a depth that of the nearest node with one. `--depths`: the model holds depths, not elevations. `--dem-crs` and `--crs` (or `--utm`): the coordinate systems of the model and of the mesh. |
| `heights mesh points.xyz out` | Weir crests and node heights from a survey ([more](#crests-and-heights-from-points)). `--gap 500`: points farther apart than this are not joined. |

**Time step and channels**

| Command | What it does |
|---|---|
| `timestep mesh` | The largest time step, and the places that hold it down, `--most 10` of them. `--target 2 --fix better.14` mends them ([more](#making-the-mesh-allow-a-time-step)). `--model schism --target 100`: where the mesh is too coarse for that time step, and with `--fix` refined there, with depths from `--dem` ([more](#models-that-need-a-fine-enough-mesh-such-as-schism)). |
| `courant mesh out --dt 2` | Removes nodes until the Courant number is at most `--cr` (0.5), as OceanMesh2D does. `timestep --fix` changes less. |
| `conveyance mesh [table.csv]` | What the channels carry against `--dem dem.tif` ([more](#time-step-channels-and-report)). `--fix better.14` matches the mesh to them ([more](#matching-the-mesh-to-its-channels)). |
| `transect mesh table.csv` | A section along `--line "x,y x,y"`, the mesh against `--dem dem.tif`. `--level 0`: the water level. |

**Model input**

| Command | What it does |
|---|---|
| `bc mesh out` | Boundaries: ocean where the water is deeper than `--depth` (10 m), land elsewhere. |
| `bc-delete mesh [out]` | Lists the boundaries; with `--type island`, `--index 0 3` or `--all` it deletes them. `--all` keeps weirs unless `--weirs` is given. |
| `rivers mesh [fort.20]` | Lists the river boundaries; with `--flow table.csv --start 2026-01-01 --end 2026-02-01` it writes their discharge. `--columns 2,1`: which column is for which river. `--step 900`: seconds between values. |

Nodal attributes (fort.13) and run control (fort.15) are made in the viewer or from Python ([section 4](#4-python-and-how-generation-works)).

**Remesh and merge**

| Command | What it does |
|---|---|
| `patch mesh out --polygon area.csv` | Remeshes an area. `--mode fill` only fills empty space, `remesh` only replaces elements, `both` does both. `--size 200`: metres (else like the neighbours). `--allow-large`: more than 20,000 elements. |
| `merge parent nest1 [nest2 ...] out` | Puts finished meshes into another, each with a blend zone `--zone 3` (or `--gap`) elements wide, or `--zone-m 2000` metres. Nodes within `--lock 2` edges, or `--lock-m 5000` metres, are smoothed, `--smooth 6` times. `--grade 0.15`: how fast sizes change across the zone. |
| `project mesh out --to EPSG:5070` | Another coordinate system. `--from "utm 18N"`: the one it is in. |
| `renumber mesh out` | New node numbers, so that neighbours are close together. |

**Checks and reports**

| Command | What it does |
|---|---|
| `quality mesh report.html` | The quality report. `--dem dem.tif` adds the channels. `--title`, `--by` and `--note` go on the page, and `--draft` marks it as a draft. `--cr 0.5`: the largest Courant number, or with `--model schism` a smallest one of 0.4. |

**The program itself**

| Command | What it does |
|---|---|
| `cores` | Times a small job with 1, 2, 4, ... processor cores. `--larger`: a larger mesh, as large as suits this computer ([more](#using-several-processor-cores)). |
| `fastcopy dem.tif` | Makes a fast copy of a slow GeoTIFF, used from then on. |
| `recover [number out]` | Lists the copies of unsaved work, or writes the mesh of one: `recover 1 mesh.14`. |
| `report` | Packs a debug report to send when something went wrong: `--note "what I was doing"`, `--out report.zip`, `--sessions 3`. |

#### Options that several commands share

| Option | Where | What it does |
|---|---|---|
| `--dt 2` | `gui`, `check`, `fix`, `improve`, `apply`, `quality` | Time step in seconds: flags nodes with a Courant number above 0.5. |
| `--min-quality 0.3`, `--max-valence 8`, `--max-area-change 0.5`, `--max-slope` | `gui`, `check`, `fix`, `improve`, `apply` | What counts as an issue: elements below this quality, nodes with more neighbours, neighbouring elements that differ by more, and steeper depths (not checked unless given). |
| `--polygon area.csv`, `--bbox x0 y0 x1 y1`, `--issues` | `improve`, `apply` | Work only there: in an area, in a box, or around the issues. |
| `--rings 2` | `improve`, `apply`, `fix` | How many rings of nodes around it go along. |
| `--overwrite` | all that write a file | Replace a file that is there already. |

An `area.csv` has one corner in each row, `x,y`, in the mesh's own coordinates. A command ends with code 0 when it did what was asked and with another one when it did not (also when there was nothing to do, such as no narrow channels), so scripts can test for it.

### Crests and heights from points

A weir's row under *Inputs* takes one crest for its whole length. **Crests and heights from points** (under *Improve mesh*) takes them from a survey: a text file (.xyz, .txt, .csv) with x, y and height on every line along a
levee, road, dune or wall. Choose it there, or drop an .xyz file on the map.

- **Give them to** the **weir crests** (each node pair, and ADCIRC's external barriers), the **nodes on kept lines** (a ridge or road kept by a constraint), or **every node near the points** (for a mesh you opened; keep the
  distance small, so that only the nodes along the feature take them). The ground beside a weir never takes its crest.
- **The points may come in any order and any spacing.** They are joined to a line by themselves; points much farther apart than usual are not joined, and pairs beside such a gap keep the crest they had, and are counted.
- **Each takes** the height of the line beside it, or the mean, highest or lowest of the points along its own stretch, half way to the next nodes. A survey is much denser than the nodes: choose the lowest so as not to
  miss a dip where water would come over first, or the mean for the volume.
- **Coordinates, feet or metres, up or down, and a change of datum** are set there. The file has none of these in it, so check them: **Look first** draws the points, the places and the heights they would take, and changes nothing.
- **Hold crests above the ground**: a model such as ADCIRC expects a crest above the ground on both sides. This needs the depths.
- **Set them again** (ticked) keeps the file with the project: a new mesh, or new depths, take the heights again by themselves, also with `oceanmeshstudio build`.

```
oceanmeshstudio heights fort.14 levee.xyz out.14 [--to weirs|lines|nodes] [--within 30] [--take at|mean|highest|lowest]
                        [--crs EPSG:26915] [--units m|ft|usft] [--down] [--add 0.12] [--clear 0.1] [--dry]
```

In Python: `heights.set_heights(mesh, heights.read_xyz("levee.xyz"), to="weirs")`.

### Time step, channels and report

These tools show what a mesh gives a model run: the time step it allows, the flow its channels carry, and a report of both. All of them are in the command line and in Python too.

**Channel conveyance** (*Improve mesh*, *Time step and channels*) compares every channel of the mesh with the elevation models.

![The channels of the sample harbor: the creek's entrance is too narrow for the elements and loses up to half of its conveyance](channels.png)

- **Cross-sections are placed by themselves**, from bank to bank, wherever the water has two opposite banks no farther apart than the width you give (2 km), the narrowest places first. Or choose lines you
  have, such as thalwegs, and the sections go square across them; that is the way for a dredged channel in open water, which has no banks of its own.
- **Conveyance** is what the flow is proportional to for a given slope and roughness: the depth to the power 5/3, summed over the width (Manning). It drops faster than the area when a channel becomes
  shallower and wider, which is what elements too coarse for it do. Red sections lose more than the limit (20%), orange ones more than half of it, violet ones gain.
- **The list** starts with the worst. A click goes there and draws the transect, so you see what is missing. The number of elements across is usually the reason: with fewer than about three, a channel cannot keep its shape.
- **In the sample harbor** the creek in the east is some 80 m wide and the smallest element 50 m, so little more than one element fits across. With 25 m on the harbor nest's card three fit, and no section loses more than 20% (21,600 nodes instead of 10,900).
- The banks are looked for on a grid of at most 4 million cells, no finer than the elevation model. Channels narrower than about three cells are not seen: for a large mesh, look in the part in view or a drawn area.
- **Save table&hellip;** writes the numbers (.csv) or the sections as lines with the numbers (.geojson, .shp).

**What to do about a flagged channel:** build with smaller elements there, or [match the mesh to it](#matching-the-mesh-to-its-channels), which changes a few depths and leaves the rest of the mesh alone.

**Time step and Courant number** (*Improve mesh*) takes the time step of the run and the largest Courant number, and checks the mesh with them. It also shows the largest time step the mesh allows for that Courant number (0.5 unless you change it), and which places hold it down: a short edge in deep water, often only a handful of them.

- **The table** says how many nodes have to be fixed for a larger time step. If a few do, fix them; if it takes thousands, larger elements in the size function are the better way. Click a time step to aim for it.
- **Aim for** a time step, and the list shows every place in its way, with the edge there and the length that would do. Rings mark them on the map.
- **Look at the places**, or a click on one in the list, shows what would mend it: see [Making the mesh allow a time step](#making-the-mesh-allow-a-time-step). **Fix all of them** does it for the whole list.
- **Use 3 s as the time step** (with the number you aim for) sets it for the run's check.
- **Colour the mesh by it** shows it everywhere: red is below what you aim for, yellow just that, green twice that.
- **Remove nodes to reach it** only takes nodes off the short edges, a few rounds of it, because the smoothing after one can shorten an edge again. The three rings of nodes round a removed one are smoothed, and nothing beyond them moves. Shorelines, weirs and other
  kept lines stay. It is the quick way for a mesh that is too fine as a whole. It says what is left, and Ctrl+Z takes it back.
- Depths under 1 m count as 1 m, as in the Courant check. What a model really allows depends on its scheme as well: treat the number as a guide.

**Quality report** (there too, and under *File*) writes one page to keep with the mesh, or to send to someone who has to rely on it.

![The top of a quality report](report.png)

- It holds the numbers, pictures of the depths, sizes and quality, histograms, every check with its limit, the boundaries, the time step, the channels, and how the mesh was made: nests, sizes, data files with their resolution, and
  the steps since. The settings are those the mesh was generated with, even if the form has changed since. A mesh opened from a file, or generated before this version, has none recorded, and the report says so.
- Title, *prepared by* and a note are yours to fill in. *Mark it as a draft* is off unless you tick it.
- It is a single .html file with everything in it: it opens in any browser, needs no connection, and prints to PDF from there.

```
oceanmeshstudio conveyance fort.14 channels.csv --dem dem.tif [--lines thalwegs.shp] [--box W S E N] [--level 0] [--widest 2000] [--limit 20]
oceanmeshstudio timestep   fort.14 [--cr 0.5] [--target 2] [--fix better.14 [--by move,flip,remove,bed] [--shallower 20] [--quality 0.3] [--keep-shoreline]] [--mend better.14]
oceanmeshstudio quality    fort.14 report.html [--dem dem.tif] [--title "..."] [--by "..."] [--note "..."] [--draft] [--dt 2]
```

On a mesh of 2.4 million nodes the channels take 6 seconds, the time step 2 and the report 27 (2 cores). On one of 1.1 million, matching 162 flagged sections in 89 channels took 21 seconds.

In Python: `conveyance.check(mesh, [dem])`, `timestep.steps(mesh)` and `timestep.mend(mesh, dt)`, and `quality_report.write(mesh, "report.html", dems=[dem])`.

### Matching the mesh to its channels

A flagged channel often needs only a small change of depths, or a node or two, to carry its flow again. That is done here for one channel at a time, with its surroundings in view, or for all of them.

1. Interpolate the depths, then press **Check the channels** (*Improve mesh*, *Channel conveyance*).
2. Press **Look at the channels**, or click one in the list. The map goes to it and shows what it would become. Nothing in the mesh has changed yet.
3. Adjust what you like: the outline, the reach, the slider, the limits, or a depth.
4. **Apply** puts it into the mesh and goes on to the next channel, **Skip** leaves this one as it is.

![The mouth of the sample harbor's creek opened: its region, how much deeper each part would get, the bed along the channel, and a cross-section before and after](channel_view.png)

#### What is worked out

- **The region** is the water from bank to bank, going on for two channel widths past the flagged part at each end. Drag a corner or a side of its outline to change it; Alt-click takes a corner out;
  **reach** makes it go on farther.
- **The surface.** The depths of all wet nodes in the region are worked out together. The mesh's surface follows every cell of the elevation model there, not only those under its nodes; the cross-sections carry what they
  should; and the change is smooth and fades out towards the ends of the region. Banks, land and weirs keep their elevation. The slider weighs the bed against the flow. The two mostly agree, so it makes a small difference.
- **Nodes.** Where no node lies in the channel no depth can open it: a side across it gets a node at the deepest place under it. Nodes that are there never move.

#### What you see and can adjust

- **On the map**, blue gets deeper and brown shallower, with the new elements drawn. Click a cross-section to see it. The head of a creek, where less than a twentieth of the usual flow is left, is not counted.
- **The plots** show the elevation model, the mesh now and the mesh as proposed, along the channel and across it. Drag the green line to set a depth yourself; a double click on its square takes that back.
- **Depth limit**: no node goes deeper than 1.25 times the deepest water in its elements. With few nodes a channel is pointed, and has to be a little deeper than the real one to carry the same.
- **Keep the time step** (ticked): nothing may lower the largest time step the mesh allows. The line at the top says when that holds a channel back. Untick it to see what more would do, and what it costs.
- **Ctrl+Z** takes an applied channel back. **Match all of them** does every flagged channel with the settings of the view, without looking.
- **In the sample harbor**, with **Match all of them**, all four flagged sections come back within the limit. 85 nodes get deeper, typically by about 0.2 m and by 0.6 m at most, no node is added and the time step stays.

#### When the elevation model is wrong

A road over a culvert, a bridge that was left in, or a gap in the soundings can close a channel that is open. The check marks such places with a question mark: dry ground of up to 200 m
across a channel, or a place that carries less than 35% of what the channel does on both sides of it. In the channel's view you choose:

- **Open it**, as wide and deep as you say (proposed: what the channel carries on both sides). This lays a channel over the elevation models; the file is never changed. Depths interpolated later have it too.
- **Leave it as it is.** The mesh is matched to the elevation model as it is there, but never made to carry less than it does now.
- **The model is right**: the place is not doubted again.

A levee, a spit or a pond beside a river is not taken for a closed channel.

#### With new depths

Interpolating the depths again would undo all this. So the regions you applied, with your settings, are matched again whenever the mesh takes its depths, also with `oceanmeshstudio build`.
They are listed under the check, with the corrections of the elevation model, and each can be taken off the list there. All of it is kept in the project.

#### How well it does, and what it cannot do

On made-up winding rivers, in meshes that knew nothing of them, the typical error of the conveyance was measured on cross-sections other than those that were matched:

| | Before | Time step kept | Any time step |
|---|---|---|---|
| River 80 m wide, 120 m elements | 74% | 35% | 8% |
| River 200 m wide, 150 m elements | 40% | 16% | 6% |

- **Where the elements are wider than the channel**, it takes nodes in the channel, and so shorter sides. With the time step kept much of the loss then stays. Smaller elements from the start serve such a channel better.
- **The match holds for the water level of the check** (0 m unless you change it). Over the banks, a flood follows the elevations as before.
- **Closures that are missed**: one right beside a loop that joins both sides elsewhere, and one that crosses the channel at a slant.

#### From the command line and Python

```
oceanmeshstudio conveyance fort.14 --dem dem.tif --fix better.14 [--open] [--flow 0.7] [--deepest 1.25] [--depths-only] [--step 0]
```

`--open` first opens the channel wherever the elevation model seems to close it: read the places it lists. `--depths-only` adds no nodes. `--step` gives the time step to keep, in seconds (0: any).

```python
from oceanmeshstudio import read_mesh, load_layer, conveyance
from oceanmeshstudio.carry import carry, regions, fit
m, dems = read_mesh("fort.14"), [load_layer("dem.tif")]
C = conveyance.check(m, dems)             # C.doubts: where the elevation model seems wrong
r = carry(m, dems, C)                     # every flagged channel: r.mesh, r.info["message"], r.info["left"]
F = fit(m, dems, regions(C, dems)[0])     # or one: F.before, F.after, and F.put(m) gives the mesh with it
```

### Making the mesh allow a time step

A short edge in deep water holds the time step of the whole run down. It often takes only a few nodes moved a little to mend it. That is done here for one place at a time, with its surroundings in view, or for all of them.

1. Interpolate the depths, open **Time step and Courant number** (*Improve mesh*) and say what you **aim for**.
2. Press **Look at the places**, or click one in the list. The map goes to it and shows what would change. Nothing in the mesh has changed yet.
3. Adjust what you like: the outline, the reach, what may be done, or the limits.
4. **Apply** puts it into the mesh and goes on to the next place, **Skip** leaves this one as it is. **Fix all of them** does every place with the settings you see there.

![A place in the sample harbor that holds the time step down: the nodes that would move, the time step each element would allow, and the bed before and after](step_view.png)

From the walkthrough of the issues, **Fix the time step here** opens the same view at a place that is over the limit of the Courant check, with the time step and the limit of that check.

#### What may be done, in this order

- **Move nodes** apart, no farther than it takes, and not more than half an edge from where they were unless nothing else helps. Shorelines, weirs, kept lines and fixed nodes stay.
- **Flip edges**: a short edge between two elements gives way to the other diagonal.
- **Remove nodes**: a short edge closes up. On a shoreline only where it turns less than 25 degrees, and not at all without *on the shoreline too*.
- **Make the bed shallower**, off until you tick it, and only for what the others leave: the time step a place allows grows as the water gets shallower. To change the bed alone, untick the other three.

Each is tried only where the ones before it are not enough. *Quality at least* (0.3) is the worst that an element may become; where one was worse to begin with, it gets no worse than that.

#### What the bed gets

- A node over a short edge comes up just as far as the time step needs, but no more than the limit (20% of its depth). The change fades out over a distance you can set, twice the usual edge there to begin with.
- Under 1 m of water nothing is gained: the check counts less as 1 m.
- If the limit keeps one node from reaching the time step, the others come up only as far as helps with that one. Where that gains less than 0.5%, the bed is left alone.
- **Interpolating the depths again takes the change away**: do this last, or once more afterwards. Moved and removed nodes stay as they are.

#### What to look at before applying

- **The colours**: red elements are still below the time step, yellow ones just reach it, green ones have room to spare. Hold the button *as it is*, or V, to see the mesh now.
- **What the channel carries**: its cross-sections before and after, against the mesh as it is now. Fewer or shifted nodes can cost flow too, not only a shallower bed. After a change of the mesh, [match the channel again](#matching-the-mesh-to-its-channels): that keeps the time step.
  After a change of the bed there is nothing to match, since the flow would need the depth that was taken away. The view also says when you had matched a channel there.
- **Not reached** comes with the reason: both ends of the edge on the shoreline or on a kept line, elements that would get worse than allowed, the limit of the bed, or too many short edges for small changes. The last one wants larger elements: remesh the area,
  or limit the time step when the mesh sizes are built.

#### What stays as it was

Nodes outside the outline keep their place, their depth and their elements. Nodes that moved take their depth, and the nodal attributes, from the mesh as it was and not from the elevation model, so depths matched to a channel go along. Each place is one step of Undo.

```
oceanmeshstudio timestep fort.14 --target 2 --fix better.14                          # moving, flipping, removing
oceanmeshstudio timestep fort.14 --target 2 --fix better.14 --by move,flip,bed --shallower 15
```

In Python: `stepfix.fix_all(mesh, 2.0)`, or one place at a time with `stepfix.fit(mesh, stepfix.outline_of(mesh, nodes), 2.0)`; see `stepfix.py`.

### Models that need a fine enough mesh, such as SCHISM

ADCIRC (Advanced Circulation model) needs a Courant number *below* a limit: elements may not be too small for its time step. Models with an Eulerian-Lagrangian scheme, which follow the water back along its path, need one *above* a limit: every time step blurs the flow a little, so elements may not
be too large for it. SCHISM (Semi-implicit Cross-scale Hydroscience Integrated System Model) is one, and its manual asks for more than 0.4.

**Say what the mesh is for**, at the top of *Time step and Courant number* (*Improve mesh*). It is ADCIRC unless you change it, and then nothing in this section applies. For SCHISM:

1. Give the **time step** of the run and press **Check the mesh**. The Courant number beside it is now the smallest one, 0.4. SCHISM's manual names 100 to 400 s for runs without density differences, and 100 to 200 s with them.
2. The list shows where the mesh is too coarse for it, worst first, with the longest side there, how long it may be, and about how many nodes refining adds. A click goes there.
3. **Refine** does one place, **Refine all of them** the whole list. Ctrl+Z takes it back.

The issue check, the markers, the walkthrough (**Refine here**) and the quality report then look for elements that are too coarse, instead of a Courant number that is too large.

#### How it refines

- In rounds: the sides that are too long are halved, the longest of each element first, and the mesh round them is evened out. Then it is measured again, until nothing is too coarse.
- So a place that is a little too coarse gets few nodes, and one that is far too coarse gets finer step by step. Sides end up at about 0.7 of the longest allowed.
- New nodes on a shoreline lie on its sides: its shape does not change, and it gets no more detail. Weirs are not split; what stays too coarse on them is listed.
- New nodes take their depth from the elevation models, if the mesh has any and you leave that ticked. Otherwise it is halfway between the ends of the side.
- A mesh that would grow to more than 10 times its nodes is left alone, and it says so. Take a longer time step, or build the mesh with this limit.

#### What is measured

Courant number = time step &times; &radic;(g&middot;h) / length of the side, with the depth in the middle of the side. The longest side of an element, against the water it lies in, decides. As in the manual's table of the largest elements, the speed of the water is left out. Water under 0.1 m, and dry land, count as 0.1 m, as the manual
advises: at 100 s that allows sides of about 250 m. The manual lets small patches pass that are a little too coarse, above all in shallow water; here they are listed all the same, and you decide.

#### When building a mesh, and on the command line

In *Mesh size*, under **Courant number**, choose what the mesh is for and give the time step in seconds. For SCHISM the **smallest Courant number** can be set too (0.4 when empty). An older project that has one for ADCIRC still shows it and builds as before. Sizes are then held small enough, down to the nest's smallest size, h0. If h0 itself is too large for the shallowest water, a note says so. A few elements still come out longer than asked: refine those afterwards.

```
oceanmeshstudio timestep fort.14 --model schism --target 100                                 # where it is too coarse for 100 s
oceanmeshstudio timestep fort.14 --model schism --target 100 --fix finer.14 --dem dem.tif    # and refined there
oceanmeshstudio fix fort.14 better.14 --model schism --target 100 --dem dem.tif              # quality, then this, then the channels
oceanmeshstudio build harbor.om2c --fix --model schism --target 100
```

`--cr` gives another limit; the manual says 0.2 may do for tsunamis. In Python: `coarse.refine(mesh, 100.0, dems=[...])`, and `coarse.sizes(mesh).places(100.0)` for the list; see `coarse.py`.

### Fixing the obvious ones before opening the viewer

`oceanmeshstudio fix` does on the command line what needs no person, writes the mesh, and leaves the rest to you. The viewer then shows on the map what was done and what is left.

```
oceanmeshstudio fix fort.14 better.14                                   # element quality only
oceanmeshstudio fix fort.14 better.14 --target 2 --dem dem.tif          # quality, then the time step, then the channels
oceanmeshstudio fix fort.14 --target 2 --dem dem.tif --dry-run          # only list what would be done; writes nothing
oceanmeshstudio build harbor.om2c --fix --target 2                      # a project built and fixed in one go, with its own elevation models
oceanmeshstudio gui better.14                                           # see what was done
```

The steps come in this order, because raising the quality and mending the time step both move nodes in and out of channels. The channels come last, and matching them keeps the time step.

| Step | What is changed | What is left for you |
|---|---|---|
| Quality | as *Fix the obvious ones* in the viewer (`--keep`, 12% unless you change it) | changes that likely need a look, such as those that touch the shoreline |
| Time step, with `--target` | nodes moved, edges flipped, nodes removed ([how](#making-the-mesh-allow-a-time-step)) | places where only the shoreline or the bed could give way |
| The same, with `--model schism` | elements too coarse for the time step refined ([how](#models-that-need-a-fine-enough-mesh-such-as-schism)) | weirs, and a mesh that would grow too much |
| Channels, with `--dem` | depths matched, nodes added where they are needed ([how](#matching-the-mesh-to-its-channels)) | places where the elevation model itself seems wrong, and what could not be matched |

- The mesh you started from is never changed: the result is a new file.
- When more than a fifth of the nodes are in the way of the time step, that step changes nothing and says so. Such a mesh wants larger elements, or a smaller target.
- The time step and the channels can leave a few more warnings about neighbouring elements of different size than there were after the first step. The numbers before and after are printed, and the viewer marks them as usual.

#### What you see in the viewer

![A mesh fixed on the command line: signs for what was changed and what was left, and one place opened with its edges as they were](done_view.png)

When the mesh is opened, a message says how many places were fixed and how many are left. The layer **Done on the command line** (*Layers*, under the mesh) shows them:

- **Blue circle**: quality. **Orange triangle**: time step. **Teal diamond**: channel.
- **Filled**: changed. **Hollow**: left for you. Signs that would lie over each other are drawn as one, with their number; a click goes closer.
- **Click a filled sign** for what was done and why, the numbers before and after, and the edges as they were (dashed).
- **Click a hollow one** for the reason, and to open the tool for it at that place: the walkthrough, *Time step and Courant number* or the channel view. For a channel, add the elevation model first.
- **It is fine as it is** takes a sign off. Signs of quality and time step go by themselves once nothing is in the way there any more.
- The arrows in the layer step through one kind; its ticks hide it.

A single change cannot be taken back in the viewer. To do without one, start again from the mesh as it was.

This is kept beside the mesh, in `better.14.changes.json`: copy it along with the mesh. It holds the command as you typed it, with the paths in it. `timestep --fix` and `conveyance --fix` write it too, and go on from what is there. Saving the mesh in the viewer keeps
it. If another program has changed the mesh since, the layer says that places may not match any more.

In Python: `mesh, done = obvious.fix(mesh, target=2.0, dems=[...])`, then `done.save("better.14")` after writing the mesh; see `obvious.py` and `changes.py`.

### Building a project without the viewer

`oceanmeshstudio build harbor.om2c` makes the mesh a saved project describes: domain, sizes, constraint sets, mesh, then depths from its elevation models and
ocean, land and island boundaries. For resolution studies, long runs overnight, and builds that anyone can repeat.

```
oceanmeshstudio build harbor.om2c                              # writes the mesh beside the project; an earlier one is never replaced
oceanmeshstudio build harbor.om2c fine.14 --set harbor.h0=30   # one nest finer, for this run only
oceanmeshstudio build harbor.om2c half.14 --scale 0.5          # every element size halved
oceanmeshstudio build harbor.om2c --scale 0.5 --estimate       # only: about how many nodes?
```

* **It is the viewer's mesh.** The same nodes and elements as *Generate mesh* gives with the same settings, on any number of processor cores.
* **`--set nest.key=value`** changes a setting without touching the project, as often as you like. The nest is its name, its number or `all`. Keys are the names on the page: `h0`, `max_el`, `max_el_land`, `max_el_ns`, `g`, `dis`, `fs`, `wl`,
  `slp`, `ch`, `dt`, `cr_max`, `bounds`, `narrow`, `min_area`, `enabled` and so on; giving `fs`, `wl`, `slp`, `ch` or `dis` a value switches that function on, 0 switches it off. For the generation: `itmax`,
  `quality`, `clean`, `even`, `start` (`front` or `random`), `lines` (`share` or `apart`: constraint lines that meet) and `lost` (0.5: stop when more than this share of the constraints is lost). A wrong name is answered with the right ones.
* **What is wrong is said first:** a data file that is not found, a setting that does not exist, an output that is there already (`--overwrite` replaces it).
* **Left out:** `--no-depths`, `--no-boundaries`. Nodal attributes, river discharge and hand edits of a mesh are not made again.
* **Constraint sets edited by hand** are used as they are, unless sizes are changed: then they are made again without the edits, and it says so.
* **A project saved before this version** has to be opened and saved once. The command ends with code 1 when no mesh was written.

In Python: `build_project("harbor.om2c", "fine.14", {"harbor.h0": 30})` gives the path, the number of nodes, the mean quality, the issues and the mesh.

## 4. Python, and how generation works

[How OceanMeshStudio makes a mesh](MESHING.md) explains the method with pictures: rows of points, forces, the signed distance and the whole way from data to model files. This section has the details.

```python
from oceanmeshstudio import Nest, Domain, SizeOptions, build_size, generate, load_layer, make_bc, write_mesh

shore, outline, dem = load_layer("shoreline.shp"), load_layer("domain.shp"), load_layer("dem.tif")
D = Domain([
    Nest("outer", outline=outline.parts, shorelines=[shore], h0=1000, size=SizeOptions(dis=0.15, max_el=2e4)),
    Nest("bay", outline=[bay_ring], shorelines=[shore], dems=[dem], h0=100,
         size=SizeOptions(dis=0, fs=3, wl=30, slp=15, fl=-1, max_el=[[2000, -1e9, -20], [800, -20, 10]],
                          g=0.15, dt=0, cr=(0, 0.7)),
         weirs=[(weir_layer, 2.5, 50.0, 100.0)], constraints=[levee_layer]),
], invert=False)
S = build_size(D)          # around the nests: rate=0.1 or width=5000 for all, or Nest(..., transition={"rate": 0.1}) for one
mesh = generate(D, S, itmax=100, qual_tol=0.85)
mesh, counts = make_bc(mesh, method="domain", domain=D)
write_mesh("fort.14", mesh)
```

**How the points are placed.** In short (the [full description](MESHING.md) has the pictures and measurements; *h* is the size asked for at a place, *d* the signed distance to the
boundary, negative in the water):

1. **Boundary nodes.** Every shoreline and outline gets nodes one *h* apart. Corners of more than 40 degrees keep a node; nodes nearer than 0.8 *h* on one shore are thinned. Nodes of
   constraint lines and weirs are there already and stay.
2. **The front.** The points are triangulated. An element is finished when its circumradius times &radic;3 is at most 1.35 *h*. Over each edge between a finished and an unfinished element, and over every edge
   of the shoreline and the constraint lines, a point is proposed at the height of an equilateral triangle, no farther than the centre of the circle through the unfinished one. It is
   refused where *d* > &minus;0.45 *h*, nearer than 0.72 *h* to another point, or inside the circle over a constraint edge. The others go into the triangulation, which is
   repaired by edge flips. This is repeated until nothing fits.
3. **The forces** (next paragraphs) run until the quality reaches the target or stops rising, usually 10 to 30 iterations. A node with *d* > 0 is put back on the boundary.
4. **Evening out the connections**, which after a front makes no edge shorter than 0.75 *h*.
5. **The worst elements**: corners held by a single element are opened, and areas round angles under 30 degrees improved.

`generate(D, S, init="random")` starts from random points instead, as before version 2.0.

Sizing follows Roberts et al. (2019): the smallest of the chosen functions, then the nearshore cap,
h &ge; h0, max_el and elevation bounds, then gradation, then the Courant number limit.

**High-fidelity constraints.** As OceanMesh2D's high-fidelity meshing (pull request 339): each constraint line or
polygon is resampled at the local size (a 1-D mesh of the feature), the graph is cleaned (`build_constraints`:
points too close to the boundary and short pieces; lines that meet share nodes, or with `meeting="apart"` the shorter
one gives way within the collar of the other), the points are fixed during generation, and after the last triangulation any
constraint segment that is not an edge is recovered by edge flips (Sloan's algorithm, `recover_edges`), which
makes the result a constrained Delaunay-like triangulation with every kept segment as an edge. Improvement never
flips an edge between two fixed nodes, so the constraints stay through cleaning (the log reports how many
constraint edges are in the final mesh). A line that ends near the shoreline stops 0.85 of an element before it, so that an element fits in between.
A million constraint points were kept in a mesh of 3.2 million nodes, made in 13 minutes on 2 cores ([measured](MESHING.md)).

**Over land.** *Over land* on a nest's card says how far the mesh goes up the land:

- **Up to an elevation.** Ground below it is meshed where water can reach it, as if filling a bathtub: from the open water (the largest water of the shoreline) and from both sides of every weir the flood spreads from
  one grid cell (h0/2) to the next over water and ground below that elevation. Low ground behind higher ground stays out, and so do lakes it does not reach; the log gives their area. A finer nest is filled from
  the coarser one along its edge. Where water also gets in by a way the elevation model does not show (a culvert, a gate, ground behind a levee that is in the model), click **Add a seed for the flood&hellip;**
  and then the map. A levee in the elevation model as high as the floodplain keeps the ground behind it out, unless it is given as a weir or has a seed behind it.
- **Inside a boundary you have drawn already.** Load it with *Add data&hellip;*, leave its role at *not used*, and choose it here (it becomes a **floodplain**). It is a closed area; what lies in it is meshed besides the
  water, holes in it stay out, and its seaward side can lie anywhere in the water. An open line is closed straight across when that stays on the water. It needs no elevation model.

**Sizes go by the shoreline either way**, not by the edge of the mesh on land: distance and feature size are measured from the shoreline, so elements grow inland too. (Before version 1.8 the contour counted as a shoreline
and was refined; to refine along it all the same, give it as a *feature*.) **Largest over land** (on the card and under *Mesh size*, `max_el_land`) holds them there: 150 m to begin with, much finer than at sea, so that roads,
ridges and channels that guide a flood are seen. Land is what lies inside the shoreline or above 0 m; give *land starts at elevation* (`land_from`) to start it higher. For more bands of elevation use *size bounds by elevation*.
To keep the shoreline as element edges, make it a constraint too.

**Weirs.** As OceanMesh2D, a weir is an internal boundary, a thin artificial island: nodes in pairs on its two faces, the
weir's *width* apart (h0/2 unless given), and one node at each tip (a knife edge), *spacing* apart along the crest line
(h0 unless given). No element lies between the faces at any width: they are cut out of the domain exactly, however much
thinner than a grid cell (before version 1.6 a weir narrower than h0/2 was filled with elements; meshes made with such
weirs should be made again). Every edge of the outline is kept as an element edge, through cleaning and later
improvement, sizes near the weir follow its spacing, and the pairs are written as type 24 boundaries with the crest
height. The log gives the face edges present and the elements inside (0) for each weir. A constraint line that meets a
weir is cut back from it. To change a weir, edit its crest line (*Edit points*) and build the domain again.

*Build domain* checks the weirs and lists them under *Nests and domain*, with their problems ringed on the map. Errors
stop generation: a weir that crosses another or comes within one spacing of it, crosses itself, the shoreline or a
nest's edge, lies outside the water, is shorter than three spacings, or bends so sharply that its faces fold over. For a
crossing, **Suggested fix** shows the weir cut back so that it is clear by one spacing (green: kept, red: removed) and
changes the line only when accepted; Ctrl+Z in *Edit points* undoes it. Water can pass through the gap this leaves, so
check that it is what the model needs. Weirs that share a node are not supported yet.

**What makes generation fast without CGAL.** OceanMesh2D evaluates the signed distance with k-d tree searches
and point-in-polygon tests at every point on every iteration. Here each nest keeps the signed distance on a
grid of h0/2 cells: its water mask is filled by scan lines and turned into distances by a Euclidean distance
transform. A point then costs one bilinear lookup; only points within about two cells of the boundary get the
exact distance to the boundary segments, with the side taken from the segments' pseudo-normals. Gradation is
two raster sweeps whose step along each row is a running minimum, so its cost does not depend on how far sizes
spread (12 million cells in 1.2 s, within 2 % of the exact cone). Forces are summed with `bincount`, bars come
from the triangulation's neighbour table without sorting, points are kept in Z-curve order, and, as in the paper,
long bars are split and short ones collapsed every 10 iterations and the loop stops once mean &minus; 3&sigma; of
quality reaches 0.85 (the default target; 0.75 before 1.5).

**The triangulation is kept, not rebuilt.** DistMesh rebuilds the Delaunay triangulation whenever points have moved
far enough, which is nearly every iteration. Here the triangulation and its neighbour table are kept and repaired
by Lawson edge flips (an edge flips when the opposite vertex lies inside the other triangle's circumcircle), in
batches of flips that share no triangle; after the first batch only the edges next to the last flips are checked,
and the neighbour table is patched locally, so a repair costs about as much as the number of flips (about a
tenth of a Qhull rebuild). A move that would turn a triangle inside out goes half way (the flips then let the
point continue on the next step); if more than a few points would, the triangulation is rebuilt once with Qhull.
The density control every 10 iterations is done on the kept triangulation too: short bars are merged (a free
point collapsed onto its neighbour where no triangle would invert) and long bars split at their midpoints, then
flips restore the Delaunay property, so Qhull runs only at the start and when many points would invert at once.
The force step is DistMesh's 0.2 (OceanMesh2D uses 0.1). From points laid in rows about 10 to 20 iterations are enough
(from random points 70 to 100); the triangles' inside test is repeated only for triangles changed by flips or touching the
boundary, and the signed distance only for points within three sizes of the boundary.
Tests check that the kept triangulation is locally Delaunay everywhere and matches Qhull away from the hull.

**Interpolation.** `method="linear"`, the default since version 1.6 (it was cell averaging before; pass `method="ca"` or
`--method ca` to get the earlier results), is bilinear interpolation; cells without data are left out of the
weights. `method="ca"` is OceanMesh2D's GridData cell averaging, and works as follows:

* For each node, it builds the box that symmetrically encloses the centres of the node's elements.
* That box is scaled by the stencil factor N about the node.
* The result is the mean of every grid cell whose centre falls in the box; cells without data are ignored.
* A box smaller than a cell uses the cell under the node.

The boxes are built in the grid's own coordinates, so a UTM elevation model works under a longitude/latitude
mesh. Summed-area tables make each node's average cost the same whatever the box size, and the grid is read in
row bands to bound memory. Further options:

* `elevation`: whether grid values are elevations, positive up (the default), or depths;
* `offset`: added to grid values, for example a vertical datum shift;
* `min_depth` and `max_depth`;
* `ignore_overland` (OceanMesh2D `ignoreOL`);
* `fill="inside"`: nearest-node filling inside the grid.

Depth is stored positive down, as in ADCIRC. Tests check the cell averages against a brute-force computation
(agreement to 1e-4 m) and bilinear interpolation against an analytic field.

**Coordinate systems.** Built in (numpy only): geographic (WGS84, NAD83, NAD83(2011)), UTM (EPSG 326xx, 327xx,
269xx, and 6330–6348 for NAD83(2011)), Web Mercator, World Mercator (EPSG:3395), the Albers systems for the
conterminous US, Alaska and Australia (EPSG:5070, 6350, 3338, 6393, 3577, 9473), the polar stereographic
systems (EPSG:3031, 3413, 3976, 3995, and the universal polar stereographic 32661 and 32761), ADCIRC's CPP
projection (`cpp lon0 lat0`: x = R (lon - lon0) cos lat0, y = R lat, R = 6378206.4 m), and any transverse
Mercator, Lambert conformal conic, Albers, polar stereographic or Mercator defined in a `.prj` / WKT. These
cover most US state planes in metres or US survey feet. The formulas are checked against Snyder's (1987)
worked examples. When **pyproj** is installed, every other EPSG code or WKT definition works too, through it.
Without pyproj, NAD83 is treated as WGS84; they differ by about 1 to 2 metres.

**Nodal attributes (fort.13).** Under *Nodal attributes* in Improve mesh, each ADCIRC nodal attribute that
OceanMesh2D makes can be set: Manning's n, the quadratic friction coefficient, the surface canopy coefficient,
the directional wind roughness (`surface_directional_effective_roughness_length`), tau0
(`primitive_weighting_in_continuity_equation`), eddy viscosity, surface submergence state, initial river
elevation, advection state, subgrid barrier, elemental slope limiter, sea surface height above geoid and
internal tide friction. *Set by* one value everywhere; inside or outside polygons (the area drawn with
*Select an area*, or any polygon layer); a raster's values; OceanMesh2D's Calc_tau0 (0.03 where nodes are
within 2 km of each other, beyond that 0.02 in water up to 10 m deep and 0.005 deeper); or land cover.
Land cover gives Manning's n and the canopy coefficient (the table's values averaged over the pixels within
half of each node's mean edge length, as OceanMesh2D's cell averaging) and the directional wind roughness.
The roughness follows ADCIRCModules (Z. Cobell): for each node, land-cover pixels within 10 km, Gaussian
weights with sigma 6 km, in twelve 30-degree upwind sectors, the first for wind blowing to the east and then
counter-clockwise. It is computed as twelve FFT correlations on the land cover averaged to a working cell
(90 m by default) and matches a direct copy of ADCIRCModules' loop to 1e-6 at the native cell size.
Built-in tables: NLCD and C-CAP (Manning's n and canopy from OceanMesh2D's tables, roughness from SMS's
Directional Roughness Tool tables) and ESA WorldCover (global; carried over from the closest NLCD class, so a
starting point to adjust). Any other land cover works with a text table: one row per class with Manning's n,
canopy (0 or 1), roughness z0 in metres and a name, plus a `default` row. The chosen table is shown under
*Lookup table*: every class with its name, Manning's n, canopy and z0, and the default row used for classes not
listed and for cells without data. Any value can be edited there (the column of the attribute being set is
shaded); *Apply* uses the table as shown, marked *(edited)*; *Reset* goes back to the file, and *Save table
as&hellip;* writes it as a table file to use again or for another region. Each attribute's **default** is shown
under its name and can be changed (*Set*, *Reset*): it is the value *one value everywhere* uses, the value nodes
get where nothing else sets them, and, once set, the default written to fort.13. Attributes follow the mesh through
every edit and can be undone; *show* colours the mesh by one. *Read fort.13* puts a file's attributes on the
mesh; *Write fort.13* writes them all, each with the default you set or else its most common value as the
default.

**Run control (fort.15).** *Run control* in Improve mesh writes a fort.15 the way OceanMesh2D's Make_f15 and
writefort15 do: Make_f15's defaults, the run's start, end (RNDAY) and time step, the nodal attributes on the
mesh as the NWP names (TAU0 = -3 when tau0 is one of them), and for the chosen constituents (`major8`, or names
such as `M2 S2 K1 O1`) the tidal potential and the harmonic analysis. Nodal factors and equilibrium arguments
follow UTide (Codiga 2011, from t_tide) with UTide's constituent constants, as OceanMesh2D's tide_fac: the
nodal factor and correction averaged over the run, the astronomical argument at its start; they agree with
TideFac (Z. Cobell) to 0.001 degrees. Given a TPXO file, the open boundaries are forced with each
constituent's amplitude and phase, interpolated from the model's wet points near the boundary (a single file
with every constituent, or atlas files named with `**` for the constituent, as in OceanMesh2D). Anything else
(stations, output intervals) is edited in the file. Tidal and wind forcing require a geographic mesh; project
the mesh to longitude/latitude before writing its fort.14 and fort.15.

**River discharge (fort.20).** Mark each river's stretch of the mesh edge as *River* under *Boundaries* (type 22), then
give it a discharge under *River discharge*, in cubic metres per second, positive into the mesh: a constant, a series
typed as `date, discharge` lines, or a table read from a file and matched to the rivers by name or by hand. Tables have
one row per time, either in OceanMesh2D's layout (`year,month,day,hour,minute,second,flow,flow...`, where a year or
month left empty repeats the row above) or as `2026-01-31 06:00,flow,flow...`; a heading row gives the names. Times are
Coordinated Universal Time unless a date carries an offset. Missing values are filled between their neighbours, and the
message says how many.

As OceanMesh2D's Make_f20_volume_flow, the discharge is shared over the river's nodes by flow area (from the depths, by
the trapezoidal rule), and each share is divided by the node's width, which gives the flux per metre ADCIRC wants.
*Write fort.15* then writes fort.20 beside it, and NFFR 0 in fort.15 (the line ADCIRC reads when a mesh has boundaries of
type 2, 12, 22, 32 or 52; before version 1.6 it was missing, so a fort.15 written for a mesh with rivers should be
written again). The step is the series' own unless you set one, and one time past the end of the run is added,
because ADCIRC stops if it runs out of values. Nothing is written, and the message names the river, when a river has no
discharge (give 0 for a closed one), a series does not cover the run, or a river node has a depth of zero or less
(ringed in red on the map). Type 32 also needs water levels and is refused.

The discharge belongs to the boundary: it follows it through renumbering, merging, remeshing and relabelling, and is kept
in project files, but fort.14 has no place for it. fort.20 holds values in the order of the rivers in fort.14, so write
both again after changing the river boundaries or their depths. Command line:
`oceanmeshstudio rivers mesh.14` lists the rivers, and
`oceanmeshstudio rivers mesh.14 fort.20 --flow flow.csv --start 2026-01-01 --end 2026-02-01` writes the file.

**Nest meshes** (Improve mesh &rsaquo; *Nest meshes*) puts finished meshes into the open one, as OceanMesh2D's
`plus` with the inset on top: an alternative to building one multiscale mesh, and the usual way to bring a detailed
estuary or harbour mesh into a regional one. The open mesh is the parent; *Add a nest mesh&hellip;* adds meshes to an
ordered plan (each one later in the list goes on top, so a finer nest can sit inside an earlier one; &#9650;/&#9660;
reorder). Each nest is drawn as a layer, and for the nest chosen with *show and adjust on the map*:
* the **blend zone** (hatched, with a solid outer edge): the parent's elements under the nest and within this band are
  removed and the gap is filled with elements whose sizes grade from both meshes at the **gradation** rate (0.15 by
  default). Its width is in parent elements (3 by default, measured with the parent's local element size) or in
  metres, or the zone can be drawn as a polygon around the nest (*Draw zone*);
* the **lock line** (dashed): nodes within this distance of the zone are smoothed (*smoothing passes*, 6 by default;
  each move only raises quality), and beyond it nothing moves. It is a multiple of the nest's largest boundary edge (2,
  as OceanMesh2D's plus) or a distance in metres.

Drag the zone's outer edge or the lock line on the map to change them (the card switches to metres and follows), or
type the values; the drawing updates as you go and *Reset to defaults* puts them back. *Preview* merges that step
without keeping it and draws the stitched elements coloured by quality (red under 0.3, amber under 0.6) with a small
histogram and the smallest and mean quality in the zone against the inputs' worst; changing a setting marks the
preview out of date. *Merge all* merges the nests in order as one undo step and reports each step. Depths and nodal
attributes come to every node from the nearest node of the inputs (the nest's where they are equally near, so the
nest's own nodes keep their values exactly); boundary strings and weirs away from the zones are carried over. The
plan and its settings are kept in project files. The parent and the nests must be in the same coordinates (all in
longitude/latitude, or all in the same projection). On the command line, `oceanmeshstudio merge` does the same with
the same settings for every nest.

Building this also fixed two old problems of merging: elements along the parent's outer boundary were sometimes
dropped (a boundary edge's midpoint lies exactly on the footprint tested), and every parent node was given to the gap
filler, which made a merge slow and left the gap with too few nodes; a small merge now takes about a second and a
60,000-node parent about five.

**Wind forcing** (basic, under *Wind* in Run control) sets ADCIRC's NWS and the WTIMINC line, as OceanMesh2D's
Make_f15 options `NWS` and `WTIMNC`:
* *Parametric vortex from a best track*: NWS 8 (symmetric Holland) or NWS 20 (generalized asymmetric Holland).
  Choose an ATCF best track (the National Hurricane Center's b-deck, such as `bal092017.dat`); it is drawn on the
  map with its times and winds (filled dots are the times written for the run), its storm number is taken from the
  file, and the panel says whether it covers the run. WTIMINC is the run start, the storm number, the
  boundary-layer adjustment (0.9 by default) and the geofactor (1: with Coriolis): `2026 08 25 00 9 0.9 1`. Next
  to the fort.15, a fort.22 is written with the track's rows for the run (and one time either side), unchanged.
  For NWS 20 that fort.22 must then be prepared with ADCIRC's *aswip* (isotach radii and Holland B in each
  quadrant), which is not part of OceanMeshStudio.
* *Gridded winds from Oceanweather (OWI) files*: NWS 12. Choose the basin wind or pressure file; its header gives
  the span and the record interval (WTIMINC, in seconds), which can be typed instead. A short fort.22 (one wind set,
  no blank snaps, the wind multiplier) is written; put the pressure and wind files beside it as fort.221 and fort.222.

*Ramp (days)* ramps every forcing up over that time (NRAMP 1, DRAMP). With wind on, the meteorological output lines
(NOUTM, NOUTGM) are written too; edit them in the file. The surface canopy coefficient and directional wind
roughness from land cover (nodal attributes) go with these winds.

<a id="checking-vector-data"></a>

![New York's shoreline checked for 35 m elements: the list of problems on the left, and each one marked on the map](shoreline_checked.png)

**Checking and fixing vector data.** Every shoreline, outline or line layer has *Check for meshing* in its
details (&#8943;). At a given h0 it finds, in the view or the whole layer: lines that cross themselves or each
other, repeated parts, rings that are nearly closed but open, gaps between line ends that nearly meet (within
h0), spikes where a line turns back, repeated points, parts with too few points, polygons smaller than
(4 h0)&sup2; (they are left out when meshing) and polygons narrower than h0/2 on average. Each problem is marked
on the map (red: errors, orange: warnings, grey: notes) and the first ones are listed as links that go to them.
*Fixed copy* makes a new layer with the ticked problems repaired (the smaller loop is cut where a line crosses
itself; ends are joined; rings closed; spikes, repeats, copies and specks removed), optionally thinned with
the Douglas-Peucker rule to a tolerance in metres; crossings between different lines are reported, not fixed,
because they need a decision. *Edit points* edits the layer itself: drag a point, double-click a line to add
one, Alt-click a point to delete it, Ctrl+Z to undo (up to 100 edits), Esc to stop, Space held down to pan (zoom in
until the view holds fewer than 30,000 points). The tools:
- **Select and move** (on at the start): drag a box round points, on one line or several, then drag any of them to
  move them all by the same shift, as one undo step. Shift with a box or a click adds to the selection, Alt with a
  box takes away; the arrow keys nudge it by a pixel (Shift: 10), Delete removes the points and joins their neighbours,
  Esc clears the selection. Rings stay closed. Where the move makes lines cross, each crossing is ringed in red and the
  move is kept.
- **Add points**: click on a line to add a point there; click the end point of an open line and then beyond it, as
  often as needed, to make the line longer (Esc ends it).
- **Delete a section**: click two points of the same line; the points between them go. An open line is split in
  two (the clicked points become the new ends); a ring is opened into a line, the shorter way round (Shift-click
  the second point for the other way).
- **Delete in an area** (or *&hellip; box*): draw a polygon (or drag a box); every point of the layer inside it is
  deleted, including points not drawn at the current zoom, so it works on a whole GSHHS file. Lines are split and
  rings opened where points go; pieces left with a single point are dropped.

Each deletion is one Ctrl+Z step. Every piece keeps the attributes of the part it came from. An edited layer says
*Edited, not saved to a file*; a project saved then keeps the edits in the project file. Editing a shoreline that
a nest uses marks the domain and later steps out of date (a constraint layer: the constraint sets).
**Save** writes the edited layer in its own format (shapefile or GeoJSON) and its own coordinate system, with the
original .prj and attribute table: by default *next to the original* as `<name>_edited` (the layer then reads
from that file, and later Saves write there), or *over the original*, which first copies the original once to
`<name>.original.*`. Rings are written as polygons and lines as lines (a second `_lines` file when a layer has
both, as when a ring was opened). When the coordinate system has no .prj and pyproj (optional) is not installed,
the file is written in longitude/latitude and the message says so. *Save as* writes to a file you choose. The whole
GSHHS full-resolution shoreline (9.3 million points) is checked in about a minute; a view in a few seconds.

**Projecting a mesh.** Under the mesh layer, *Coordinates* shows the system the mesh is in. For a planar mesh
*Mesh is in* states it (nothing moves; the mesh is placed on the map). *Project to* converts every node to
another system (connectivity, depths, attributes and boundaries are kept); it can be undone, and saving
writes the new coordinates. On the command line: `oceanmeshstudio project fort.14 out.14 --to EPSG:5070`
(add `--from utm 18N` for a planar mesh). A file without a coordinate system is assumed to be longitude/latitude
only if its coordinates look like longitude/latitude, and the layer says so. Otherwise give the system (for
example `EPSG:26918`, `utm 18N`, or `file.tif@EPSG:6347` on the command line). The vertical datum is reported
but not transformed; use `offset`.

**Hill climbing.** The objective is compared in this order: errors, then weighted warnings, then minimum
quality, then mean quality. Weights and thresholds are parameters. Because warnings come before mean quality,
a smoother that raises mean quality but adds area-change warnings is not kept; run it as a single operator to
apply it anyway.

## 5. Improvement operators

No operator moves, removes or splits a user-fixed node, a boundary node, a node on a boundary string, or a node
of a patch halo.

| Name | What it does | Origin |
|---|---|---|
| `untangle` | Moves free nodes of inverted elements until nothing is inverted | new |
| `fill_holes` | Fills empty holes of at most `max_nodes` nodes | tri_mesh_repair |
| `delete_dangling` | Deletes elements with at most one neighbour, repeatedly | tri_mesh_repair; OceanMesh2D |
| `make_traversable` | Removes elements that pinch the boundary | OceanMesh2D `Make_Mesh_Boundaries_Traversable` |
| `keep_largest_piece` | Deletes element groups not connected to the main mesh | OceanMesh2D (`djc`) |
| `delete_poor_boundary` | Deletes boundary elements below a quality, then tidies | OceanMesh2D `clean` (`db`) |
| `collapse_thin` | Collapses the shortest edge of very thin elements | OceanMesh2D `collapse_thin_triangles` |
| `remove_low_valence` | Removes interior nodes with three or four neighbours | same purpose as OceanMesh2D `update3nbr` / `update4nbr`, written anew |
| `split_high_valence` | Splits interior nodes with too many neighbours | OceanMesh2D `bound_con_int` |
| `flip_quality` / `flip_delaunay` / `flip_valence` | Batches of independent edge flips | new |
| `direct_smooth` | One sparse solve over the free nodes, with a cap on how far nodes move and a quality guard | OceanMesh2D `direct_smoother_lur` |
| `hill_climb_smooth` | Node by node, keeps only improvements | in the spirit of OceanMesh2D `ds=2` |
| `area_change_smooth` | Reduces neighbour area change below the SMS limit | tri_mesh_repair |
| `regularize` | Six neighbours at nearly every interior node: small patches tried another way, kept only where better (*Evening out the connections*) | new |

The editing functions are `move_nodes`, `flip_edge`, `flip_around`, `delete_elements`, `add_node`,
`add_element` and `renumber` (reverse Cuthill–McKee, as OceanMesh2D `msh.renum`).

**On the direct smoother.** OceanMesh2D's element matrix puts T on each counter-clockwise edge and its
transpose on the reverse edge. On an interior edge these add to −2I. With every boundary node held fixed, which
is how `direct_smoother_lur` runs, the solve is exactly a Laplacian solve; a test checks this to machine
precision. This package therefore assembles the solve as a scalar Laplacian plus a term on the boundary edges
only, which needs about a sixth of the memory. It also caps how far a node may move, because a Laplacian solve
does not follow the mesh size function.

## 6. Issue checks

| Category | Severity | Default |
|---|---|---|
| Inverted or zero-area element; edge on more than two elements; boundary node on more than two boundary edges; dangling element; one-element hole; coincident nodes; duplicate elements | error | |
| Element with all three nodes on the boundary; island or hole with few nodes; disconnected group | warning | 6 nodes or fewer for islands |
| Low element quality, qm = 4&radic;3&middot;area / (sum of squared edge lengths), as OceanMesh2D `gettrimeshquan` | warning | below 0.3 |
| Small / large angle | warning | below 20&deg; / above 130&deg; |
| Area change with an edge neighbour, (larger − smaller) / larger | warning | above 0.5 (SMS default) |
| High / low interior valence | warning | above 8 / 4 or fewer |
| Courant number, time step &times; (&radic;(g&middot;h) + &radic;(g/h)) / shortest edge (as OceanMesh2D `CalcCFL`) | warning | above 0.5, when a time step is given |
| Too coarse for the time step: time step &times; &radic;(g&middot;h) / side, at the element's worst side (for models such as SCHISM, instead of the one above) | warning | below 0.4, when a time step is given |
| Depth slope; node not used by any element | warning | slope when a limit is given |

Elements of a mesh in longitude and latitude are measured on the sphere itself, not on a flat map. So an element of a whole-globe mesh has the
same quality, angles and area wherever it lies, and a check of a part gives the same as a check of the whole.

## 7. Speed and memory (measured)

### Using several processor cores

[Parallel processing in OceanMeshStudio](PARALLEL.md) explains the method with pictures. This section has the settings and the measurements.

Building the domain, the size functions and the mesh, joining nests, opening, checking and saving meshes, elevation onto the mesh,
*Fix the obvious ones* and reading or writing large grids are shared among this computer's processor cores. **Settings and help, Processor cores…** sets how many; the *Generate mesh* step shows the number and links to the same dialog. It
starts with all of them, and the choice is kept for later sessions. Use fewer to leave room for other programs.

* **The result does not depend on the number.** The work is cut into pieces that are the same however many cores there are, so the mesh is the same to the
  last bit on 1 core and on many. The tests check this.
* **Compare on this computer** builds the same small mesh (about 120,000 nodes) with 1, 2, 4, ... cores and shows the time of each and
  whether the meshes are equal. More cores help less and less, because some steps wait for memory or cannot be shared; the dialog
  says how many are enough on your computer.
* **Larger test.** A small mesh cannot keep many cores busy. With 4 cores and 4 GB of memory, or more, the dialog offers a larger one: about 100,000
  nodes for each core, at most 1.5 million, in at most six tenths of the memory. It says beforehand how long it takes, usually 1 to 7 minutes.
  The standard comparison stays the one that runs unless you ask for this.
* The *Generate mesh* time estimate uses only earlier runs with the same number of cores.
* From the command line: `oceanmeshstudio cores` prints the comparison, `oceanmeshstudio cores --larger` the larger one, and `oceanmeshstudio --cores 8 ...` sets the number for one command. In
  Python: `oceanmeshstudio.parallel.set_cores(8)`. The environment variable `OCEANMESHSTUDIO_CORES` sets it too.

Two nests off the US East Coast with Natural Earth's shoreline, 30 iterations and cleaning, seconds for domain + sizes + generation on
a computer with 2 cores (averages of two or three runs, which differed by up to a fifth):

| Nodes | Before | Now, 1 core | Now, 2 cores |
|---|---|---|---|
| 142,000 | 1.8 + 9.5 + 23.6 = 35 | 1.5 + 8.9 + 19.0 = 29 | 1.5 + 6.7 + 14.4 = 23 |
| 351,000 | 3.2 + 14.9 + 61.9 = 80 | 2.5 + 13.5 + 44.7 = 61 | 2.0 + 8.6 + 32.6 = 43 |

(Before, only searches for nearest points used all cores.) These were measured with version 1.7, without evening out the connections.

**Large meshes in tiles.** From 40,000 nodes the iterations of generation, and from 30,000 nodes evening out the connections, are done in
tiles by helpers: Python programs without a window beside this one, because Python itself runs one thread at a time. The method follows
SeismicMesh (Roberts, Gioria and Pringle 2021, https://doi.org/10.21105/joss.02687), with four differences:

* The domain is cut in both directions where half of the nodes lie on each side, not into strips of equal width, so tiles hold about as many nodes each (20,000)
  however different their sizes.
* A tile gets eight rows of its neighbours' nodes and does ten iterations before anything is exchanged, instead of one.
* The cuts lie elsewhere each time, so that nothing marks where tiles met.
* The tiles are the same for any number of cores and are handed out as cores become free. So the mesh does not depend on the number.

The domain and its sizes lie in one file that all helpers read as memory, so they are not copied for each. In evening out, nodes that
tiles share stay for ten rounds; then the tiles are cut elsewhere. *Stop after this iteration* ends a mesh in tiles after the ten iterations in hand.

A rough coast (one nest), 60 iterations with evening out, on GitHub's test computers with 4 cores (macOS: 3), seconds for everything (iterations + evening out),
averages of two runs, before and after on the same computer:

| Computer | Nodes | Version 1.7 | Version 1.8, in tiles |
|---|---|---|---|
| Linux | 159,000 | 64 (13 + 50) | 32 (12 + 19) |
| Linux | 507,000 | 258 (42 + 213) | 116 (35 + 78) |
| Windows | 507,000 | 262 (43 + 217) | 108 (36 + 69) |
| macOS | 507,000 | 273 (48 + 221) | 115 (36 + 76) |

These meshes are as good as before (87% of the nodes with six neighbours, mean quality 0.988). On the example of the front page the iterations alone leave a mean
quality of 0.947 (0.962 without tiles); once finished it is 0.977 (0.981), with fewer flagged items. From 1 to 4 cores the larger mesh is made 2.3 times
as fast on Linux and 2.1 times on Windows. Four separate programs that share nothing get 2.7 and 2.6 times the work of one done there, so
that is most of what these computers have. Not measured on more than 4 cores. On computers with other processors the last digits
of a mesh can differ, because numpy uses other instructions there.

A mesh of 4.6 million nodes and 9.2 million elements on the same computer, seconds:

| Step | Before | Now, 1 core | Now, 2 cores |
|---|---|---|---|
| Read `fort.14` (524 MB) | 13.7 | 5.3 | 3.0 |
| Check it and make it ready to draw | 32.7 | 12.5 | 8.6 |
| Check again, with a time step | 19.3 | 6.6 | 4.1 |
| Bilinear depths at all nodes | 3.5 | 2.0 | 1.4 |
| Depths by cell averages at all nodes | 11.6 | 5.4 | 4.3 |
| Save `fort.14` | 17.3 | 3.7 | 2.5 |
| Memory at most | 4.5 GB | 3.0 GB | 3.1 GB |

Most of this comes from better methods (counting in place of sorting, numbers read and written many at a time), not from the second
core. The tables, checks and depths are the same to the last bit, and the files the same byte for byte.

**Problem areas at the same time.** *Fix the obvious ones* takes, in each round, the worst areas that do not touch. Each is improved on a
small mesh of its surroundings, in a helper: a second Python program without a window, started when needed and closed after half a
minute without work. (Threads are no help here: improving is thousands of short steps in Python, which runs one thread at a time.) If
helpers cannot be started, the viewer does the work itself. What came out well goes into the mesh together. On the ECGC mesh of 113,000
nodes the 247 areas take about 12 s instead of about 180 s; on the mesh of 4.6 million nodes 612 areas take 40 s. The mesh is the same
on any number of cores. *Improve* on a mesh with many problem areas (more than 50,000 elements of them) shares its parts out the same way.

### Earlier measurements

Generation on a 2-core machine, NWWA domain (232,000 km&sup2;, 12-million-vertex shoreline):

| Case | Domain | Sizes | Generation |
|---|---|---|---|
| h0 400 m, distance function, 69,000 nodes | 2.8 s | 1.8 s | 8.2 s (34 iterations, 4 Qhull triangulations) |
| h0 200 m, distance function, 163,000 nodes | 3.2 s | 1.8 s | 21 s |

The previous version took 14.3 s and 43.8 s for these (mean quality 0.939 and 0.941; now 0.942 and 0.945); the
first version took 55 s for the first. Qhull is now about 4 % of the time: most of it is the exact signed distance
near the coast (about a third) and the flips and vector arithmetic of each iteration, all in numpy. The next step
for speed would be compiled kernels for those (Numba keeps them in Python and easy to change; it is not used
here so that nothing beyond numpy and scipy is needed).

Viewer and improvement, measured on a 2-core build machine with 7 GB of memory, on a synthetic mesh of 3,977,438 nodes and 7,939,456
elements:

| Step | Time |
|---|---|
| Node move, including the local recheck | 0.1 s |
| Click lookup | 0.55 s |
| Hill climb on a drawn box | 4–6 s |


## 8. Limits and next steps

* Triangles only. Whole-globe meshes are limited by memory (about 2.5 GB for each million nodes while generating), not by the tool.
* A planar mesh across 180&deg; (UTM zone 1 or 60, say) is still drawn torn there; one in longitude and latitude is not.
* Each nest's grids are capped at 12 million cells; beyond that its cells are coarser than h0/2 (the domain
  notes say so).
* The Courant limit never removes fixed nodes, weir nodes or the ends of boundary strings, and along the coast
  only where the shoreline is nearly straight; nodes at sharp corners and in narrow places can stay over the limit.
* A remeshed patch is retried with other seeds if its new elements miss an edge of the hole; very irregular
  holes can still be refused (the message says so).
* Horizontal datum shifts are not applied (NAD83 = WGS84); vertical datums are reported, not transformed.
* NetCDF-4 grids are read without extra packages (`h5lite.py`) when stored the way netCDF-C, GDAL and GMT write
  them (deflate and shuffle, chunk indexes of B-tree version 1, single chunk, implicit or fixed array). szip and
  other filters, and extensible-array or B-tree version 2 indexes (unlimited dimensions), need converting
  (`gdal_translate` to GeoTIFF, or `nccopy -d1`).
* **Next:** internal tide friction and sponge layers calculated (they can be set by value or polygon now),
  stations from NOAA databases in fort.15, SCHISM vgrid and bctides, and anisotropic elements.

## 9. Files

```
oceanmeshstudio/  domain.py (nests, shorelines, signed distance, outline smoothing)  edgefx.py (sizing functions, multiscale, bands)
            meshgen.py (generation)  delaunay.py (kept triangulation, edge flips, merges and splits)
            globe.py (whole-globe domain and sizes)  constraints.py (high-fidelity constraints, edge recovery)  grid.py (grids, gradation, filters)  contour.py (elevation contours)
            boundary.py (boundary conditions)  meshops.py (remesh, extract, merge, Courant limit)
            conveyance.py (what the channels carry)  carry.py (matching the mesh to them)  transect.py  timestep.py  stepfix.py (making the mesh allow a time step)  coarse.py (refining for models such as SCHISM)  obvious.py (all the obvious ones)  changes.py (what was done, for the viewer)  quality_report.py
            mesh.py  io.py  quality.py  issues.py  operators.py  patch.py  pipeline.py  crew.py (helper programs)  numtext.py (numbers in text files)
            crs.py  tiff.py (GeoTIFF, overviews, LZW, fast copy writer)  geodata.py  h5lite.py (netCDF-4 / HDF5 grids)
            cancel.py (Stop)  speed.py (time estimates)  progress.py (progress, elapsed time, time left)  debuglog.py (session log, debug reports)  cli.py  synthetic.py  gui/server.py  gui/localedit.py  gui/batch.py  gui/trust.py  gui/carrying.py (the channel view)  gui/index.html
tests/      python -m pytest -q   (790 tests); data/ two copies of a small grid (netCDF-4 and netCDF-3)
docs/       this guide, MESHING.md (how a mesh is made), PARALLEL.md (how processor cores are used), their pictures, and logo/ (the logo and icon for light, dark and either background, and make_logo.py, which draws them from GSHHS)
start_viewer_windows.bat  start_viewer_mac.command  pyproject.toml  LICENSE.txt
```

Reference: Roberts, K. J., Pringle, W. J., and Westerink, J. J.: OceanMesh2D 1.0: MATLAB-based software for
two-dimensional unstructured mesh generation in coastal ocean modeling, Geosci. Model Dev., 12, 1847&ndash;1868, 2019.
