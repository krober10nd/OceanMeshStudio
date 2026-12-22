# Viewer Specification

## Purpose
The browser interface (gui/index.html, gui/server.py).

## Requirements

### Requirement: Two stages
The system SHALL organise work in two stages.
- **1 Build mesh**: Inputs, Nests and domain, Mesh size, Constraints, Generate mesh, Next steps.
- **2 Improve mesh**: walkthrough, select, edit by hand, automatic improvement, bathymetry, nodal attributes, run
  control, boundaries, mesh operations, checks, statistics, messages.
No step name SHALL carry an abbreviation in parentheses.

#### Scenario: Stage switch
- **WHEN** Improve mesh is chosen
- **THEN** the right pane shows the improvement panels

#### Scenario: Step names
- **WHEN** the Build mesh stage is shown
- **THEN** the steps read 1 Inputs, 2 Nests and domain, 3 Mesh size, 4 Constraints, 5 Generate mesh, 6 Next steps,
  and no step name contains "(edgefx)"

### Requirement: Map
The system SHALL draw the mesh with WebGL2 over optional basemaps (OpenTopoMap, NOAA charts...), latitude/longitude lines with a chosen spacing, a quality panel with before/after histograms, and fill by quality, size, topobathymetry or any field.

#### Scenario: Graticule
- **WHEN** a spacing is chosen
- **THEN** lines are drawn at that spacing

### Requirement: Layers
The system SHALL list layers as inputs and mesh branches (see Layer tree grouped by mesh), with Imagery and Other data
groups, and
with per-layer settings. With 'follow' on, clicking a layer SHALL move the right pane to the matching section (it can
be turned off).
- Every vector and raster input layer SHALL show its coordinate system and horizontal resolution in its own units:
  - for rasters, the cell size, with the size in metres alongside when the units are degrees;
  - for vector layers, the median and smallest point spacing.
- A shoreline layer SHALL NOT be drawn inside nests that do not use it, and its row SHALL say which nests use it.

#### Scenario: Follow
- **WHEN** a nest's layer is clicked
- **THEN** the nest's card is shown

#### Scenario: Raster in degrees
- **WHEN** SRTM15+ (15 arc-second cells, longitude/latitude) is added
- **THEN** its row shows "longitude/latitude", 0.00417 degrees, and about 460 m north-south

#### Scenario: Projected vector layer
- **WHEN** a shoreline in UTM zone 18N is added
- **THEN** its row shows "UTM zone 18N" and the median and smallest point spacing in metres

#### Scenario: Outer shoreline hidden in a nest
- **WHEN** GSHHS is used by nest 1 and a detailed shoreline by nest 2
- **THEN** GSHHS is not drawn inside nest 2's outline

### Requirement: Keyboard and Stop
The system SHALL offer a shortcuts panel (scrollable, own-platform keys) and a Stop button (Esc) for long jobs, and these shortcuts: hold Space to pan by dragging in any mode, L to show or hide the values inside elements, X to turn inspect mode on or off. Shortcuts SHALL NOT act while the user types in a text field.

#### Scenario: Shortcuts
- **WHEN** ? is pressed
- **THEN** the panel opens and can scroll

#### Scenario: Pan while drawing
- **WHEN** a polygon is being drawn and the user holds Space and drags the map
- **THEN** the map pans, no polygon point is added, and drawing continues after Space is released

#### Scenario: Element quality labels
- **WHEN** element qualities are shown inside elements and L is pressed twice
- **THEN** the labels are hidden, then shown again as element quality

### Requirement: Branding
The system SHALL show the OceanMeshStudio icon and name with 'Keith Roberts' in the title bar, the version and the commit it was built from in small text below the name, and the OceanMeshStudio icon (from docs/logo) as the browser tab icon; logos for light, dark and either background live in docs/logo.

#### Scenario: Tab icon
- **WHEN** the page opens
- **THEN** the browser tab shows the OceanMeshStudio icon, not the old globe

#### Scenario: Version and commit
- **WHEN** the viewer runs from a git checkout at commit d014b12 with no uncommitted edits
- **THEN** the text under the name reads the version and commit, "1.7.0 · d014b12", and `oceanmeshstudio --version` prints the same

#### Scenario: Unknown commit
- **WHEN** the package is installed with no git and no stamped commit
- **THEN** the text reads "1.7.0 · commit unknown"

### Requirement: Inspect mode
The system SHALL offer an inspect mode (X or a toolbar button) in which hovering over the mesh shows the value of the active colouring at the cursor: for node quantities (topobathymetry, nodal attributes) the nearest node's value, the element's three node values and the value interpolated at the cursor; for element quantities (quality, size, Courant number, minimum angle, size against the size function) the element's value; with node and element ids. Clicking SHALL pin the read-out.

#### Scenario: Topobathymetry
- **WHEN** the mesh is coloured by topobathymetry, inspect mode is on and the cursor is near node 1,234 with depth 5.2 m
- **THEN** the read-out shows node 1,234 and 5.2 m, and the element's three node depths

#### Scenario: Element quantity
- **WHEN** the mesh is coloured by quality and the cursor is over element 42 of quality 0.61
- **THEN** the read-out shows element 42 and 0.61

### Requirement: Floating boxes
The system SHALL keep clicks on boxes drawn over the map (element box, legend, issue legend, shortcuts, banner, inspect read-out) from reaching the map; the element box SHALL close with its close button or Esc and can be minimized to its title row.

#### Scenario: Close the element box
- **WHEN** an element is selected and the element box's close button is pressed
- **THEN** the box closes, the selection highlight clears, and no element is picked by that click

### Requirement: Mesh layer name and display
The system SHALL let the user rename the mesh layer (kept in project files and written as the title line of fort.14, SCHISM and 2dm files) and choose how it is shown: colour and edges, edges only, edge lengths only, or nothing; the mesh stays selectable and inspectable in every choice.

#### Scenario: Edge lengths only
- **WHEN** "edge lengths only" is chosen and the view is zoomed in
- **THEN** no fill or element edges are drawn and edge lengths are labelled along the edges

#### Scenario: Rename
- **WHEN** the mesh layer is renamed "Delaware Bay v3" and the project saved and reopened
- **THEN** the layer is called "Delaware Bay v3"

#### Scenario: Title in the file
- **WHEN** the renamed mesh is saved as fort.14
- **THEN** the file's first line is "Delaware Bay v3"

### Requirement: Build step focus
The system SHALL scroll a Build step that opens to the top of the right panel (as far as the panel scrolls), except
when the viewer is following a setting from a layer. When a Build step finishes, the system SHALL draw only what that
step made and switch off every other layer:
- after the domain: the meshing boundary and meshing region;
- after the size function: the size function and the meshing boundary;
- after constraints: the constraint sets and the meshing boundary;
- after mesh generation: the mesh, and its boundary layers when boundaries were made.
Issue markers SHALL be hidden while building and restored with the new mesh if they were shown. The mesh quality box
SHALL be hidden while there is no mesh. Layers switched off this way SHALL still be available to tick back on.

#### Scenario: Domain finished
- **WHEN** the domain is built
- **THEN** only the meshing boundary and meshing region are drawn, the mesh is hidden, and the size step opens at the
  top of the panel

#### Scenario: Mesh generated
- **WHEN** mesh generation finishes with the default settings
- **THEN** the mesh is drawn with no boundary layers, the size function and other layers are switched off, and Next
  steps opens at the top

### Requirement: Build step status
The system SHALL mark each Build step:
- with its number before it has been run;
- with a green check when it is done and up to date;
- with a red cross when something it depends on changed after it was run, so it must be run again.
These changes mark steps:
- a change to nests or inputs marks the domain, size function and constraints steps; removing an input layer that a
  step used, and editing or saving the points of a shoreline that a nest uses, count as changes to inputs;
- a change to sizes marks the size function and constraints steps;
- a change to constraint layers or constraint settings, or an edit to a constraint layer's points, marks the
  constraints step;
- deleting every constraint set returns the constraints step to its number;
- the generate step is marked when the inputs, nest settings or chosen constraint sets differ from those recorded
  with the generated mesh.

#### Scenario: Earlier change invalidates later steps
- **WHEN** the domain, size function and constraints have been built and a nest's h0 is changed
- **THEN** steps 2, 3 and 4 show red crosses, and after the domain is rebuilt step 2 shows a green check while steps
  3 and 4 keep their crosses

#### Scenario: Shoreline edited after the domain
- **WHEN** the domain is built and a section of a shoreline that nest 1 uses is deleted
- **THEN** steps 2, 3 and 4 show red crosses

### Requirement: Progress and elapsed time
The system SHALL show, for every long action (adding or copying a raster, building the domain, size function or
constraints, generation, bathymetry, contours, automatic improvement):
- a progress bar (moving without a share until the total is known);
- the current stage in plain words;
- the time elapsed;
- once 3 s and 2 % of the stage have passed, an estimate of the time left.
Progress SHALL be readable while the action holds the server's state, and the Stop button SHALL stay available.

#### Scenario: Adding a large raster
- **WHEN** the FEMA Region 3 elevation model is added
- **THEN** the busy box shows the stage (for example "Reading the 16x overview: blocks 120 of 480"), a filling bar,
  the elapsed time counting up each second, and an estimate of the time left

### Requirement: Empty start
With nothing imported, built or opened, the system SHALL tick no layer row and no layer group, and SHALL keep the
groups' explanations folded. A row or group SHALL become ticked when its first content arrives. The basemap and
latitude/longitude lines follow the user's last choice.

#### Scenario: New viewer
- **WHEN** the viewer opens with no mesh and no layers
- **THEN** Mesh, Issue markers, Mesh inputs, Built and Other data are all unticked and the issue-marker explanation
  is folded

#### Scenario: First input
- **WHEN** a shoreline is then added
- **THEN** its row and its group are ticked and drawn; the mesh row stays unticked

### Requirement: Layer tree grouped by mesh
The system SHALL list input layers as a flat list at the top of the Layers panel. Below it the system SHALL show one
collapsible branch per mesh, listing in build order what the mesh was made from and what was done to it:
- meshing boundary, size function and constraint sets, each with its tick and settings;
- generation, with its settings;
- each later step (bathymetry, boundaries, edits, improvements).
Built layers not yet used by a mesh SHALL sit in a branch "Current build (no mesh yet)", which becomes the new mesh's
branch when it is generated. Each step SHALL name the inputs it used. Clicking an input SHALL highlight, and expand,
the steps that used it in every branch. No layer SHALL be listed twice: a branch that reuses a layer from a newer
branch shows it as one faded line naming that branch. The branches and records SHALL be kept in project files.

#### Scenario: ECGC branch
- **WHEN** the ECGC example has been built and generated
- **THEN** the inputs list GSHHS, SRTM15+ and the outlines, and the mesh's branch lists the meshing boundary, size
  function and generation in that order, each naming its inputs

#### Scenario: Before generation
- **WHEN** the domain and size function are built but no mesh is generated
- **THEN** they are listed under "Current build (no mesh yet)", and after generation they are listed under the new
  mesh's branch

#### Scenario: Highlight an input's uses
- **WHEN** SRTM15+ is clicked in the inputs list
- **THEN** the size function and generation steps of each mesh branch that used it are highlighted and their branches
  expanded

### Requirement: Debug report
The system SHALL record, as they happen, every action that changes something (its settings in short, its duration
and how it ended), every error with its traceback (in the server, in mesh generation and on the command line), and
the page's own errors and failed actions, in memory and in a session log in the cache folder that survives a crash
(the last 20 sessions are kept). Every error message SHALL offer **Save a debug report…** (also under File and in
Messages), which asks what the user was doing and writes one zip holding that note, the system (versions,
processors, optional packages), the errors and last actions, the last error in full, a summary of the session (mesh
counts, layers with their names and files, nests, constraint sets, the running job) and the session log. The report
SHALL hold no data files and no mesh. `oceanmeshstudio report` SHALL write the same from the recent session logs
when the viewer is not running.

#### Scenario: A failed action
- **WHEN** adding a layer fails and *Save a debug report…* is pressed on the error message with a note
- **THEN** the zip's report.txt holds the note and the failed action, and its page record holds the error message
  and any console errors

#### Scenario: A server error
- **WHEN** an action raises an exception in the server
- **THEN** the page receives an error answer, and the session log holds the action's settings and the traceback

#### Scenario: The viewer will not start
- **WHEN** `oceanmeshstudio gui` fails and `oceanmeshstudio report` is run
- **THEN** a zip with the recent session logs and the error is written to the cache folder's reports/

### Requirement: Removing a layer
The cross on a layer row SHALL remove the layer and every reference to it:
- in the nests (outline, shorelines, elevation models, constraint ticks), on the page and on the server;
- in the elevation model stack and its order;
- in vector checks, edit sessions, colourings and per-layer settings.
A nest whose outline layer is removed SHALL be removed with it. When the layer is used by a nest, the elevation model
stack, a constraint set or a nest merge plan, or has unsaved edits, the system SHALL first ask, naming those uses.
Build steps that used the layer SHALL be marked out of date. Mesh history SHALL keep only the layer's name, marked
"(removed)". After removal, the layer SHALL not come back through a page reload, a saved and reopened project or the
debug report's summary. Generated layers made from it are kept as layers of their own. A fast copy in the cache folder
is kept for when the file is added again.

#### Scenario: Shoreline used by a nest
- **WHEN** a shoreline used by nest 1, whose domain is built, is removed with the cross and the question is answered
  Remove
- **THEN** nest 1 no longer lists it, step 2 shows a red cross, and after a page reload neither the layer nor its id
  appears anywhere in the page's state

#### Scenario: Saved project
- **WHEN** an elevation model is removed and the project is then saved and reopened
- **THEN** the project file holds no path or id of the elevation model, and no nest or stack refers to it

#### Scenario: Unused layer
- **WHEN** a layer that nothing uses is removed
- **THEN** it is removed at once, without a question

### Requirement: File text shown as text
Text that comes from files SHALL be inserted into the page as text, never as markup:
- layer names and paths;
- coordinate-system labels and notes;
- file names in the file browser.
A crafted file name or .prj therefore cannot run script in the viewer.

#### Scenario: Markup in a file name and a projection name
- **WHEN** a layer named `coast<img src=y onerror=...>` and a layer whose coordinate system is named with an `<img>`
  tag are added and their details opened
- **THEN** no image element is created, no script runs, and both names are shown literally

### Requirement: Out-of-date results leave the map
When an input or setting changes, the system SHALL at once take every result that depended on it off the map and out of
the Layers panel, with no refresh by the user:
- a change to inputs or nests: the meshing boundary, meshing region, size function and constraint sets;
- a change to sizes: the size function and constraint sets;
- a change to constraint lines or settings: the constraint sets.
A generated mesh that no longer matches SHALL be hidden and marked out of date, but never deleted; its row stays so it
can be shown again. Layers that do not depend on the change SHALL stay as they were. A rebuilt step SHALL show its new
layers. If the change is taken back before a rebuild, the earlier results SHALL return without one. A mesh opened from a
file SHALL NOT be affected. After a page reload the settings of the last build SHALL be back with the results made from
them.

#### Scenario: h0 changed
- **WHEN** everything is built and nest 2's h0 is changed
- **THEN** the meshing boundary, size function and constraint sets leave the map and the panel, the mesh is hidden and
  marked out of date, and shorelines and elevation models are unchanged

#### Scenario: Change taken back
- **WHEN** h0 is then set back to its earlier value
- **THEN** the same layers return with green checks, with nothing rebuilt

#### Scenario: Sizes only
- **WHEN** the gradation is changed
- **THEN** the meshing boundary stays on the map and the size function leaves it

#### Scenario: Edit undone
- **WHEN** a point of a line used by the last build is moved and the move is undone
- **THEN** the results made from that line leave the map and then return, with nothing rebuilt

### Requirement: Status strip
While any action runs, the system SHALL show a strip at the top of the panel being used, and of any open dialog, with the
action, its stage, its progress, the time left and Stop. It SHALL stay in view when the panel is scrolled or the stage is
switched, and end with the result: done, stopped or failed.

#### Scenario: Scrolling and switching
- **WHEN** a mesh is being generated and the user switches to Improve mesh and scrolls down
- **THEN** the strip is still visible with the current iteration

### Requirement: Drawing shortcuts
P SHALL start drawing a polygon and B a box wherever the open panel has those tools, in both stages, using that panel's
purpose (area to improve, patch, nest outline, points to delete). Pressing the key again or Esc SHALL cancel. The basemap
SHALL be toggled with Shift+B. The shortcuts panel SHALL list them, and they SHALL NOT act in text fields.

#### Scenario: Box in Improve mesh
- **WHEN** stage 2 is open and B is pressed
- **THEN** box drawing starts and the basemap is unchanged

#### Scenario: Typing
- **WHEN** a nest is being named and "pb" is typed
- **THEN** the letters go in the name and no drawing starts

### Requirement: Weirs on the map
Weirs SHALL be drawn in magenta above the mesh in both stages: the crest line before meshing, and both faces with their
paired nodes afterwards. When the faces are too close to tell apart at the current zoom, one thick line SHALL be drawn.
Selecting a weir SHALL show its crest height, width, number of pairs and any problem.

#### Scenario: Seen from afar
- **WHEN** a 30 m weir is viewed at a scale of 1 km per centimetre
- **THEN** it is visible as a thick magenta line, and after zooming in both faces are drawn

### Requirement: Map projection
The system SHALL show the map in the coordinate system of the open mesh when it has one of its own (UTM, state plane, EPSG code, CPP,
.prj), in the North Pole's stereographic plane for a whole-globe mesh or design, and as a web map otherwise. The user SHALL be able to
choose web map, longitude/latitude, sphere (3D), Robinson, North Pole or South Pole instead. The sphere SHALL turn as the map is
dragged, hide its far side, and keep the place under the pointer when zooming. Everything drawn and every tool SHALL work in each.

#### Scenario: A mesh in UTM
- **WHEN** a mesh in a UTM zone is opened
- **THEN** its kilometre grid is square on the map with north up, to within 0.05 pixel

#### Scenario: There and back
- **WHEN** any place on the screen is taken to the map and back, in any projection
- **THEN** it returns to within 0.001 pixel, and the mesh is drawn within 1 pixel of it

#### Scenario: On the sphere
- **WHEN** a whole-globe mesh is shown on the sphere, over the Atlantic, across 180 degrees or over the North Pole
- **THEN** each element on the near side is drawn where a click finds it, and none on the far side shows

#### Scenario: No streaks
- **WHEN** a whole-globe mesh is shown in the Robinson view
- **THEN** no element or shoreline is drawn across the map from one edge to the other

### Requirement: Start dialog
While nothing is open the start dialog SHALL lead to adding data and to opening a mesh, and hold nothing else. The whole-globe nest SHALL
be offered with the other ways to add a nest, in step 2. The README and the top of the guide SHALL lead with a mesh on the sphere, and show whole-globe meshes and the
control over how smoothly nests join, the latter with one domain and nest meshed at several growth rates side by side.

#### Scenario: Whole globe round nests already made
- **WHEN** "+ Nest: whole globe" is pressed with two nests in the list
- **THEN** it becomes nest 1 and the two become nests 2 and 3

### Requirement: Large line layers
Line layers SHALL be drawn from copies without the points that would fall within half a pixel of the one before, and only where in view. Meshing SHALL use all points.

#### Scenario: Turning the sphere
- **WHEN** the sphere is turned with a shoreline of 3.5 million points
- **THEN** a frame takes less than a tenth of what drawing every point takes

### Requirement: Number of processor cores
The user SHALL be able to set how many processor cores are used, under File and from the Generate step, and compare numbers of cores on
their computer. The choice SHALL be kept for later sessions. The command line SHALL accept `--cores`.

#### Scenario: Comparison
- **WHEN** "Compare on this computer" is pressed
- **THEN** the time with 1, 2, 4, ... cores is listed, with whether each mesh is the same, and how many cores are enough

### Requirement: Readable map
Mesh edges SHALL be light over dark fills. Labels of the latitude and longitude lines SHALL not be drawn over one another, under a panel, or
over the values of elements.

#### Scenario: Over the pole
- **WHEN** a mesh is shown over the North Pole
- **THEN** no two labels of the latitude and longitude lines overlap

### Requirement: Stop leaves nothing half done
Stop SHALL not break into putting a mesh in place or writing a file: these end first.

#### Scenario: Stop while saving
- **WHEN** Stop is pressed while a mesh is being written
- **THEN** the file is written whole

### Requirement: Buttons come back
Buttons greyed out while an action runs SHALL be as they were once it ends, also when two actions overlap.

#### Scenario: Overlap
- **WHEN** a second action starts before the first has ended, and both end
- **THEN** no button stays greyed out because of them
