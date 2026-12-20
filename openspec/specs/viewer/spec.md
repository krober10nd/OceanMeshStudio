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
- **THEN** the text under the name reads "1.5.0 · d014b12" and `oceanmeshstudio --version` prints the same

#### Scenario: Unknown commit
- **WHEN** the package is installed with no git and no stamped commit
- **THEN** the text reads "1.5.0 · commit unknown"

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
