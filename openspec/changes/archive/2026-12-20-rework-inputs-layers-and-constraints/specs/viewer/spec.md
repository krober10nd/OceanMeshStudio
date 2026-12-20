## MODIFIED Requirements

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
- a change to nests or inputs marks the domain, size function and constraints steps;
- a change to sizes marks the size function and constraints steps;
- a change to constraint layers or constraint settings marks the constraints step;
- the generate step is marked when the inputs, nest settings or chosen constraint sets differ from those recorded
  with the generated mesh.

#### Scenario: Earlier change invalidates later steps
- **WHEN** the domain, size function and constraints have been built and a nest's h0 is changed
- **THEN** steps 2, 3 and 4 show red crosses, and after the domain is rebuilt step 2 shows a green check while steps
  3 and 4 keep their crosses

## ADDED Requirements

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
