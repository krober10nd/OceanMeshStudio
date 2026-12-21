## ADDED Requirements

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

### Requirement: Global map
The system SHALL offer a Robinson projection view for meshes that go round the globe, drawing mesh, colouring, shorelines
and latitude/longitude lines, with elements that cross the map's edge split there and not drawn across it. Panning,
zooming and inspecting SHALL work in it; editing uses the ordinary map, and the view says so.

#### Scenario: No streaks
- **WHEN** a global mesh is shown in the Robinson view
- **THEN** no element or shoreline is drawn across the map from one edge to the other
