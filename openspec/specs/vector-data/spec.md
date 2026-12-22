# Vector data Specification

## Purpose
Shorelines, outlines and lines: loading, checking for meshing, fixing, editing and saving (geodata.py, vectors.py).

## Requirements

### Requirement: Load vector layers
The system SHALL read shapefiles and GeoJSON (any supported coordinate system) as layers with a role (shoreline,
outline, lines, points) and draw very large files thinned for display. Each part's attributes (the shapefile's .dbf
record, the GeoJSON feature's properties) SHALL be kept with the part.

#### Scenario: GSHHS
- **WHEN** the full-resolution GSHHS shoreline (9.3 million points) is added
- **THEN** it loads and draws without freezing the viewer

#### Scenario: Attributes kept
- **WHEN** a shapefile with a "level" attribute is added and saved again
- **THEN** each part of the saved file has its original "level"

### Requirement: Check for meshing
The system SHALL check a layer (whole or the view) at a given h0 for:
- lines crossing themselves or each other;
- repeated parts;
- nearly closed rings;
- gaps between line ends within h0;
- spikes (turn under 5 degrees);
- repeated points;
- too few points;
- polygons smaller than (4 h0)^2;
- polygons narrower than h0/2 on average.
It SHALL mark each on the map and list them as links. Distances SHALL be measured in one local frame from a shared
reference longitude (no shear with latitude), and gaps exactly. A repeated part is the same path, whichever end it
starts from (and, for a ring, whichever point it starts at), with the same closure; the same points in another order
are not a repeat. The first and last segments of a part are neighbours only on a ring.

#### Scenario: Problems found
- **WHEN** a layer with a bow-tie ring and two crossing lines is checked
- **THEN** both are reported as errors at the crossing points

#### Scenario: Open bow-tie
- **WHEN** the open line (-1,-1), (1,1), (-1,1), (1,-1) (in kilometres) is checked
- **THEN** a self-crossing is reported at its middle, and the fixed copy has none

#### Scenario: Gap at 40 degrees north
- **WHEN** two lines end 850 m apart north to south at 75 W, 40 N and gaps are checked at 1,000 m
- **THEN** the gap is reported as about 850 m

### Requirement: Fixed copy
The system SHALL make a new layer with the ticked problems repaired (smaller loop cut at self-crossings, ends joined, rings closed, spikes, repeats, copies and specks removed) and optional Douglas-Peucker thinning in metres; crossings between different lines are reported, not fixed.

#### Scenario: Only decisions remain
- **WHEN** all fixes are applied to the test layer
- **THEN** a new check reports only crossings between different lines

### Requirement: Edit points
The system SHALL let the user drag, add and delete (Alt-click) points of a layer in view (up to 30,000 points), and
delete sections (see Delete sections), with Ctrl+Z undo and Esc to stop; closed rings stay closed unless a section of
them is deleted. Points SHALL be added with a visible **Add points** tool: a click on a line inserts a point there, and a
click beyond the end of an open line, after choosing that end, extends it; double-clicking a line also inserts a point.
Several points SHALL move together (see Select and move points together). Editing a layer that a nest or a constraint set
uses SHALL mark the steps that used it out of date.

#### Scenario: Move and undo
- **WHEN** a vertex is dragged and Ctrl+Z pressed
- **THEN** the layer shows the move, then returns to the original point

#### Scenario: Add points to a boundary
- **WHEN** Add points is on and a ring of 20 points is clicked at three places along its lines, its closing line included
- **THEN** the ring has 23 points in order, is still closed, and three undos restore it

#### Scenario: Extend a line
- **WHEN** Add points is on, the last point of an open line is clicked, and then two places beyond it
- **THEN** the line is two points longer

### Requirement: Save layers
The system SHALL save an edited line layer:
- **Save** (on the layer row once it has edits): by default to a new file next to the original named
  `<name>_edited` (`_edited2` and so on if it exists), or, as an option, over the original after copying it once to
  `<name>.original.*`;
- **Save as**: to a chosen path.
The file SHALL be in the original's format (shapefile or GeoJSON) and coordinate system, with the original .prj, and
each part's attributes. A piece split from a part SHALL carry that part's attributes. Rings SHALL be written as
polygons and open lines as lines, in a second '_lines' shapefile when both exist. When the coordinate system can be
written neither by the built-in projections nor by pyproj (optional), the file SHALL be written in
longitude/latitude, and the message says so. After saving, the layer SHALL read from the saved file and no longer be
marked edited.

#### Scenario: Mixed layer
- **WHEN** a layer with rings and lines is saved
- **THEN** two files are written and read back

#### Scenario: Projected shapefile round trip
- **WHEN** a UTM zone 18N shoreline with attributes is edited and saved with Save
- **THEN** `<name>_edited.shp` is written in UTM zone 18N with the original .prj, coordinates of unedited points
  within 1 mm of the original, the same attributes per part, and the layer row names the new file

#### Scenario: Over the original
- **WHEN** Save over the original is chosen twice
- **THEN** `<name>.original.shp` (with its .shx, .dbf and .prj) holds the file as first loaded, and the original name
  holds the latest edits

### Requirement: Delete sections
While editing a layer's points, the system SHALL let the user delete a section of the layer:
- **between two points**: click two points of the same line to delete the points between them (for a ring, the
  shorter way round; Shift takes the other way);
- **in an area**: draw a polygon or box to delete every point of the layer inside it, done on the server for any
  number of points, not only those in view.
Deleting a section SHALL split an open line into two lines and open a ring into a line; pieces left with fewer than
two points are dropped. Each deletion SHALL be one undo step, and the layer SHALL keep up to 100 undo steps.

#### Scenario: Cut a stretch of shoreline
- **WHEN** two points 40 points apart on an open shoreline are clicked in Delete a section
- **THEN** the 39 points between them are deleted, the line becomes two lines, and Ctrl+Z restores the one line

#### Scenario: Area on a large layer
- **WHEN** a box is drawn over part of the full-resolution GSHHS shoreline in Delete in an area
- **THEN** every point inside the box is deleted, including points not drawn at the current zoom, and the rings it
  crossed become open lines

### Requirement: Select and move points together
While editing a layer's points, the system SHALL let the user select points by dragging a box with the mouse and move
them as a group:
- a drag that starts on empty map draws the box; every point inside is selected and highlighted, with their number;
- Shift adds to the selection; Alt takes away from it;
- dragging any selected point moves them all by the same shift, shown while dragging;
- the arrow keys nudge the selection by 1 pixel (Shift: 10); Delete removes the points and
  joins their neighbours; Esc clears the selection, then stops editing;
- hold Space to pan.
Selected points MAY belong to several lines of the layer. Lines SHALL stay joined to their points that were not
selected, and rings SHALL stay closed. One group move SHALL be one undo step. Crossings made by the move SHALL be marked
on the map.

#### Scenario: Move a group
- **WHEN** a box is dragged round 12 points on two lines and one of them is dragged 300 m east
- **THEN** all 12 move by the same shift, every other point is unchanged, and one Ctrl+Z puts the 12 back

#### Scenario: Ring start in the group
- **WHEN** the selection includes the first point of a ring whose first point is repeated at its end
- **THEN** both copies move and the ring stays closed

#### Scenario: Crossing
- **WHEN** a group is moved so that its line crosses another line
- **THEN** the move is kept and each crossing is marked

#### Scenario: Step status
- **WHEN** points of a shoreline that a built nest uses are moved as a group
- **THEN** steps 2, 3 and 4 show red crosses
