## ADDED Requirements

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

## MODIFIED Requirements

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

### Requirement: Edit points
The system SHALL let the user drag, insert (double-click a line) and delete (Alt-click) points of a layer in view (up
to 30,000 points), and delete sections (see Delete sections), with Ctrl+Z undo and Esc to stop; closed rings stay
closed unless a section of them is deleted. Editing a layer that a nest or a constraint set uses SHALL mark the
steps that used it out of date.

#### Scenario: Move and undo
- **WHEN** a vertex is dragged and Ctrl+Z pressed
- **THEN** the layer shows the move, then returns to the original point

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
