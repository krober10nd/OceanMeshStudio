# Vector data Specification

## Purpose
Shorelines, outlines and lines: loading, checking for meshing, fixing, editing and saving (geodata.py, vectors.py).

## Requirements

### Requirement: Load vector layers
The system SHALL read shapefiles and GeoJSON (any supported coordinate system) as layers with a role (shoreline, outline, lines, points) and draw very large files thinned for display.

#### Scenario: GSHHS
- **WHEN** the full-resolution GSHHS shoreline (9.3 million points) is added
- **THEN** it loads and draws without freezing the viewer

### Requirement: Check for meshing
The system SHALL check a layer (whole or the view) at a given h0 for: lines crossing themselves or each other, repeated parts, nearly closed rings, gaps between line ends within h0, spikes (turn under 5 degrees), repeated points, too few points, polygons smaller than (4 h0)^2 and polygons narrower than h0/2 on average, marking each on the map and listing them as links.

#### Scenario: Problems found
- **WHEN** a layer with a bow-tie ring and two crossing lines is checked
- **THEN** both are reported as errors at the crossing points

### Requirement: Fixed copy
The system SHALL make a new layer with the ticked problems repaired (smaller loop cut at self-crossings, ends joined, rings closed, spikes, repeats, copies and specks removed) and optional Douglas-Peucker thinning in metres; crossings between different lines are reported, not fixed.

#### Scenario: Only decisions remain
- **WHEN** all fixes are applied to the test layer
- **THEN** a new check reports only crossings between different lines

### Requirement: Edit points
The system SHALL let the user drag, insert (double-click a line) and delete (Alt-click) points of a layer in view (up to 30,000 points), with Ctrl+Z undo and Esc to stop; closed rings stay closed.

#### Scenario: Move and undo
- **WHEN** a vertex is dragged and Ctrl+Z pressed
- **THEN** the layer shows the move, then returns to the original point

### Requirement: Save layers
The system SHALL save a line layer as shapefile or GeoJSON in longitude/latitude, rings as polygons and open lines in a second '_lines' file when both exist.

#### Scenario: Mixed layer
- **WHEN** a layer with rings and lines is saved
- **THEN** two files are written and read back
