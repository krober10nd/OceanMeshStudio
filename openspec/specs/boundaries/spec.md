# Boundaries Specification

## Purpose
Open, land, island and weir boundaries (boundary.py).

## Requirements

### Requirement: Make and edit boundaries
The system SHALL make boundaries from depth or by clicking, keep weirs (paired faces) and keep boundaries through
merge, remesh and extract. Mesh generation SHALL NOT make boundaries unless "make boundaries" is ticked in Generate
mesh, which is unticked by default. Weir pairs defined by the nests are still made.

#### Scenario: Depth rule
- **WHEN** boundaries are made with a 5 m depth rule
- **THEN** open boundaries run along water deeper than 5 m at the mesh edge

#### Scenario: None by default
- **WHEN** a mesh is generated with the default settings
- **THEN** it has no open, land or island boundaries, and Next steps offers Boundaries...

### Requirement: Reload keeps boundary layers
The system SHALL keep boundary layers marked as made here, with their colours, after a page reload.

#### Scenario: Reload
- **WHEN** the page reloads after generation
- **THEN** boundary layers show as boundaries, not as shoreline inputs

### Requirement: Delete labelled boundaries
The system SHALL list the labelled boundaries (type, number of nodes, length, and discharge for a river), highlight on
the map the one chosen in the list, and let the user delete:
- **one**: from its row, or by clicking it on the map with the Delete a boundary tool;
- **every one of a type**: open, mainland, island, river or weir;
- **all of them**: after a question naming the counts; weir pairs are left unless "weirs too" is ticked.
Deleting SHALL remove labels only, never nodes or elements, and SHALL be one undo step that also restores a river's
discharge. The command line and Python SHALL offer the same.

#### Scenario: Delete one
- **WHEN** a mesh has 2 open, 1 mainland and 12 island boundaries and one island's row is deleted
- **THEN** 11 island boundaries remain, the other types are unchanged, the mesh has the same nodes and elements, and
  Undo brings the island boundary back

#### Scenario: Delete all but weirs
- **WHEN** Delete all is confirmed on a mesh with one weir and "weirs too" is unticked
- **THEN** only the weir pair remains and its crest heights are unchanged

#### Scenario: Imported string off the mesh edge
- **WHEN** a fort.14 with a land string that does not follow the mesh edge is opened and that string is deleted
- **THEN** it is gone from the list, the map and the saved file

### Requirement: Boundary colours
The system SHALL draw each boundary type in the colour of its button: ocean cyan, mainland orange, island yellow, river
blue, weir magenta. Rivers (types 2, 12, 22, 32 and 52) SHALL have their own layer.

#### Scenario: River is blue
- **WHEN** a stretch of the mesh edge is set to River
- **THEN** a "river boundaries" layer is drawn in blue and the stretch is not in the mainland layer

#### Scenario: Colour after reopening
- **WHEN** that mesh is saved as a project and reopened
- **THEN** the river is still blue

### Requirement: Weirs as internal boundaries
The system SHALL represent each weir as an internal boundary: two faces of paired nodes, the weir's width apart, joined
by one point at each tip, with no element between the faces at any width above zero. Every face segment SHALL be an
element edge on the mesh boundary, and the pairs SHALL be written as type 24 with their crest heights. Cleaning and
improvement SHALL keep them. The generation log SHALL give, for each weir, the face edges present and the elements
inside (0).

#### Scenario: Narrow weir
- **WHEN** a straight weir 30 m wide is meshed in a nest with h0 = 500 m
- **THEN** no element centre lies between its faces, every face node is on the mesh boundary, and front and back have
  the same number of nodes

#### Scenario: Bent weir
- **WHEN** a weir with one bend of about 90 degrees is meshed at widths of h0/2 and h0/20
- **THEN** no element lies inside and every face segment is an element edge

#### Scenario: Kept by cleaning
- **WHEN** a mesh with weirs is generated with "clean afterwards" ticked and then improved automatically
- **THEN** every weir pair, position and crest height is unchanged

### Requirement: River discharge
The system SHALL let the user name each river boundary and give it a discharge in cubic metres per second, positive into
the mesh: a constant, or a time series typed in a table or read from a comma-separated file (OceanMesh2D's columns, or a
date and one column per river, matched to rivers by the user). The series SHALL be plotted. The total SHALL be shared
over the river's nodes by flow area. Discharge SHALL follow its boundary through merge, remesh and renumbering and be
kept in project files.

#### Scenario: Shares add up
- **WHEN** 1,000 m3/s is given to a river of 6 nodes with different depths
- **THEN** the flux per metre times each node's width adds up to 1,000 m3/s within 0.01 %

#### Scenario: Same as OceanMesh2D
- **WHEN** the shares are computed for a boundary with known positions and depths
- **THEN** they agree with an exact copy of Riverflux_distribution's formula within 0.1 %

#### Scenario: Dry node
- **WHEN** a river has a node with depth of zero or less
- **THEN** the node is marked and no discharge file is written until it is fixed
