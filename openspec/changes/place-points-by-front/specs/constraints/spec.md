## ADDED Requirements

### Requirement: Lines that meet share nodes
Where constraint lines meet, cross or run closer together than 0.8 of the local size, the system SHALL let them share nodes and edges
instead of dropping pieces: the longer line keeps its nodes, the other uses them for that stretch and is joined on by an edge where it
comes clear. No two edges of a set SHALL cross, and no node SHALL lie nearer than half the local size to an edge it does not belong
to. Shared stretches SHALL have a colour of their own in the set, its legend and the table by layer. This SHALL be the default; the user SHALL be able to choose the
former way, cutting lines apart. Sets edited by hand or read from a file SHALL be left as they are. Weirs SHALL be kept clear as before.

#### Scenario: A tributary
- **WHEN** a line ends on another at an angle of 15 to 90 degrees
- **THEN** the set joins them at a node, and the mesh has both lines as element edges

#### Scenario: Many crossings
- **WHEN** 60 lines cross each other at random and a set is built
- **THEN** at least 95% of their length lies within half the local size of an edge of the set, and no two of its edges cross

#### Scenario: Side by side
- **WHEN** two lines run within 0.3 of the local size of each other for part of their length and then part
- **THEN** the set has one line of nodes for that part, two after it, and no edge shorter than half the local size between them

#### Scenario: Cut apart
- **WHEN** *Lines that meet* is set to cut apart
- **THEN** the set is the one version 1.8 builds, to the last bit

### Requirement: Share kept
The system SHALL say for each constraint set, and by layer, what share of the constraints is kept, counted as generation counts it (see
When constraints are lost in the mesh generation specification), and SHALL warn in step 4 when it is less than half.

#### Scenario: Lines too dense for the sizes
- **WHEN** contours lie so close together that less than half of their length is kept
- **THEN** step 4 warns that generation will stop, and suggests a smaller size there or fewer lines
