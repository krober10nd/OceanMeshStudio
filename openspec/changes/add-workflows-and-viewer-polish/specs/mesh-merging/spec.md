## ADDED Requirements

### Requirement: Merge a mesh into another
The system SHALL merge a nest mesh into a parent mesh (OceanMesh2D `msh.plus`): parent elements under the nest or within its blend zone are removed, the gap is filled with points at sizes graded between the two meshes, both meshes' nodes are triangulated together, and nodes in the blend zone are smoothed while nodes beyond a lock distance (default twice the nest's largest edge) stay fixed. Depths and nodal attributes SHALL be carried by nearest node, the nest winning ties; weirs and boundaries away from the blend zone SHALL be kept.

#### Scenario: Default merge
- **WHEN** a 30 m nest mesh is merged into a 1 km parent with a blend zone 3 parent elements wide
- **THEN** the result is one valid mesh with no elements outside both footprints, its smallest element quality in the zone at least that of the worse input, and depths at the nest's nodes unchanged

#### Scenario: Attributes carried
- **WHEN** both meshes carry Manning's n
- **THEN** every node of the result has a Manning's n from the nearest input node

### Requirement: Nested mesh plans
The system SHALL let the user build an ordered list of meshes (parent first, each later mesh on top) in a Nest meshes panel, show each as a layer with its footprint and its blend zone (width in parent elements or metres, dragged on the map, or a drawn polygon that contains the nest's boundary), preview each step with its quality, and merge them all in order as one undoable step; `oceanmeshstudio merge parent nest1 nest2 ... --zone W -o out` does the same.

#### Scenario: Two nests
- **WHEN** a plan has a parent and two nests and Merge all is pressed, then undo
- **THEN** both nests are merged in order with a report per step, and undo returns the parent alone

#### Scenario: Wider blend zone
- **WHEN** a nest's blend zone is dragged from 3 to 6 parent elements and previewed
- **THEN** the preview removes the wider band and shows the change in the zone's smallest quality
