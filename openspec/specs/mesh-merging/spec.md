# Mesh merging Specification

## Purpose
Nest meshes merged into a parent with blend zones (meshops.py merge, merge_zone, merge_all; Nest meshes panel).

## Requirements

### Requirement: Merge a mesh into another
The system SHALL merge a nest mesh into a parent mesh (OceanMesh2D `msh.plus`): parent elements under the nest or within its blend zone are removed, the gap is filled with points at sizes graded between the two meshes, both meshes' nodes are triangulated together, and nodes within the lock distance of the zone (default twice the nest's largest boundary edge, or metres) are smoothed with moves that only raise quality while nodes beyond it stay fixed. The zone is 3 parent elements wide by default (measured with the parent's local element size), or a width in metres, or a drawn polygon; the gap filler holds only the nodes on the gap's edges, and every element of the parent away from the zone is kept. Depths and nodal attributes SHALL be carried by nearest node, the nest winning ties; weirs and boundaries away from the blend zone SHALL be kept.

#### Scenario: Default merge
- **WHEN** a 30 m nest mesh is merged into a 1 km parent with a blend zone 3 parent elements wide
- **THEN** the result is one valid mesh with no elements outside both footprints, its smallest element quality in the zone at least that of the worse input, and depths at the nest's nodes unchanged

#### Scenario: Attributes carried
- **WHEN** both meshes carry Manning's n
- **THEN** every node of the result has a Manning's n from the nearest input node

### Requirement: Nested mesh plans
The system SHALL let the user build an ordered list of meshes (parent first, each later mesh on top) in a Nest meshes panel and show each as a layer with its footprint, its blend zone and its lock distance drawn on the map. Every step's settings SHALL be adjustable both by dragging on the map (the zone's outer edge, the lock line) and with controls on the step's card (zone width in parent elements or metres, lock distance, gradation across the gap, smoothing iterations, a drawn polygon in place of the band, reset to defaults), with the drawing updated as each setting changes and the settings kept in project files. The system SHALL preview each step with its quality, and merge them all in order as one undoable step; `oceanmeshstudio merge parent nest1 [nest2 ...] out --zone W [--zone-m M] [--lock L | --lock-m M] [--grade G] [--smooth N]` does the same.

#### Scenario: Two nests
- **WHEN** a plan has a parent and two nests and Merge all is pressed, then undo
- **THEN** both nests are merged in order with a report per step, and undo returns the parent alone

#### Scenario: Adjust on the card
- **WHEN** the lock distance is set from 2 to 4 times the nest's largest edge on the step's card
- **THEN** the dashed lock line on the map moves outward at once and the preview is marked out of date

#### Scenario: Wider blend zone
- **WHEN** a nest's blend zone is dragged from 3 to 6 parent elements and previewed
- **THEN** the preview removes the wider band and shows the change in the zone's smallest quality

#### Scenario: Parent kept away from the zone
- **WHEN** a nest is merged into a 4,000-node parent
- **THEN** the merged mesh covers the parent's area to within 0.3% (boundary elements are not dropped) and the merge takes about a second
