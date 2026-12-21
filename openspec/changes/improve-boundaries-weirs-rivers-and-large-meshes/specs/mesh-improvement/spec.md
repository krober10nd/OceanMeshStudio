## ADDED Requirements

### Requirement: Add nodes
Edit by hand SHALL offer an Add node tool. A click adds a node at that place and joins it to the mesh at once:
- inside an element, which becomes three;
- on an edge between two elements, which become four;
- on the mesh's edge, where one element becomes two and any boundary string or constraint segment there gains the node.
Depths and nodal attributes SHALL be interpolated. A preview SHALL show the new elements and their quality before the
click, and "flip edges nearby" (ticked by default) SHALL improve them without moving nodes. Adding on a weir face, or
where an element would be inverted, SHALL be refused with the reason. One node is one undo step.

#### Scenario: Inside
- **WHEN** a node is added inside an element with "flip edges nearby" unticked
- **THEN** the mesh has 1 more node and 2 more elements, none inverted, no loose node, and the same total area

#### Scenario: On a labelled boundary
- **WHEN** a node is added on an edge of an island boundary
- **THEN** the island boundary has 1 more node, in order, and keeps its type

### Requirement: Work on part of a large mesh
For large meshes the system SHALL let the user work on the part in view: **Work here** takes the elements in view (up to
200,000) as the work area, in which every editing, patch and improvement tool and the walkthrough act. **Next area**, or
panning or zooming and pressing Work here again, puts the changes back into the full mesh and opens the new view. The rim
of the area SHALL be held fixed, so the full mesh stays joined. Putting an area back SHALL keep boundaries, constraints,
weirs, depths and attributes, and recheck and redraw only what changed. Undo SHALL reach across areas. A map SHALL shade
the areas already visited. Saving SHALL always include the open area.

#### Scenario: Speed at 5 million nodes
- **WHEN** a mesh of about 5 million nodes is open on the reference computer (named in the guide)
- **THEN** Work here on 100,000 elements takes under 2 s, one edit under 0.3 s, and moving to the next area under 3 s

#### Scenario: Put back exactly
- **WHEN** an area is opened and put back with no edits
- **THEN** the full mesh is identical, node for node

#### Scenario: Still one mesh
- **WHEN** three neighbouring areas are improved one after another
- **THEN** the full mesh has no gap, overlap, repeated node or inverted element, and equals the mesh saved and reopened

#### Scenario: View too large
- **WHEN** Work here is pressed with 900,000 elements in view
- **THEN** nothing is taken and the message says how far to zoom in
