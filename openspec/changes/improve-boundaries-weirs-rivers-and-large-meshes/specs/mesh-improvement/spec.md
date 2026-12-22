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

### Requirement: Fast edits of large meshes
On a mesh of more than 150,000 elements, every hand edit (move, flip, add, create, delete), every operator or hill climb on
a selection of up to 200,000 elements, every patch and every step of the walkthrough SHALL be worked out on a small mesh of its
surroundings, with nothing to press or choose. The edge of that small mesh SHALL be held fixed. Only the rows that change
SHALL be written into the full mesh; boundaries, constraints, weirs, depths and attributes SHALL be kept, and only what is
near SHALL be checked, coloured and sent to the page again. The problems listed SHALL be those a check of the whole mesh
finds. When an edit cannot be kept within its surroundings, the whole mesh SHALL be used. Undo SHALL keep the changed rows,
for the last 50 edits, and give back the same mesh, number for number.

#### Scenario: Walkthrough at 5 million nodes
- **WHEN** Improve here is pressed in the walkthrough on a mesh of 4.6 million nodes, on 2 cores
- **THEN** the change is shown for review in under 2 s, and Keep or Undo takes under 1 s

#### Scenario: Same as the whole mesh
- **WHEN** 25 random edits are made one after another
- **THEN** after each, the problems, colours and node counts equal those of a check of the whole mesh, and undoing them all
  gives the starting mesh exactly

#### Scenario: Patch at 5 million nodes
- **WHEN** a drawn area of about 300 elements is remeshed on a mesh of 4.6 million nodes, on 2 cores
- **THEN** the preview and the accepted patch each take under 2 s, and the boundary strings are unchanged

#### Scenario: Patch that moves the mesh's edge
- **WHEN** a patch fills water at an island of a labelled mesh
- **THEN** the boundary strings again cover the mesh's edge exactly, and those elsewhere keep their nodes and types

#### Scenario: Cut in two
- **WHEN** the last elements joining two parts are deleted
- **THEN** the smaller part is listed as not connected

#### Scenario: Memory
- **WHEN** 50 edits are made on a mesh of 4.6 million nodes
- **THEN** memory use does not grow by more than 100 MB

### Requirement: Channels one element wide
For elements with all three nodes on the boundary the system SHALL offer two remedies, in the walkthrough for one area and for
the whole mesh in one undo step, and on the command line:
- **refine**: put nodes between the banks by splitting the elements; the banks stay where they are;
- **delete**: remove the elements and any piece of at most N elements (default 50) that this cuts off.
It SHALL suggest refining where the channel joins a part of more than N elements to the rest, and deleting otherwise, with the
reason. Deleting SHALL NOT cut off a larger part, nor remove weir sides or constraint edges. The result SHALL have no
such element, pinched node or part cut off where a remedy was applied, and boundary labels SHALL be kept.

#### Scenario: A bay with a lagoon, a dead end and a pond
- **WHEN** Fix narrow channels runs "as suggested"
- **THEN** the channel to the lagoon is refined, the dead end and the pond's link (with the pond) are deleted, and one Undo
  brings everything back

#### Scenario: Delete refused
- **WHEN** Delete channel is pressed on the only channel to the lagoon
- **THEN** nothing is deleted and the message says to refine instead
