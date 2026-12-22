# Mesh quality and improvement Specification

## Purpose
Issue detection, operators and the walkthrough (issues.py, operators.py, patch.py, pipeline.py).

## Requirements

### Requirement: Issue markers
The system SHALL detect and mark inverted or zero-area elements, empty one-element holes, low quality, small and large angles, high and low valence and large area change, with a legend; unticked categories are neither drawn nor suggested.

#### Scenario: Turn a category off
- **WHEN** Small angle is unticked
- **THEN** its markers vanish and the walkthrough skips them

### Requirement: Operators
The system SHALL provide untangle, fill holes, delete dangling, make traversable, keep largest piece, delete poor
boundary, collapse thin, valence fixes, flips, smoothers and evening out the connections (`regularize`), on the whole mesh, a selected area or a patch, carrying
node attributes along. "Remesh the drawn area" in Mesh operations SHALL use the same code as the Patch tool's Remesh.

#### Scenario: Patch
- **WHEN** an operator runs on a selected area
- **THEN** only that area changes and can be undone

#### Scenario: Same remesh in both places
- **WHEN** the same area is remeshed from Mesh operations and from the Patch tool with the same size setting
- **THEN** the two results are identical

### Requirement: Walkthrough with review estimate
The system SHALL visit problem areas worst first (N), improve (R), and show each change before and after with how likely it needs
review (from what the server records about the change; boundary-string nodes count only when the boundary changes). *Fix the obvious
ones* SHALL do this for every area, keeping changes under a chosen level by itself and setting the rest aside, or ending at the first of
them, as the user chooses (see Many problem areas at the same time). The page and the server SHALL judge changes by the same rules.

#### Scenario: ECGC batch
- **WHEN** Fix the obvious ones runs at 'routine' on the ECGC mesh of 113,000 nodes as the iterations leave it
- **THEN** 241 changes are kept and 6 set aside, and flagged items go from 888 to 32

#### Scenario: One needs review
- **WHEN** it runs without "set aside" and a change is above the chosen level
- **THEN** changes under the level in that round are kept, the run ends, and that change is shown for review

### Requirement: Ready-to-simulate gate
The system SHALL warn before saving a mesh with invalid elements.

#### Scenario: Invalid mesh
- **WHEN** Save is pressed with an inverted element
- **THEN** the viewer asks first

### Requirement: Patches in Edit by hand
Edit by hand SHALL offer a Patch tool. The user draws a polygon or box, chooses what to do, and previews the result:
- **Fill empty space**: mesh the part of the area that is inside the meshing region and holds no elements;
- **Remesh**: replace the elements whose centres are inside the area;
- **Both**: do both in one step.
The patch SHALL:
- join the existing mesh edge to edge, reusing its nodes on the patch's edge, and never leave a gap or an overlap;
- follow the meshing boundary where the drawn area reaches past it (when a domain is built);
- take element sizes from the size function when one is built and up to date, else from the neighbouring elements,
  or from a typed size in metres;
- keep constraint segments, weirs, depths, nodal attributes, and boundary strings away from the patch;
- be shown with its element qualities before it is accepted, and be accepted or discarded as one undoable step.
Patches are for small areas: an area that would remove or add more than 20,000 elements SHALL ask first, naming the
element count and Generate mesh, and then run if the user goes ahead. `oceanmeshstudio patch` (which needs
`--allow-large` above the limit) and `meshops.patch()` SHALL do the same.

#### Scenario: Fill a gap along a creek
- **WHEN** a polygon is drawn over an empty strip between the mesh and the meshing boundary in a tidal creek, and
  Fill empty space is previewed and accepted
- **THEN** the strip is meshed out to the meshing boundary, every new element shares its edges with the mesh or the
  boundary, the mesh has no inverted elements, and one Undo removes the patch

#### Scenario: Remesh poor elements
- **WHEN** a box is drawn over elements of quality 0.4 to 0.6 and Remesh is accepted with the size function
- **THEN** those elements are replaced, the smallest quality in the box rises, and the median new element size is
  within 12 % of the size function, most of them within 25 %

#### Scenario: Large area
- **WHEN** a polygon covering 50,000 elements is remeshed
- **THEN** the viewer asks first, naming the element count and Generate mesh, fills nothing until the answer is Go
  ahead, and then makes the patch as one undo step

#### Scenario: Constraints kept
- **WHEN** a patch is drawn across a constraint segment
- **THEN** every constraint segment is still a mesh edge after the patch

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

### Requirement: Evening out as an operator
The operator `regularize` SHALL bring interior nodes of any open mesh to six neighbours where that makes it better. Boundary nodes, fixed nodes,
constraint edges, weirs and locked elements SHALL stay.

#### Scenario: On an open mesh
- **WHEN** it runs on a whole mesh where 72% of the interior nodes have six neighbours
- **THEN** more than 80% have six, mean quality is higher, no element is turned over, the boundary is unchanged, and one Undo takes it back

### Requirement: Edits of part of a large mesh keep every element the right way round
Putting an edited part back into a large mesh SHALL store every element with its own order of nodes.

#### Scenario: Numbers used again
- **WHEN** new nodes take the numbers of removed ones and a new element has the three numbers of an old one in the other order
- **THEN** the element is stored in its own order and is not inverted

### Requirement: Many problem areas at the same time
*Fix the obvious ones* SHALL improve areas that do not touch at the same time on the processor cores the user sets, keep the changes at or under
the chosen likelihood of needing review, and list or show the others. The mesh SHALL be the same for any number of cores.

#### Scenario: One and two cores
- **WHEN** a mesh is fixed on 1 core and on 2
- **THEN** nodes, elements and the list of changes set aside are identical, and the checks equal a check of the whole mesh

#### Scenario: Undo
- **WHEN** a run of three rounds is undone three times
- **THEN** the mesh is as it was before the run

#### Scenario: Helpers cannot be started
- **WHEN** no second program can be started
- **THEN** the work is done in the viewer itself, with the same result

### Requirement: Elements measured on the sphere
Quality, angles, areas and steps in area of a mesh in longitude and latitude SHALL be measured on the sphere, not on a flat map, so that they do not
depend on the rest of the mesh or on where it lies.

#### Scenario: Large elements of a global mesh
- **WHEN** an element 490 km across is checked in a whole-globe mesh and in a small mesh of its surroundings
- **THEN** its quality, angles and step in area are the same, and those of the triangle on the sphere
