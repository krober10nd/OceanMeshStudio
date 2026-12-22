# Constraints Specification

## Purpose
Constraint sets: constraint lines resampled by the size function, per nest, checked and edited by hand before generation (constraints.py).

## Requirements

### Requirement: Constraint sets per nest
The system SHALL build constraint sets as Build step 4 (Constraints), after Mesh size and before Generate mesh. A
constraint set is made for a nest from:
- the line layers with the constraint role (shorelines included) ticked for that nest;
- the domain and the size function.
Building follows OceanMesh2D high-fidelity meshing:
- lines are cut to the nest's surroundings;
- they are resampled by the size function;
- they are cleaned with the collar, the gap to the meshing boundary and the shortest piece (settings in the step).
A constraint is enforced only where its nest decides the domain. By default a layer is assigned to the finest nest
whose outline holds the layer's centre, else to the outer nest. Each set SHALL be a layer of nodes and edges, kept in
project files and exportable and importable as shapefiles or GeoJSON of lines whose vertices are exactly the set's
nodes (read back without resampling, so hand edits are kept).

#### Scenario: Build for a nest
- **WHEN** a shoreline layer is given the constraint role and ticked for nest 2, and step 4 is run after the size
  function
- **THEN** a constraint set layer for nest 2 appears, with nodes spaced by the size function along the shoreline
  inside nest 2 only

#### Scenario: Only in its nest
- **WHEN** a constraint layer that crosses the whole domain is assigned to nest 2
- **THEN** only its pieces inside nest 2 (and outside any finer nest) are resampled and kept; the rest is counted as
  outside its nest and not drawn

#### Scenario: Round trip
- **WHEN** a constraint set is exported as shapefiles and imported into a new project with the same domain
- **THEN** its nodes and edges are identical

### Requirement: Kept and dropped pieces
The system SHALL show, for each constraint set, which pieces are kept and which are dropped and why. Each fate has its
own colour and a legend:
- kept (green, with their fixed points);
- dropped near the meshing boundary;
- dropped in a conflict with another constraint (within the collar, or crossing);
- dropped as a piece too short.
A per-layer table that fits the panel SHALL count the points kept and dropped for each reason, and those outside the
nest. The original lines are hidden while a set is shown.

#### Scenario: Dropped near the boundary
- **WHEN** a constraint line runs closer than half the local size to the shoreline for part of its length
- **THEN** that part is drawn as dropped near the boundary and counted against its layer, and the rest is drawn as
  kept

### Requirement: Edit constraint sets by hand
The system SHALL let the user edit a constraint set's nodes and edges with the same interaction as Edit by hand:
- drag a node, or nudge it with the arrow keys;
- insert a node on an edge;
- delete a node (joining its neighbours) or an edge;
- join two nodes with an edge;
- split a chain;
- draw a new constraint line, resampled by the size function.
Each edit SHALL be checked at once and flagged on the map: spacing against the size function (closer than 0.5 or
farther than 1.5 times the local size), closer than half the local size to the meshing boundary, crossing another
edge. Each edit SHALL be undoable. Space pans and Esc leaves the tool, as elsewhere.

#### Scenario: Move a node
- **WHEN** a kept node is dragged to within 0.2 times the local size of its neighbour
- **THEN** the two edges at the node are flagged as too dense, and undo puts the node back

#### Scenario: Draw a line
- **WHEN** a new line is drawn across open water in the set's nest
- **THEN** it is resampled by the size function into nodes and edges that join the set, and any crossing with
  existing edges is flagged

### Requirement: Constraint sets in generation
Generate mesh SHALL list the constraint set layers with ticks, by default the up-to-date set of each nest, and enforce
the ticked sets exactly as they are, hand edits included. A set SHALL show a red cross when the domain or size
function it was built from has changed. A set without hand edits that is out of date SHALL also leave the
map and the Layers panel until it is rebuilt or used anyway; a set with hand edits SHALL stay listed in step 4 with the
number of edits. Rebuilding a set that has hand edits SHALL ask before discarding them. A set
that is out of date can still be used, and the generation log says so. A nest whose set was deleted SHALL have no
entry in the list, and generation SHALL enforce no constraints for that nest.

#### Scenario: Edited set used as is
- **WHEN** a node of a constraint set is moved by hand and the mesh is generated with that set ticked
- **THEN** the mesh has a node at the moved position and every edge of the set is a mesh edge

#### Scenario: Out of date
- **WHEN** a nest's h0 is changed after its constraint set was built
- **THEN** step 4 and the set's row show a red cross, and Rebuild on an edited set asks "Discard N hand edits?"

### Requirement: Delete constraint sets
The system SHALL let the user delete a constraint set from its layer row (the cross), from step 4 for one nest
(Delete set), or every set at once (Delete all sets). Deleting a set with hand edits SHALL ask first, naming the number
of edits. Deleting SHALL be one undo step. A deleted set SHALL leave Generate mesh's list, and its nest's step 4
SHALL show as not built. A mesh already generated SHALL keep its constraint edges.

#### Scenario: Delete one set
- **WHEN** nest 2's set, with 14 hand edits, is deleted and the question "Delete the set for nest 2 and its 14 hand
  edits?" is answered yes
- **THEN** the set's layer is gone, Generate mesh lists only nest 1's set, and Undo brings the set back with its edits

#### Scenario: Generate without it
- **WHEN** every constraint set is deleted and the mesh is generated
- **THEN** no constraint edges are enforced, the log says so, and step 4 shows its number

### Requirement: Weirs shown with the constraints
The Constraints step SHALL state the weirs that will be kept, with their number of node pairs, and draw them in magenta
with the constraint sets. Both faces of every weir of the domain SHALL be kept as mesh edges whichever sets are ticked,
because the weirs are cut out of the domain. A weir SHALL be changed by editing its crest line, not face by face.

#### Scenario: Weir shown
- **WHEN** the domain of a nest with one weir and one constraint line is built and step 4 is opened
- **THEN** the weir is drawn in magenta and named as kept, and the constraint line is in the set

#### Scenario: Weir only
- **WHEN** a nest has a weir and no constraint lines, and the sets are built
- **THEN** the message says that the weir is kept as mesh edges, and generation keeps every face edge

### Requirement: Check weirs
The system SHALL check the weirs when the domain is built, ring each problem on the map and list it as a link with its
reason:
- **errors**, which stop generation: a weir that crosses, or lies within one spacing of, another weir; crosses itself,
  the shoreline or a nest's edge; lies outside the water; is shorter than three spacings; or bends so sharply for its
  width that its faces fold over;
- **warning**: a width larger than the spacing along the weir.
For a weir that meets another, the shoreline or a nest's edge, the system SHALL suggest a repair, the weir cut back to be
clear by one spacing, shown on the map before it is accepted. It SHALL NOT change the user's lines without being asked.
A constraint line that meets a weir SHALL be cut back from it in the constraint set.

#### Scenario: Crossing weirs
- **WHEN** two weirs cross and the domain is built
- **THEN** the crossing is ringed and listed as an error naming both weirs, and Generate mesh is disabled with that reason

#### Scenario: Suggested repair
- **WHEN** the suggested fix is accepted and the domain is built again
- **THEN** the weir is two pieces clear of the other by at least one spacing, the check has no errors, and one Undo in
  Edit points restores the original line
