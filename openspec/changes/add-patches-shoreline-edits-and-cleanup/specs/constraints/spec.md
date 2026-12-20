## ADDED Requirements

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

## MODIFIED Requirements

### Requirement: Constraint sets in generation
Generate mesh SHALL list the constraint set layers with ticks, by default the up-to-date set of each nest, and enforce
the ticked sets exactly as they are, hand edits included. A set SHALL show a red cross when the domain or size
function it was built from has changed. Rebuilding a set that has hand edits SHALL ask before discarding them. A set
that is out of date can still be used, and the generation log says so. A nest whose set was deleted SHALL have no
entry in the list, and generation SHALL enforce no constraints for that nest.

#### Scenario: Edited set used as is
- **WHEN** a node of a constraint set is moved by hand and the mesh is generated with that set ticked
- **THEN** the mesh has a node at the moved position and every edge of the set is a mesh edge

#### Scenario: Out of date
- **WHEN** a nest's h0 is changed after its constraint set was built
- **THEN** step 4 and the set's row show a red cross, and Rebuild on an edited set asks "Discard N hand edits?"
