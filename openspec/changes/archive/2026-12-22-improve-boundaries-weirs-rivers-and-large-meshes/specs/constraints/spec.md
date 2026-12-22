## MODIFIED Requirements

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

## ADDED Requirements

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
