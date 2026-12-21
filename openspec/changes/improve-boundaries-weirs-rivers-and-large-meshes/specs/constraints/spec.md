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

### Requirement: Weirs in constraint sets
Building a nest's constraint set SHALL include its weirs: both faces and the tips, drawn in magenta with their own legend
entry and counted in the per-layer table. Moving a face node by hand SHALL move its partner on the other face. Weir faces
SHALL NOT be dropped for lying near the meshing boundary.

#### Scenario: Weir shown as a constraint
- **WHEN** step 4 is run for a nest with one weir and one constraint line
- **THEN** the set shows both, and the table has a row for the weir with its kept points

#### Scenario: Weir only
- **WHEN** a nest has a weir and no constraint lines
- **THEN** step 4 can be built and the set holds the weir

### Requirement: Check weirs and constraints together
The system SHALL check weirs, constraint lines, shorelines and nest edges against each other when the domain and the
constraint sets are built, mark each problem on the map and list it as a link with its reason:
- **errors**, which stop generation: a weir that crosses, or lies within one spacing of, another weir; crosses itself;
  crosses a constraint line, the shoreline or a nest's edge; or is shorter than three spacings;
- **warnings**: a bend too sharp for the weir's width; a width larger than the spacing along it.
Where a repair is safe the system SHALL offer it and preview it: cut one weir back on both sides of a crossing, or cut a
constraint line back from a weir. It SHALL NOT change the user's lines without being asked.

#### Scenario: Crossing weirs
- **WHEN** two weirs cross and the domain is built
- **THEN** the crossing is marked and listed as an error naming both weirs, and Generate mesh is disabled with that reason

#### Scenario: Repair
- **WHEN** "cut the second weir back" is accepted
- **THEN** the second weir becomes two weirs clear of the first by at least one spacing, the check has no errors, and
  one Undo restores the original line
