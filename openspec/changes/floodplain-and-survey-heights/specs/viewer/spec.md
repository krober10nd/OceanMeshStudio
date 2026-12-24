## ADDED Requirements

### Requirement: Heights from surveyed points
The system SHALL give weir crests, nodes on kept lines or every node near the points the heights of an xyz file, in any order of its lines, with the points' coordinate system, unit, direction and an added datum shift, taking the height beside each
node or the mean, highest or lowest of its stretch. It SHALL show what it would do first, count what got no height, leave the ground beside a weir alone, offer to hold crests above the ground, and set the heights again after generation and
depths when kept, also in a project built from the command line.

#### Scenario: Generated again
- **WHEN** crests were set from a file and kept, and the mesh is generated again
- **THEN** the new mesh has the file's crests

### Requirement: Checks of trust together
The channels, the time step and the quality report SHALL stand together under one heading in stage 2.
