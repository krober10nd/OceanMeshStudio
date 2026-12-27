## ADDED Requirements

### Requirement: Making a place allow a time step
The system SHALL propose, for every place that holds the time step down, a change inside an outline round it: nodes moved apart, then edges flipped, then nodes removed, each only where the ones before are not enough, and the bed made shallower only when
the user asks for it and only for what is left. It SHALL NOT change anything outside the outline, SHALL keep shorelines (but for nodes where they are nearly straight), weirs, kept lines and fixed nodes, and SHALL NOT make an element worse than the
quality given, or than the worst there was.

#### Scenario: A short edge in deep water
- **WHEN** two nodes lie much closer together than those round them
- **THEN** they are moved apart as far as the time step needs, and no node is removed

#### Scenario: Seen and adjusted first
- **WHEN** a place is opened
- **THEN** the mesh as proposed and as it is, the time step each element allows, the bed and what the channel carries are shown, the outline, what may be done and the limits can be changed, and the mesh changes only on Apply, as one undo step

#### Scenario: Out of reach
- **WHEN** a place cannot be made to allow the time step
- **THEN** the view says why, and shows what can be had

### Requirement: A shallower bed
The system SHALL raise nodes over short edges no more than the time step needs and no more than a share of their depth that the user sets, fading out smoothly around, and SHALL show how much flow the channel there loses.

#### Scenario: The limit is reached
- **WHEN** a node would have to come up by more than the limit
- **THEN** it comes up to the limit, the others only as far as helps with it, and the place is said not to be reached

### Requirement: Removing nodes leaves the rest alone
Limiting the Courant number by removing nodes SHALL move no node farther than three rings from a removed one.

#### Scenario: One short edge
- **WHEN** one node is removed from a mesh
- **THEN** nodes away from it stay exactly where they were
