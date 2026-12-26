## ADDED Requirements

### Requirement: Places where the elevation model closes a channel
The system SHALL mark places where dry ground of at most 200 m lies across a channel between two waters that are not joined, or where a section carries less than 35% of what the channel does on both sides, and SHALL let the user lay a channel of a
given width and depth over the elevation models there, leave the place, or say that the model is right. Elevation files SHALL NOT be changed.

#### Scenario: A road over a culvert
- **WHEN** a channel is crossed by a 40 m wide road in the elevation model
- **THEN** the place is marked, and opening it gives later depths and checks a channel there

#### Scenario: A levee
- **WHEN** a narrow strip of ground lies between two waters that go on beside each other
- **THEN** it is not marked

### Requirement: Matching the mesh to a channel
The system SHALL propose, for every flagged stretch of a channel, a region from bank to bank reaching two channel widths past it, and depths for all its wet nodes, fitted together to the elevation model, the conveyance and a smooth change that fades
out at the region's ends. It SHALL add nodes only where depths are not enough, SHALL NOT move nodes that are there or change banks, land and weirs, and SHALL keep the largest time step unless told otherwise.

#### Scenario: Seen and adjusted first
- **WHEN** a channel is opened
- **THEN** its surroundings, the change of depth, the bed and the cross-sections are shown, the outline, reach, weight, limits and single depths can be changed, and the mesh changes only on Apply, as one undo step

#### Scenario: The sample harbor
- **WHEN** all flagged channels of the sample harbor are matched with the time step kept
- **THEN** no section loses more than 20%, and no node is added

### Requirement: Matched again with new depths
The system SHALL keep applied regions and corrections with the project and match them again whenever the mesh takes its depths, in the viewer and in `oceanmeshstudio build`, until the user takes them off the list.

#### Scenario: Depths interpolated again
- **WHEN** the depths are interpolated again after a channel was applied
- **THEN** the channel is matched again with the user's outline and settings
