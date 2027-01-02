## ADDED Requirements

### Requirement: The mesh stays in view
While the view moves, the mesh SHALL be drawn as often as the computer can without stalling, and a part that comes into view SHALL be filled with a wider picture where there is a current one.

#### Scenario: Zooming out again
- **WHEN** a person zooms in, and then out again without resting
- **THEN** no part of the mesh in view is blank

#### Scenario: A change in between
- **WHEN** the mesh, its colours or a layer changed since the wider picture was made
- **THEN** that picture is not used
