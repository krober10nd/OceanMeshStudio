## MODIFIED Requirements

### Requirement: Make and edit boundaries
The system SHALL make boundaries from depth or by clicking, keep weirs (paired faces) and keep boundaries through
merge, remesh and extract. Mesh generation SHALL NOT make boundaries unless "make boundaries" is ticked in Generate
mesh, which is unticked by default. Weir pairs defined by the nests are still made.

#### Scenario: Depth rule
- **WHEN** boundaries are made with a 5 m depth rule
- **THEN** open boundaries run along water deeper than 5 m at the mesh edge

#### Scenario: None by default
- **WHEN** a mesh is generated with the default settings
- **THEN** it has no open, land or island boundaries, and Next steps offers Boundaries...
