## ADDED Requirements

### Requirement: Points while they are made
`generate` SHALL hand over its points after every round of rows and of iterations to whoever asks, without changing them afterwards and without any effect on the mesh.

#### Scenario: Same mesh
- **WHEN** a mesh is generated with and without `on_points`
- **THEN** its nodes and elements are the same to the last bit
