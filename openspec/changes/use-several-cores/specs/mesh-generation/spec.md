## ADDED Requirements
### Requirement: Several processor cores
Building the domain, the size function and the mesh SHALL use the number of processor cores the user sets, all of them by default. The
result SHALL be the same bit for bit whatever the number. Stop SHALL work as on one core.

#### Scenario: Same mesh
- **WHEN** a design with two nests is built on 1, 2 and 5 cores
- **THEN** distances, sizes, nodes and elements are identical

#### Scenario: Triangulation in parts
- **WHEN** many points, some along straight sides, are triangulated in tiles
- **THEN** the triangles are those of the whole triangulation
