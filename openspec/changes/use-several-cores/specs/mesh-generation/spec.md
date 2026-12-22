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

### Requirement: Evening out the connections
After generation the connections SHALL be evened out unless the user turns it off: interior nodes brought to six neighbours where that makes
the mesh better, and nodes along the domain's boundary spaced in step with the sizes. The result SHALL be the same for any number of cores.

#### Scenario: Default
- **WHEN** a mesh is generated with the default settings
- **THEN** more than 80% of its interior nodes have six neighbours, no element is turned over, and the message says the share before and after
