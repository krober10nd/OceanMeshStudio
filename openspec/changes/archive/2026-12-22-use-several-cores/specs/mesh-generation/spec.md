## ADDED Requirements

### Requirement: Several processor cores
Building the domain, the size function and the mesh, opening, checking and saving meshes, putting elevation on the mesh and fixing problem
areas SHALL use the number of processor cores the user sets, all of them by default. The result SHALL be the same bit for bit whatever the
number. Stop SHALL work as on one core.

#### Scenario: Same mesh
- **WHEN** a design with two nests is built on 1, 2 and 5 cores
- **THEN** distances, sizes, nodes and elements are identical

#### Scenario: Same checks
- **WHEN** a mesh with every kind of problem is opened on 1, 2 and 5 cores
- **THEN** the problems, their values, every colouring and the drawing tiles are identical

#### Scenario: Triangulation in parts
- **WHEN** many points, some along straight sides, are triangulated in tiles
- **THEN** the triangles are those of the whole triangulation

### Requirement: Evening out the connections
After generation the connections SHALL be evened out unless the user turns it off: interior nodes brought to six neighbours where that makes
the mesh better, and nodes along the domain's boundary spaced in step with the sizes. The result SHALL be the same for any number of cores.

#### Scenario: Default
- **WHEN** a mesh is generated with the default settings
- **THEN** more than 80% of its interior nodes have six neighbours, no element is turned over, and the message says the share before and after

## MODIFIED Requirements

### Requirement: Generate
The system SHALL generate a mesh with DistMesh-style iterations, keeping the triangulation between iterations (edge
flips), with fixed points and constrained edges. The constrained edges come from the constraint sets chosen in
Generate mesh (none, one or several; by default the up-to-date set of each nest) and are used exactly as given; with
sets built and none ticked, no constraints are enforced. Generation SHALL stop early when the mean minus 3 standard
deviations of element quality reaches the target (0.85 by default), then even out the connections (see Evening out the
connections; on by default), then optionally clean the mesh and optionally make boundaries (unticked by default). The mesh SHALL record its constraint segments, and their nodes are fixed. Cleaning
SHALL NOT move or delete a constraint node or remove a constraint edge. The log SHALL report the constraint edges
present after generation and after cleaning, and SHALL name any step that removed one.

#### Scenario: ECGC mesh
- **WHEN** the ECGC example with its New York inset is generated with the default settings, a gradation of 0.2, GSHHS and ETOPO2
- **THEN** about 113,000 nodes, mean quality about 0.98, in about 80 s on 2 cores

#### Scenario: Default target
- **WHEN** a mesh is generated with the default settings
- **THEN** generation stops once mean minus 3 standard deviations of quality reaches 0.85, or at the last iteration

#### Scenario: Cleaning keeps constraints
- **WHEN** a mesh with a constraint set is generated with "clean afterwards" ticked
- **THEN** the log reads "constraint edges: N of N after generation, N of N after cleaning" with the same N throughout

#### Scenario: Constraints kept after reload
- **WHEN** that mesh is saved as a project, reopened and improved automatically
- **THEN** every constraint segment is still an edge and no constraint node has moved

#### Scenario: Only constraint edges are locked
- **WHEN** two fixed nodes that are not a constraint segment share an edge whose flip raises quality
- **THEN** the flip is allowed

#### Scenario: None ticked
- **WHEN** constraint sets are built and every one is unticked in Generate mesh
- **THEN** the mesh has no constraint edges and the log says none were chosen
