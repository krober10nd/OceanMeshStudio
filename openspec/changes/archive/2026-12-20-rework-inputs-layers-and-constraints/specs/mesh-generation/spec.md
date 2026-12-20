## MODIFIED Requirements

### Requirement: Generate
The system SHALL generate a mesh with DistMesh-style iterations, keeping the triangulation between iterations (edge
flips), with fixed points and constrained edges. The constrained edges come from the constraint sets chosen in
Generate mesh (none, one or several; by default the up-to-date set of each nest) and are used exactly as given.
Generation SHALL stop early when the mean minus 3 standard deviations of element quality reaches the target (0.85 by
default), then optionally clean the mesh and optionally make boundaries (unticked by default). The mesh SHALL record
its constraint segments. Cleaning SHALL NOT move or delete a constraint node or remove a constraint edge. The log
SHALL report the constraint edges present after generation and after cleaning, and SHALL name any step that removed
one.

#### Scenario: ECGC mesh
- **WHEN** the ECGC example is generated with a 0.75 target
- **THEN** 81,657 nodes, mean quality about 0.95, in about 42 s on 2 cores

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

## REMOVED Requirements

### Requirement: Constraints kept and dropped
**Reason**: Constraints become their own Build step and capability.
**Migration**: The requirement is restated, with editing added, in the `constraints` capability ("Constraint sets
per nest" and "Kept and dropped pieces").
