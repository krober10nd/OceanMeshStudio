## ADDED Requirements

### Requirement: Build a project without the viewer
The system SHALL build the mesh of a saved project from the command line and from Python, and the mesh SHALL be the same to the last bit as the one
the viewer makes from it. Settings of one nest, of all nests and of the generation SHALL be changeable for a run without changing the project, and all sizes
together by a factor. Depths from the project's elevation models and boundaries SHALL be added unless left out. Before any work is done the
system SHALL stop with a message when a data file is missing, a setting or nest does not exist, or the output exists and may not be replaced.
It SHALL be able to give only the expected number of nodes. The command SHALL end with a code other than 0 when no mesh was written.

#### Scenario: Same as the viewer
- **WHEN** a project is generated in the viewer and built from the command line with no changes
- **THEN** the nodes and elements of the two meshes are equal

#### Scenario: One nest finer
- **WHEN** `--set harbor.h0=30` is given
- **THEN** only that nest's smallest size changes, and the project file stays as it was

#### Scenario: Plain setting with two nests
- **WHEN** `--set h0=30` is given for a project with two nests
- **THEN** nothing is built and the message names the nests and `all`
