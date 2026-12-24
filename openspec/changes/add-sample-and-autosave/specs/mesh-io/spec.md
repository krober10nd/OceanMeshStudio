## ADDED Requirements

### Requirement: Exact copy of a mesh
The system SHALL write a mesh to a file of arrays and read it back with every coordinate, attribute, boundary string, weir pair, constraint edge
and fixed node the same to the last bit. The file SHALL hold arrays and text only, never code to run.

#### Scenario: Round trip
- **WHEN** a mesh with weirs, islands, constraint edges and nodal attributes is written and read
- **THEN** all of them are equal
