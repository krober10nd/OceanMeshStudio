## ADDED Requirements

### Requirement: Layer pictures
Each row of the layer list SHALL have a small picture of its kind of data in the colours it has on the map: a line for lines, dots for points, coloured cells for grids, triangles for the mesh. It SHALL follow a change of colour, width or colour map at once, and
SHALL have a name for screen readers.

#### Scenario: Another colour map
- **WHEN** the mesh is coloured by size in place of quality
- **THEN** the mesh's picture takes the colours of the map used for size

#### Scenario: Line colour
- **WHEN** a shoreline is given another colour
- **THEN** the line in its row has that colour
