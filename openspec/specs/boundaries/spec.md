# Boundaries Specification

## Purpose
Open, land, island and weir boundaries (boundary.py).

## Requirements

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

### Requirement: Reload keeps boundary layers
The system SHALL keep boundary layers marked as made here, with their colours, after a page reload.

#### Scenario: Reload
- **WHEN** the page reloads after generation
- **THEN** boundary layers show as boundaries, not as shoreline inputs
