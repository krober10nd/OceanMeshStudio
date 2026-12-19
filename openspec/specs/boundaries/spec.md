# Boundaries Specification

## Purpose
Open, land, island and weir boundaries (boundary.py).

## Requirements

### Requirement: Make and edit boundaries
The system SHALL make boundaries from depth or by clicking, keep weirs (paired faces) and keep boundaries through merge, remesh and extract.

#### Scenario: Depth rule
- **WHEN** boundaries are made with a 5 m depth rule
- **THEN** open boundaries run along water deeper than 5 m at the mesh edge

### Requirement: Reload keeps boundary layers
The system SHALL keep boundary layers marked as made here, with their colours, after a page reload.

#### Scenario: Reload
- **WHEN** the page reloads after generation
- **THEN** boundary layers show as boundaries, not as shoreline inputs
