# Sizing functions and domain Specification

## Purpose
Nests, the meshing domain, OceanMesh2D size functions and estimates (domain.py, edgefx.py, grid.py).

## Requirements

### Requirement: Multiscale nests
The system SHALL build a domain from nests (outline, shorelines, elevation models, h0, sizing options; boxes that rotate with a tilt dial, polygon edges bowed into arcs), with gradation or blend-width transitions.

#### Scenario: ECGC
- **WHEN** File > Example region: ECGC is built with GSHHS and SRTM15+
- **THEN** the outer nest (1 km) and the New York inset (30 m) build in about 9 s

### Requirement: Size functions
The system SHALL compute OceanMesh2D size functions: distance, feature size, wavelength, slope, channels, maximum size, attractors, Courant limit and gradation, shown as banded colours with GeoTIFF export.

#### Scenario: Estimate after building
- **WHEN** the ECGC size function is built
- **THEN** it reports about 85,115 nodes

### Requirement: Estimate before meshing
The system SHALL estimate the node count from nest settings in seconds by building at h0 x f, 2f and 4f (grids near 2 million cells) and extrapolating along a log-log quadratic, per nest, with what halving or doubling h0 gives.

#### Scenario: ECGC quick estimate
- **WHEN** Estimate nodes is pressed for ECGC
- **THEN** about 87,353 nodes in about 4 s (the mesh has 81,657)
