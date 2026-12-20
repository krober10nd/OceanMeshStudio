# Sizing functions and domain Specification

## Purpose
Nests, the meshing domain, OceanMesh2D size functions and estimates (domain.py, edgefx.py, grid.py).

## Requirements

### Requirement: Multiscale nests
The system SHALL build a domain from nests (outline, shorelines, elevation models or an elevation model stack, h0, sizing options; boxes that rotate with a tilt dial, polygon edges bowed into arcs), with gradation or blend-width transitions. A nest's elevation models SHALL be applied in order with later ones taking precedence where they have data, coarsest to finest by default. Each nest SHALL use only the shoreline layers assigned to it: inside a nest, its outline and its own shorelines alone decide what is meshed (as each nest's geodata in OceanMesh2D), so the meshing boundary there follows them. Shoreline smoothing SHALL say that 0 or 1 turns it off and be off by default for nests after the first.

#### Scenario: ECGC
- **WHEN** File > Example region: ECGC is built with GSHHS and SRTM15+
- **THEN** the outer nest (1 km) and the New York inset (30 m) build in about 9 s

#### Scenario: Fine model in a nest
- **WHEN** a nest uses SRTM15+ and a finer regional model loaded after it
- **THEN** the nest's size function and shoreline-from-elevation use the regional values where it has data

#### Scenario: Nest's own shoreline
- **WHEN** the outer nest uses a coarse shoreline and an inner nest a detailed one that differs from it
- **THEN** inside the inner nest the meshing boundary follows only the detailed shoreline, and the coarse shoreline is not drawn there

#### Scenario: Default assignment
- **WHEN** a shoreline layer lying inside nest 2's outline is added to a two-nest design
- **THEN** it is used by nest 2 only, and the nest card shows it ticked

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
