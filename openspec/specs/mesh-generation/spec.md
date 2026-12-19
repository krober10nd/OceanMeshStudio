# Mesh generation Specification

## Purpose
Making the triangle mesh from the domain and size function (meshgen.py, delaunay.py, constraints.py).

## Requirements

### Requirement: Generate
The system SHALL generate a mesh with DistMesh-style iterations keeping the triangulation between iterations (edge flips), fixed points, and constrained edges from lines resampled by the size function (OceanMesh2D high fidelity), then clean it and make boundaries.

#### Scenario: ECGC mesh
- **WHEN** the ECGC example is generated
- **THEN** 81,657 nodes, mean quality about 0.95, in about 42 s on 2 cores

### Requirement: Stop
The system SHALL stop any long build at the Stop button or Esc without leaving a half-made state.

#### Scenario: Stop generation
- **WHEN** Stop is pressed while generating
- **THEN** the job ends and the previous state stays
