# Mesh generation Specification

## Purpose
Making the triangle mesh from the domain and size function (meshgen.py, delaunay.py, constraints.py).

## Requirements

### Requirement: Generate
The system SHALL generate a mesh with DistMesh-style iterations keeping the triangulation between iterations (edge flips), fixed points, and constrained edges from lines resampled by the size function (OceanMesh2D high fidelity), stopping early when the mean minus 3 standard deviations of element quality reaches the target (0.85 by default), then clean it and make boundaries.

#### Scenario: ECGC mesh
- **WHEN** the ECGC example is generated with a 0.75 target
- **THEN** 81,657 nodes, mean quality about 0.95, in about 42 s on 2 cores

#### Scenario: Default target
- **WHEN** a mesh is generated with the default settings
- **THEN** generation stops once mean minus 3 standard deviations of quality reaches 0.85, or at the last iteration

### Requirement: Stop
The system SHALL stop any long build at the Stop button or Esc without leaving a half-made state.

#### Scenario: Stop generation
- **WHEN** Stop is pressed while generating
- **THEN** the job ends and the previous state stays

### Requirement: Constraints kept and dropped
The system SHALL enforce a constraint layer only in the nests it is assigned to (ticked in each nest's card; by default the finest nest whose outline holds the layer's centre, else the outer nest): resampled points where another nest decides the domain are left out first, as outside their nest, and lines are cut to the nests' surroundings before resampling. The system SHALL show, before generation, which constraint lines will be mesh edges and which pieces are dropped and why: kept (green, with their fixed points), dropped near the meshing boundary, dropped in a conflict with another constraint (within the collar or crossing), dropped as a piece too short, each with its own colour and a legend, with a per-layer table of points kept and dropped for each reason (and outside the nest) that fits the panel; the original lines are hidden while the preview is shown. After generation, segments that could not be made mesh edges SHALL be counted and marked.

#### Scenario: Dropped near the boundary
- **WHEN** a constraint line runs closer than half the local size to the shoreline for part of its length
- **THEN** that part is drawn as dropped near the boundary and counted against its layer, and the rest is drawn as kept

#### Scenario: Only in its nest
- **WHEN** a constraint layer that crosses the whole domain is assigned to nest 2
- **THEN** only its pieces inside nest 2 (and outside any finer nest) are resampled and kept; the rest is counted as outside its nest and not drawn
