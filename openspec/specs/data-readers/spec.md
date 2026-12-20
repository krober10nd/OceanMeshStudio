# Data readers Specification

## Purpose
Elevation models and other rasters with numpy alone (geodata.py, tiff.py, h5lite.py).

## Requirements

### Requirement: Rasters
The system SHALL read GeoTIFF (common compressions; rasterio optional for others), netCDF-3 and netCDF-4/HDF5 grids (deflate, shuffle, B-tree v1 chunks), lazily by window, with a preview cache (~/.cache/oceanmeshstudio, OCEANMESHSTUDIO_CACHE).

#### Scenario: SRTM15+
- **WHEN** the 6.5 GB SRTM15_V2.7.nc is added
- **THEN** its 226,125 chunks are indexed in under a second and the ECGC window reads in under half a second

### Requirement: Bathymetry
The system SHALL interpolate topography and bathymetry onto the mesh (OceanMesh2D cell averaging or linear) from one elevation model or a stack, each model's values averaged at its own cell size for the nodes it covers.

#### Scenario: Topobathy fill
- **WHEN** depths are interpolated
- **THEN** the mesh can be shaded blue-brown-green about datum 0

#### Scenario: From a stack
- **WHEN** depths are interpolated from a stack of a coarse and a fine model
- **THEN** nodes on the fine model take its values and the rest the coarse model's

### Requirement: Elevation model stacks
The system SHALL combine two or more elevation models into an ordered stack in which later models take precedence wherever they have data (OceanMesh2D `msh.interp` with a cell array), ordered coarsest to finest by default and reordered, included or left out in an Elevation models window that shows each model's footprint, cell size and coordinate system. The stack SHALL be virtual: no merged copy is made, and each lookup reads only the windows it needs from each member. Stacks SHALL be kept in project files.

#### Scenario: Finest wins
- **WHEN** a 15 arc-second global model and a 10 m regional model are loaded in that order and a node lies on both
- **THEN** the node takes the regional value

#### Scenario: Holes filled
- **WHEN** the regional model has no data at a node inside its footprint
- **THEN** the node takes the global value

#### Scenario: Reorder
- **WHEN** the global model is dragged below the regional one
- **THEN** nodes on both take the global value

#### Scenario: Bounded memory
- **WHEN** a stack containing the 6.5 GB SRTM15_V2.7.nc is used for the ECGC mesh
- **THEN** only windows under the mesh are read and the whole grid is never loaded
