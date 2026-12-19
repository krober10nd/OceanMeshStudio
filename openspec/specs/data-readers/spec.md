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
The system SHALL interpolate topography and bathymetry onto the mesh (OceanMesh2D cell averaging or linear) from one or more elevation models.

#### Scenario: Topobathy fill
- **WHEN** depths are interpolated
- **THEN** the mesh can be shaded blue-brown-green about datum 0
