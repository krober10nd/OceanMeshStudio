# Data readers Specification

## Purpose
Elevation models and other rasters with numpy alone (geodata.py, tiff.py, h5lite.py).

## Requirements

### Requirement: Rasters
The system SHALL read GeoTIFF (common compressions; rasterio optional for others), netCDF-3 and netCDF-4/HDF5 grids
(deflate, shuffle, B-tree v1 chunks), lazily by window, with a preview cache (~/.cache/oceanmeshstudio,
OCEANMESHSTUDIO_CACHE). GeoTIFF reads that touch many compressed blocks SHALL be decoded in parallel worker
processes. LZW SHALL be decoded with numpy (35 to 45 MB/s on elevation data on the 2-core test machine, against 3 to 8
MB/s for a plain Python loop); when imagecodecs is installed, the system SHALL use its decoder instead. Adding a raster SHALL report progress and SHALL stop at the Stop button without adding the layer.

#### Scenario: SRTM15+
- **WHEN** the 6.5 GB SRTM15_V2.7.nc is added
- **THEN** its 226,125 chunks are indexed in under a second and the ECGC window reads in under half a second

#### Scenario: Parallel read matches a serial read
- **WHEN** a window of an LZW-compressed tiled GeoTIFF spanning 200 blocks is read with and without worker processes
- **THEN** the two arrays are identical

#### Scenario: Stop while adding
- **WHEN** Stop is pressed while a large raster is being added
- **THEN** reading ends within a few seconds and no layer is added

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

### Requirement: Overviews and fast copy
The system SHALL read reduced-resolution levels of a GeoTIFF:
- levels stored in the file, and levels in a `.ovr` file beside it;
- for any read with a step, from the coarsest level whose decimation factor does not exceed the step, so previews
  never decode the full-resolution grid when a level is available.
The system SHALL offer a fast copy of a slow raster: one written once into the cache as Deflate-compressed 512 x 512
tiles with overview levels 2 to 64. After it is made, the layer reads from it. The system SHALL show the disk space
the copy needs before making it, and SHALL make it only when the user asks. It SHALL offer the copy for LZW or
uncompressed files over 1 GB when imagecodecs is not installed. The command line SHALL offer the same
(`oceanmeshstudio fastcopy <file>`).

#### Scenario: FEMA Region 3 preview from overviews
- **WHEN** `FEMA_R3_DEM_v1_10m_NAD83_2011.tif` (32,556 x 38,159 cells, LZW, with a 1.19 GB `.ovr`) is added
- **THEN** its preview is read from the 16x level of the `.ovr` (about 2,000 x 2,400 cells) instead of decoding the
  whole grid, and kept in the preview cache for the next time

#### Scenario: Overview equals decimated full read
- **WHEN** a test GeoTIFF with overview levels 2, 4 and 8 written from known data is read with step 8
- **THEN** the values come from the 8x level and match that level's data

#### Scenario: Fast copy
- **WHEN** a fast copy of an LZW GeoTIFF is made and a 2,000 x 2,000 window is read at full resolution
- **THEN** the values equal those of the original, and the read is at least twice as fast as from the original with
  the built-in decoder (3.7 times on the 2-core test machine)

### Requirement: Bilinear by default
Putting elevation on mesh nodes SHALL use bilinear interpolation unless cell averaging is chosen, in the viewer, the
command line and Python. When the median element is more than 4 elevation cells wide, the panel SHALL say that bilinear
skips what lies between nodes and offer cell averaging. The method used SHALL be recorded in the mesh's history. A
project SHALL keep the method it was saved with.

#### Scenario: Default
- **WHEN** Interpolate bathymetry is opened in a new session, or `grid_data` is called with no method
- **THEN** the method is bilinear

#### Scenario: Coarse mesh on a fine model
- **WHEN** a mesh with 1 km elements is given a 30 m elevation model
- **THEN** the panel shows the note and the offer, and still uses bilinear unless it is changed
