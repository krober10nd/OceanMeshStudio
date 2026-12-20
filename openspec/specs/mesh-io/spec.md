# Mesh input and output Specification

## Purpose
Reading and writing meshes and project files.

## Requirements

### Requirement: Read and write ADCIRC fort.14
The system SHALL read and write ADCIRC fort.14 (.14, .grd, .gr3) with open, land, island and weir boundaries (weir back faces and barrier columns kept), vectorised for multi-million-node meshes, writing identical bytes on Windows and macOS.

#### Scenario: Round trip
- **WHEN** a mesh with weir boundaries is written and read back
- **THEN** nodes, elements, depths and every boundary string are unchanged

### Requirement: SMS 2dm
The system SHALL read and write SMS (Surface-water Modeling System) .2dm with node strings.

#### Scenario: Open 2dm
- **WHEN** a .2dm file is opened
- **THEN** its triangles and node strings appear as a mesh with boundaries

### Requirement: SCHISM hgrid
The system SHALL write SCHISM hgrid.gr3 (land boundaries typed 0, islands 1; weirs written as land with a note) and, for a projected mesh, hgrid.ll beside it in longitude/latitude; both read back as fort.14-style files.

#### Scenario: Projected mesh to SCHISM
- **WHEN** a UTM mesh is saved with format SCHISM
- **THEN** hgrid.gr3 holds UTM coordinates and hgrid.ll the same mesh in longitude/latitude

### Requirement: WAVEWATCH III Gmsh
The system SHALL read and write Gmsh 2.0 ASCII .msh as WAVEWATCH III uses it (OceanMesh2D writeww3): nodes in longitude/latitude with depth, open boundary nodes as type-15 points, triangles as type 2.

#### Scenario: Save .msh
- **WHEN** a mesh with an open boundary is saved as grid.msh
- **THEN** the file lists the open boundary nodes as points and reads back with one open boundary

### Requirement: Project files
The system SHALL save and reopen the whole session (layers, nests, sizes, mesh) as a .om2c project file. A layer
removed before saving SHALL leave no path, id or reference in the file. A line layer with edits not yet saved to a
file SHALL be embedded in the project (its lines and attributes) and reopen as edited, still able to be saved next to
or over its original file.

#### Scenario: Reopen
- **WHEN** a saved project is opened
- **THEN** layers, nests and settings return as they were

#### Scenario: Unsaved shoreline edits
- **WHEN** a section of a shoreline is deleted, the project saved without saving the layer, and the project reopened
- **THEN** the shoreline shows the deletion and is marked "edited, not saved to a file"

### Requirement: Renumber on save
The system SHALL offer reverse Cuthill-McKee renumbering when saving.

#### Scenario: Bandwidth
- **WHEN** renumbering is ticked
- **THEN** the saved mesh has a smaller bandwidth and the message reports before and after
