## MODIFIED Requirements

### Requirement: Project files
The system SHALL save and reopen the whole session (layers, nests, sizes, mesh) as a .om2c project file. A layer
removed before saving SHALL leave no path, id or reference in the file. A line layer with edits not yet saved to a
file SHALL be embedded in the project (its lines and attributes) and reopen as edited, still able to be saved next to
or over its original file. The mesh's nodal attributes SHALL be kept: a fort.13 beside the project's mesh, with each
attribute's units, label and any default the user set, restored when the project is opened.

#### Scenario: Reopen
- **WHEN** a saved project is opened
- **THEN** layers, nests and settings return as they were

#### Scenario: Unsaved shoreline edits
- **WHEN** a section of a shoreline is deleted, the project saved without saving the layer, and the project reopened
- **THEN** the shoreline shows the deletion and is marked "edited, not saved to a file"

#### Scenario: Nodal attributes
- **WHEN** Manning's n is set to 0.031 and advection state's default to -3, and the project is saved and reopened
- **THEN** every node has Manning's n 0.031 and advection state's default is still -3, as set by the user

### Requirement: SCHISM hgrid
The system SHALL write SCHISM hgrid.gr3 (land boundaries typed 0, islands 1; weirs written as land with a note) and, for
a projected mesh, hgrid.ll beside it in longitude/latitude; both read back as fort.14-style files. Neither file SHALL
be replaced unless overwrite is chosen, and both are checked before either is written.

#### Scenario: Projected mesh to SCHISM
- **WHEN** a UTM mesh is saved with format SCHISM
- **THEN** hgrid.gr3 holds UTM coordinates and hgrid.ll the same mesh in longitude/latitude

#### Scenario: Existing hgrid.ll
- **WHEN** hgrid.ll exists and overwrite is not chosen
- **THEN** nothing is written and the message names hgrid.ll

### Requirement: WAVEWATCH III Gmsh
The system SHALL read and write Gmsh 2.0 ASCII .msh as WAVEWATCH III uses it (OceanMesh2D writeww3): nodes in
longitude/latitude with depth, open boundary nodes as type-15 points, triangles as type 2. A planar mesh SHALL be
written only with its nodes' longitude/latitude, and is refused otherwise.

#### Scenario: Save .msh
- **WHEN** a mesh with an open boundary is saved as grid.msh
- **THEN** the file lists the open boundary nodes as points and reads back with one open boundary

#### Scenario: Planar mesh
- **WHEN** a mesh in metres is written as .msh without longitude/latitude
- **THEN** it is refused with a message saying the format needs longitude/latitude
