# Nodal attributes (fort.13) Specification

## Purpose
ADCIRC nodal attributes as node values that follow every mesh edit (nodal.py).

## Requirements

### Requirement: Attributes
The system SHALL support Manning's n, quadratic friction, surface canopy coefficient, directional wind roughness (12 values), tau0, eddy viscosity, surface submergence state, initial river elevation, advection state, subgrid barrier, elemental slope limiter, sea surface height above geoid and internal tide friction (3 values), plus any attribute read from a fort.13.

#### Scenario: Colour by attribute
- **WHEN** an attribute is set
- **THEN** the mesh can be coloured by it (largest of several values for directional ones)

### Requirement: Ways to set
The system SHALL set an attribute to one value everywhere, inside or outside polygons (selected area or polygon layer), from a raster, by OceanMesh2D Calc_tau0 (0.03; beyond 2 km node spacing 0.02 up to 10 m deep, 0.005 deeper), or from land cover, each undoable.

#### Scenario: Polygon
- **WHEN** Manning's n 0.035 is set inside a drawn area
- **THEN** only nodes inside change; the rest keep the default 0.02

### Requirement: Land cover
The system SHALL compute Manning's n and canopy as table values averaged over pixels within half each node's mean edge length, and directional wind roughness by the ADCIRCModules algorithm (pixels within 10 km, Gaussian weights sigma 6 km, 12 upwind sectors from wind-to-east counter-clockwise; node's own pixel in weights only) as FFT correlations on a working cell (default 90 m), matching ADCIRCModules' loop to 1e-6 at native cells.

#### Scenario: Forest to the west
- **WHEN** land cover has forest west of the nodes
- **THEN** sector 0 (wind to the east) is rougher than sector 6

### Requirement: Lookup tables
The system SHALL read land-cover tables as text (class, Manning's n, canopy, z0, name; a 'default' row): NLCD and C-CAP (OceanMesh2D Manning's n and canopy, SMS Directional Roughness Tool z0) and ESA WorldCover (carried over from NLCD classes, a starting point), or any user file. The land-cover panel SHALL show the chosen table, including its default row, let the user edit its values, use the edited values when applying, and save them as a table file. Each attribute's default value SHALL be shown and editable.

#### Scenario: Custom table
- **WHEN** a user table for another region is chosen
- **THEN** its values are used

#### Scenario: Inspect the default mapping
- **WHEN** Manning's n from land cover with the NLCD table is chosen
- **THEN** the panel lists every NLCD class with its Manning's n (e.g. 41 Deciduous forest 0.100) and the default row 0.020

#### Scenario: Edit and save
- **WHEN** class 90 (woody wetlands) is changed from 0.100 to 0.120, applied, and the table saved and read back
- **THEN** nodes in class 90 get 0.120 and the saved file gives 0.120 for class 90

### Requirement: fort.13 files
The system SHALL write fort.13 with each attribute's most common value as default (or a given one) and read fort.13 onto a mesh with the same node count.

#### Scenario: Round trip
- **WHEN** attributes are written and read onto a copy
- **THEN** every value matches
