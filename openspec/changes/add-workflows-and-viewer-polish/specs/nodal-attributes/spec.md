## MODIFIED Requirements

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
