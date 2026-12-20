## MODIFIED Requirements

### Requirement: Layers
The system SHALL list layers in groups (mesh, inputs, built, other, imagery) with per-layer settings, and with 'follow' move the right pane to the matching section (can be turned off). Every vector and raster input layer SHALL show its coordinate system and horizontal resolution in its own units: cell size for rasters (with the size in metres alongside when the units are degrees) and the median and smallest point spacing for vector layers. A shoreline layer SHALL NOT be drawn inside nests that do not use it, and its row SHALL say which nests use it.

#### Scenario: Follow
- **WHEN** a nest's layer is clicked
- **THEN** the nest's card is shown

#### Scenario: Raster in degrees
- **WHEN** SRTM15+ (15 arc-second cells, longitude/latitude) is added
- **THEN** its row shows "longitude/latitude", 0.00417 degrees, and about 460 m north-south

#### Scenario: Projected vector layer
- **WHEN** a shoreline in UTM zone 18N is added
- **THEN** its row shows "UTM zone 18N" and the median and smallest point spacing in metres

#### Scenario: Outer shoreline hidden in a nest
- **WHEN** GSHHS is used by nest 1 and a detailed shoreline by nest 2
- **THEN** GSHHS is not drawn inside nest 2's outline
