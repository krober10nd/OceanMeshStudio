## MODIFIED Requirements

### Requirement: Named systems
The system SHALL accept EPSG codes (UTM 326xx/327xx/269xx/63xx, 3857, 3395, 5070, 6350, 3338, 6393, 3577, 9473, 3031, 3976, 3413, 3995, 32661, 32761), 'utm 18N', 'cpp lon0 lat0', 'geographic', WKT and .prj files; with pyproj installed any other EPSG code or WKT, including EPSG:5069 (NAD27 Conus Albers, which needs a datum shift); without it, an error that says pyproj would read it.

#### Scenario: Unknown code
- **WHEN** EPSG:2263 is given without pyproj
- **THEN** the message names pyproj as the way to use it

#### Scenario: NAD27 Albers
- **WHEN** EPSG:5069 is given without pyproj
- **THEN** the message names pyproj, and with pyproj installed it is read through pyproj
