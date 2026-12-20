# Coordinate systems Specification

## Purpose
Placing data and meshes on the map and converting between systems (crs.py).

## Requirements

### Requirement: Built-in projections
The system SHALL convert with numpy alone between longitude/latitude and: UTM, transverse Mercator, Lambert conformal conic, Albers equal-area conic, polar stereographic (variants A and B), Mercator, Web Mercator and ADCIRC's CPP (x = R (lon - lon0) cos lat0, y = R lat, R = 6378206.4 m), matching Snyder (1987) worked examples to 0.5 m.

#### Scenario: Snyder Albers
- **WHEN** 35N 75W is projected with Clarke 1866, standard parallels 29.5 and 45.5, origin 23N 96W
- **THEN** x = 1885472.7 m and y = 1535925.0 m within 0.5 m

### Requirement: Named systems
The system SHALL accept EPSG codes (UTM 326xx/327xx/269xx/63xx, 3857, 3395, 5070, 6350, 3338, 6393, 3577, 9473, 3031,
3976, 3413, 3995, 32661, 32761), 'utm 18N', 'cpp lon0 lat0', 'geographic', WKT and .prj files; with pyproj installed
any other EPSG code or WKT, including EPSG:5069 (NAD27 Conus Albers, which needs a datum shift); without it, an error
that says pyproj would read it. A projection read from WKT without an EPSG code SHALL keep its WKT, so it can be saved
and read again; a system read through pyproj SHALL keep its unit (metres per native unit).

#### Scenario: Unknown code
- **WHEN** EPSG:2263 is given without pyproj
- **THEN** the message names pyproj as the way to use it

#### Scenario: NAD27 Albers
- **WHEN** EPSG:5069 is given without pyproj
- **THEN** the message names pyproj, and with pyproj installed it is read through pyproj

#### Scenario: Custom Albers .prj
- **WHEN** a mesh is projected to an Albers .prj that has no EPSG code
- **THEN** the projection completes, and the system written out reads back to the same coordinates

### Requirement: Place and project meshes
The system SHALL let a planar mesh state its coordinate system (nothing moves) and project any mesh to another system keeping connectivity, depths, attributes and boundaries, undoably; `oceanmeshstudio project in out --to X [--from Y]` does the same.

#### Scenario: Undo a projection
- **WHEN** a geographic mesh is projected to EPSG:3338 and undone
- **THEN** it is geographic again at the same map positions
