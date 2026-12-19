# Run control (fort.15) and tides Specification

## Purpose
ADCIRC fort.15 as OceanMesh2D Make_f15/writefort15 (fort15.py, tides.py).

## Requirements

### Requirement: fort.15
The system SHALL write fort.15 with Make_f15 defaults, run start/end (RNDAY), time step, NWP names from the mesh's attributes (TAU0 = -3 with tau0), tidal potential and harmonic analysis for chosen constituents (major8 or names).

#### Scenario: Ten-day run
- **WHEN** start 2026-01-01, end 2026-01-11, dt 1.5, M2 S2 K1
- **THEN** RNDAY 10, DTDP 1.5, NTIF 3

### Requirement: Tidal factors
The system SHALL compute nodal factors, corrections and astronomical arguments as UTide ut_FUV (OceanMesh2D tide_fac), averaged over the run with the argument at the start, agreeing with TideFac to 0.001 degrees.

#### Scenario: TideFac check
- **WHEN** 2011-11-01 at 29.7046 N
- **THEN** M2 equilibrium argument 241.828 degrees, M2 nodal factor 1.008891

### Requirement: TPXO boundary forcing
The system SHALL force open boundaries with amplitude and phase from TPXO (one file with all constituents, metres, or atlas files named with ** per constituent, millimetres), Z = Re - i Im interpolated linearly on a Mercator plane from wet points within 1 degree, nearest wet point outside.

#### Scenario: Constant field
- **WHEN** a TPXO file with M2 0.5 m at 100 degrees everywhere
- **THEN** every boundary node gets 0.5 m and 100 degrees
