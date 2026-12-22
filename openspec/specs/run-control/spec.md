# Run control (fort.15) and tides Specification

## Purpose
ADCIRC fort.15 as OceanMesh2D Make_f15/writefort15 (fort15.py, tides.py).

## Requirements

### Requirement: fort.15
The system SHALL write fort.15 with Make_f15 defaults, run start/end (RNDAY), time step, NWP names from the mesh's attributes (TAU0 = -3 with tau0), tidal potential and harmonic analysis for chosen constituents (major8 or names). Tidal and wind forcing SHALL require a geographic mesh (ICS 2); auxiliary longitude/latitude for a projected mesh SHALL NOT change ICS.

#### Scenario: Ten-day run
- **WHEN** start 2026-01-01, end 2026-01-11, dt 1.5, M2 S2 K1
- **THEN** RNDAY 10, DTDP 1.5, NTIF 3

#### Scenario: Projected mesh with tides
- **WHEN** a mesh in UTM coordinates is given constituents M2
- **THEN** writing is refused with a message to project the mesh to longitude/latitude first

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

### Requirement: Wind forcing
The system SHALL offer basic wind forcing in Run control: none, a parametric vortex from an ATCF best track (NWS 8 symmetric Holland; NWS 20 generalized asymmetric Holland, whose fort.22 the user prepares with ADCIRC's aswip, which is not ported, as the panel states), or OWI gridded winds (NWS 12); write WTIMINC as OceanMesh2D Make_f15 does (NWS 8 and 20: start year, month, day, hour, storm number, boundary-layer adjustment, geofactor; NWS 12: record interval in seconds) and a meteorological ramp; read the best track, draw it on the map with its times, check that it covers the run, and write the fort.22 clipped to the run.

#### Scenario: Holland vortex
- **WHEN** NWS 8 is chosen with a best track for a storm and a run from 2026-08-25 00:00, boundary-layer adjustment 0.9
- **THEN** fort.15 has NWS 8 and the WTIMINC line "2026 08 25 00 1 0.9 1", and fort.22 holds the track rows within the run plus one before and after

#### Scenario: Track too short
- **WHEN** the track starts 12 hours after the run start
- **THEN** the panel warns that the track does not cover the run start

#### Scenario: Generalized asymmetric Holland
- **WHEN** NWS 20 is chosen
- **THEN** fort.15 has NWS 20 and the panel states that the written fort.22 must be prepared with aswip before the run

#### Scenario: Track on the map
- **WHEN** a best track is chosen
- **THEN** it is drawn as a line with dots and times every 6 hours

### Requirement: River flux files
When the mesh has river boundaries (types 2, 12, 22, 32 or 52), the system SHALL write the number of flux frequencies
(NFFR, 0) in fort.15, and write fort.20 with it: the time step in seconds, then the flux per metre of every river node, in
the order of fort.14, for every time from the start to the end of the run. Series SHALL be interpolated to the chosen
time step, and one time past the end of the run SHALL be written, because ADCIRC stops when it runs out of values.
Before writing, the system SHALL refuse, naming the river, a series that does not cover the run or a river
with no discharge (zero must be given as such). fort.15 and fort.20 SHALL be written from the same mesh in one action.

#### Scenario: Flux line in fort.15
- **WHEN** fort.15 is written for a mesh with one river
- **THEN** the NFFR line follows the ANGINN line, and for a mesh with no river there is no such line

#### Scenario: Hourly series
- **WHEN** a one-day run has two rivers of 4 and 6 nodes with hourly series
- **THEN** fort.20 has 3600 on its first line, then 26 times 10 values (hours 0 to 24 and one more), in the rivers' fort.14 order

#### Scenario: Order after renumbering
- **WHEN** the mesh is renumbered on saving and the files are written
- **THEN** each value in fort.20 still belongs to its node in the saved fort.14

#### Scenario: Series too short
- **WHEN** a river's series ends a day before the run does
- **THEN** nothing is written and the message names the river and the missing dates
