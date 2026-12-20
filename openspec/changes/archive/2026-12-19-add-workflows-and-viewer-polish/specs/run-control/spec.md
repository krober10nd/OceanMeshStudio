## MODIFIED Requirements

### Requirement: fort.15
The system SHALL write fort.15 with Make_f15 defaults, run start/end (RNDAY), time step, NWP names from the mesh's attributes (TAU0 = -3 with tau0), tidal potential and harmonic analysis for chosen constituents (major8 or names). Tidal and wind forcing SHALL require a geographic mesh (ICS 2); auxiliary longitude/latitude for a projected mesh SHALL NOT change ICS.

#### Scenario: Ten-day run
- **WHEN** start 2026-01-01, end 2026-01-11, dt 1.5, M2 S2 K1
- **THEN** RNDAY 10, DTDP 1.5, NTIF 3

#### Scenario: Projected mesh with tides
- **WHEN** a mesh in UTM coordinates is given constituents M2
- **THEN** writing is refused with a message to project the mesh to longitude/latitude first

## ADDED Requirements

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
