## ADDED Requirements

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
