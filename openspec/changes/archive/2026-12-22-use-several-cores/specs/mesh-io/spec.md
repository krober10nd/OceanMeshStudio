## MODIFIED Requirements

### Requirement: Read and write ADCIRC fort.14
The system SHALL read and write ADCIRC fort.14 (.14, .grd, .gr3) with open, land, island and weir boundaries (weir back faces and barrier columns kept), for multi-million-node meshes in seconds, writing identical bytes on Windows and macOS. Numbers
SHALL be read as the nearest doubles, as Python reads them, and written as Python's "%d" and "%.10f" write them.

#### Scenario: Round trip
- **WHEN** a mesh with weir boundaries is written and read back
- **THEN** nodes, elements, depths and every boundary string are unchanged

#### Scenario: Numbers
- **WHEN** a file with short, long, negative and exponent numbers, tabs or Windows line ends is read
- **THEN** every number equals Python's float() to the last bit

#### Scenario: 4.6 million nodes
- **WHEN** a mesh of 4.6 million nodes is read, checked and made ready to draw on 2 cores
- **THEN** it takes about 12 s and 3.1 GB, and saving it about 3 s
