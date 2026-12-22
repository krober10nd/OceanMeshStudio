## ADDED Requirements
### Requirement: Number of processor cores
The user SHALL be able to set how many processor cores are used, under File and from the Generate step, and compare numbers of cores on
their computer. The choice SHALL be kept for later sessions. The command line SHALL accept `--cores`.

#### Scenario: Comparison
- **WHEN** "Compare on this computer" is pressed
- **THEN** the time with 1, 2, 4, ... cores is listed, with whether each mesh is the same, and how many cores are enough

### Requirement: Readable map
Mesh edges SHALL be light over dark fills. Labels of the latitude and longitude lines SHALL not be drawn over one another, under a panel, or
over the values of elements.

### Requirement: Stop leaves nothing half done
Stop SHALL not break into putting a mesh in place or writing a file: these end first.
