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

#### Scenario: Over the pole
- **WHEN** a mesh is shown over the North Pole
- **THEN** no two labels of the latitude and longitude lines overlap

### Requirement: Stop leaves nothing half done
Stop SHALL not break into putting a mesh in place or writing a file: these end first.

#### Scenario: Stop while saving
- **WHEN** Stop is pressed while a mesh is being written
- **THEN** the file is written whole

### Requirement: Buttons come back
Buttons greyed out while an action runs SHALL be as they were once it ends, also when two actions overlap.

#### Scenario: Overlap
- **WHEN** a second action starts before the first has ended, and both end
- **THEN** no button stays greyed out because of them

## MODIFIED Requirements

### Requirement: Branding
The system SHALL show the OceanMeshStudio icon and name with 'Keith Roberts' in the title bar, the version and the commit it was built from in small text below the name, and the OceanMeshStudio icon (from docs/logo) as the browser tab icon; logos for light, dark and either background live in docs/logo.

#### Scenario: Tab icon
- **WHEN** the page opens
- **THEN** the browser tab shows the OceanMeshStudio icon, not the old globe

#### Scenario: Version and commit
- **WHEN** the viewer runs from a git checkout at commit d014b12 with no uncommitted edits
- **THEN** the text under the name reads the version and commit, "1.7.0 · d014b12", and `oceanmeshstudio --version` prints the same

#### Scenario: Unknown commit
- **WHEN** the package is installed with no git and no stamped commit
- **THEN** the text reads "1.7.0 · commit unknown"
