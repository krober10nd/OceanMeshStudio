## MODIFIED Requirements

### Requirement: Two stages
The system SHALL organise work in two stages.
- **1 Build mesh**: Inputs, Nests and domain, Mesh size, Constraints, Generate mesh, Next steps.
- **2 Improve mesh**, in sections in working order: Mesh quality (flagged issues, select an area, edit by hand, automatic improvement); Depths and heights (bathymetry, crests and heights from points); Time step and channels (time step and Courant
  number, channel conveyance); Model input (boundaries, nodal attributes, river discharge, run control); Remesh and merge (remesh or extract an area, nest meshes); Checks and reports (check limits, statistics, quality report). Messages follow.
No step name SHALL carry an abbreviation in parentheses. The titles in Improve mesh SHALL name what is there, and SHALL not be questions.

#### Scenario: Stage switch
- **WHEN** Improve mesh is chosen
- **THEN** the right pane shows the improvement panels

#### Scenario: Step names
- **WHEN** the Build mesh stage is shown
- **THEN** the steps read 1 Inputs, 2 Nests and domain, 3 Mesh size, 4 Constraints, 5 Generate mesh, 6 Next steps,
  and no step name contains "(edgefx)"

## ADDED Requirements

### Requirement: One place for the time step and the Courant number
The viewer SHALL have one place where the time step of the run and the largest Courant number are set, used by the check of the mesh, the largest time step it allows and the removal of nodes on short edges. Its title SHALL say whether the mesh passes.

#### Scenario: No time step yet
- **WHEN** a mesh has depths and no time step
- **THEN** the flagged issues say that the Courant number is not checked, and a button opens the place to set it

#### Scenario: Time step too large
- **WHEN** a time step larger than the mesh allows is checked
- **THEN** it says that the time step is too large, how many nodes exceed the limit and what the mesh allows
- **AND** a table gives the nodes to fix for that time step and for larger ones, and the places in the way are listed
