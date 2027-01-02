## ADDED Requirements

### Requirement: The mesh as it forms
The viewer SHALL offer to show a mesh while it is generated: the points on the part of the map in view after each round, the newest rows apart from the rest, and the triangles where no more than 12,000 points are in view. It SHALL be off unless chosen, SHALL
be switchable during a run, and SHALL ask for nothing while it is off. A picture SHALL hold at most 40,000 points, and pictures SHALL take about a twentieth of the time at most.

#### Scenario: Large mesh
- **WHEN** a mesh of 248,000 nodes is generated with it and without it on 2 cores
- **THEN** the times differ by less than the runs among themselves, and the meshes are the same

#### Scenario: Switched off during a run
- **WHEN** the box is unticked while the mesh is generated
- **THEN** the picture goes, no more are asked for, and the run goes on

### Requirement: The command line explained
The guide SHALL take a reader from nothing to a finished, checked mesh on the command line with data that comes with the program, and SHALL name every command and every option. Tests SHALL run every line of that walkthrough and SHALL fail when a command or an
option is missing from the guide.

#### Scenario: First run
- **WHEN** the lines of the walkthrough are run in an empty folder
- **THEN** the sample harbor is built, fixed to allow 3 s, checked and reported, and no file is replaced

#### Scenario: New option
- **WHEN** an option is added to a command and not to the guide
- **THEN** a test fails and names it
