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
