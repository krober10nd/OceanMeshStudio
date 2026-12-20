## ADDED Requirements

### Requirement: Build step focus
The system SHALL scroll a Build step that opens to the top of the right panel (as far as the panel scrolls), except when the viewer is following a setting from a layer. When a Build step finishes the system SHALL draw only what that step made and switch off every other layer: after the domain, the meshing boundary and meshing region; after the size function, the size function and meshing boundary; after mesh generation, the mesh and its boundary layers. Issue markers SHALL be hidden while building and restored with the new mesh if they were shown; the mesh quality box SHALL be hidden while there is no mesh. Layers switched off this way SHALL still be available to tick back on.

#### Scenario: Domain finished
- **WHEN** the domain is built
- **THEN** only the meshing boundary and meshing region are drawn, the mesh is hidden, and the size step opens at the top of the panel

#### Scenario: Mesh generated
- **WHEN** mesh generation finishes
- **THEN** the mesh and its boundaries are drawn, the size function and other layers are switched off, and Next steps opens at the top

### Requirement: Build step status
The system SHALL mark each Build step with its number before it has been run, a green check when it is done and up to date, and a red cross when something it depends on changed after it was run, so it must be run again. A change to nests or inputs SHALL mark the domain and size function steps; a change to sizes SHALL mark the size function step; the generate step SHALL be marked when the inputs or nest settings differ from those recorded with the generated mesh.

#### Scenario: Earlier change invalidates later steps
- **WHEN** the domain and size function have been built and a nest's h0 is changed
- **THEN** steps 2 and 3 show red crosses, and after the domain is rebuilt step 2 shows a green check while step 3 keeps its cross
