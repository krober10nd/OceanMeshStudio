## ADDED Requirements

### Requirement: Refining for a smallest Courant number
For models that need a Courant number above a limit, the software SHALL find the elements that are too coarse for a given time step and SHALL refine them in rounds until none is, evening out the mesh round them. It SHALL do so only when such a model is chosen.

#### Scenario: Too coarse in places
- **WHEN** a mesh is refined for a time step
- **THEN** no side is longer than the time step allows afterwards, the outline of the mesh is the same, and elements away from those places are unchanged

#### Scenario: Far too coarse
- **WHEN** refining would give more than ten times the nodes
- **THEN** nothing is changed, and the number of nodes is said

#### Scenario: ADCIRC
- **WHEN** no model is chosen
- **THEN** everything works as before, with a largest Courant number
