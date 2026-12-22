## ADDED Requirements
### Requirement: Evening out as an operator
The operator `regularize` SHALL bring interior nodes of any open mesh to six neighbours where that makes it better. Boundary nodes, fixed nodes,
constraint edges, weirs and locked elements SHALL stay.

### Requirement: Edits of part of a large mesh keep every element the right way round
#### Scenario: Numbers used again
- **WHEN** new nodes take the numbers of removed ones and a new element has the three numbers of an old one in the other order
- **THEN** the element is stored in its own order

### Requirement: Many problem areas at the same time
*Fix the obvious ones* SHALL improve areas that do not touch at the same time on the processor cores the user sets, keep the changes at or under
the chosen likelihood of needing review, and list or show the others. The mesh SHALL be the same for any number of cores.

#### Scenario: One and two cores
- **WHEN** a mesh is fixed on 1 core and on 2
- **THEN** nodes, elements and the list of changes set aside are identical, and the checks equal a check of the whole mesh

#### Scenario: Undo
- **WHEN** a run of three rounds is undone three times
- **THEN** the mesh is as it was before the run

#### Scenario: Helpers cannot be started
- **WHEN** no second program can be started
- **THEN** the work is done in the viewer itself, with the same result
