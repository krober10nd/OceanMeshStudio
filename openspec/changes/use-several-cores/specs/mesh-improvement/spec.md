## ADDED Requirements
### Requirement: Evening out as an operator
The operator `regularize` SHALL bring interior nodes of any open mesh to six neighbours where that makes it better. Boundary nodes, fixed nodes,
constraint edges, weirs and locked elements SHALL stay.

### Requirement: Edits of part of a large mesh keep every element the right way round
#### Scenario: Numbers used again
- **WHEN** new nodes take the numbers of removed ones and a new element has the three numbers of an old one in the other order
- **THEN** the element is stored in its own order
