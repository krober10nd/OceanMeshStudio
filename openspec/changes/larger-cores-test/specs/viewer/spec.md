## ADDED Requirements

### Requirement: A larger comparison of processor cores
The comparison of processor cores SHALL run the standard mesh unless a larger one is asked for. The larger one SHALL be offered only where the computer has the cores and the memory for it.

#### Scenario: A computer with many cores
- **WHEN** the computer has 16 cores and 64 GB of memory
- **THEN** the standard comparison runs, and a larger one is offered with its number of nodes and about how long it takes

#### Scenario: A small computer
- **WHEN** the computer has 2 cores
- **THEN** no larger comparison is offered, and the command line says why if it is asked for, and runs the standard one
