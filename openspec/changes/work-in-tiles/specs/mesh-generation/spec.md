## ADDED Requirements

### Requirement: Large meshes in tiles
The iterations of generation (from 40,000 points) and evening out the connections (from 30,000 nodes) SHALL be done in tiles of about equal
numbers of nodes by helper programs, or one after the other where helpers cannot be started. The tiles SHALL depend on the mesh and not on
the number of cores, and the mesh SHALL be the same bit for bit for any number of cores of a computer. Fixed points and constraint edges SHALL be kept
as in a small mesh. *Stop after this iteration* SHALL end after the block of ten iterations in hand; *Stop now* SHALL end the helpers at once.

#### Scenario: Any number of cores
- **WHEN** a mesh is generated in tiles and evened out on 1 and on 3 cores
- **THEN** nodes and elements are identical

#### Scenario: As good as whole
- **WHEN** the same design is generated whole and in tiles
- **THEN** the numbers of nodes differ by less than 2% and the mean quality by less than 0.008

#### Scenario: Faster
- **WHEN** a mesh of 507,000 nodes is built with 60 iterations and evened out on GitHub's computers with 4 cores
- **THEN** it takes less than half the time of version 1.7
