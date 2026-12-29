## ADDED Requirements

### Requirement: The obvious ones in one command
`oceanmeshstudio fix` SHALL improve element quality and, when asked, mend the time step and match the channels, in that order. It SHALL leave the shoreline as it is, SHALL not make the bed shallower for the time step, SHALL not match channels where the elevation model
seems wrong, and SHALL list what it leaves with the reason.

#### Scenario: All three
- **WHEN** a time step and an elevation model are given
- **THEN** quality, time step and channels are worked on in this order, and the time step reached is kept while the channels are matched

#### Scenario: A time step far out of reach
- **WHEN** more than a fifth of the nodes are in its way
- **THEN** nothing is changed for it, and the command says so

#### Scenario: Dry run
- **WHEN** `--dry-run` is given
- **THEN** what would be changed and left is listed, and no file is written

### Requirement: A record beside the mesh
Commands that fix a mesh SHALL write what they changed and left, with place, reason, and numbers before and after, to a file beside the mesh, and SHALL go on from the record of the mesh they read.
