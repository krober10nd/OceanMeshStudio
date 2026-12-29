## ADDED Requirements

### Requirement: What was done on the command line
When a mesh with a record is opened, the viewer SHALL say how many places were changed and how many are left, and SHALL show a sign for each on the map: its shape and colour for the kind, filled for changed and hollow for left. Without a record nothing SHALL appear.

#### Scenario: A changed place
- **WHEN** a filled sign is clicked
- **THEN** what was done, why, the numbers before and after, and the edges as they were are shown

#### Scenario: A place left for the person
- **WHEN** a hollow sign is clicked
- **THEN** the reason is shown, and the tool for it can be opened at that place

#### Scenario: Settled
- **WHEN** nothing is in the way there any more, or the person says it is fine
- **THEN** the sign goes, also from the record when the mesh is saved

#### Scenario: Changed by another program
- **WHEN** the mesh file is not the one the record was written with
- **THEN** the viewer says that places may not match any more
