## ADDED Requirements

### Requirement: What the channels carry
The system SHALL compare the channels of the mesh with the elevation models on cross-sections from bank to bank, found where water has two opposite banks no farther apart than a given width, or square across given lines. It SHALL give the
flow area and the conveyance (depth to the power 5/3 over the width) of both below a water level, the deepest points and the elements across, list the sections worst first, colour them on the map by loss, and lead from a row to
the transect there. The results SHALL be marked as old when the mesh changes, be saved as a table or lines, and be available from the command line and Python.

#### Scenario: A channel the mesh follows
- **WHEN** the mesh has nodes at every bend of a channel's section
- **THEN** its conveyance differs from the elevation model's by less than 1%

#### Scenario: Too few elements
- **WHEN** a channel 6 m deep with sloping sides has nodes on its banks and in its middle only
- **THEN** its flow area is a third less and the section is flagged

### Requirement: Time step
The system SHALL show the largest time step the mesh allows for a Courant number, what it would be without the tightest nodes, and the places in the way of a time step the user wants, with the edge there and the length needed. It
SHALL offer to colour the mesh by it and to remove nodes on short edges until it is reached, as one step to undo, keeping shorelines, weirs and other kept lines, and SHALL say what is left.

#### Scenario: One short edge
- **WHEN** one edge of 40 m lies among edges of 100 m in water of one depth
- **THEN** one place is listed, and without it the time step is 2.5 times larger

### Requirement: Quality report
The system SHALL write a report of the mesh as one self-contained page: numbers, pictures, checks with their limits, boundaries, time step, channels, the settings and data it was generated with, and the steps since. Settings
that were not recorded SHALL be said to be missing. The page SHALL load nothing from elsewhere, and SHALL carry no name or draft mark but what the user gives.

#### Scenario: Form changed after generation
- **WHEN** h0 is changed on the page after a mesh was generated, and a report is written
- **THEN** the report gives the h0 the mesh was generated with
