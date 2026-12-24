## MODIFIED Requirements

### Requirement: Start dialog
While nothing is open the start dialog SHALL lead to adding data, to opening a mesh and to the sample harbor, in that order, and hold nothing
else. The whole-globe nest SHALL be offered with the other ways to add a nest, in step 2. The README and the top of the guide SHALL lead with
a mesh on the sphere, and show whole-globe meshes and the control over how smoothly nests join, the latter with one domain and nest meshed
at several growth rates side by side.

#### Scenario: Whole globe round nests already made
- **WHEN** "+ Nest: whole globe" is pressed with two nests in the list
- **THEN** it becomes nest 1 and the two become nests 2 and 3

## ADDED Requirements

### Requirement: Sample harbor
The system SHALL set up a small made-up harbor (shoreline, elevation model, two nests, land up to a contour, the shoreline kept as element edges, a levee as a weir) without a download or an internet connection, from the
start dialog, the File menu and the command line. It SHALL say that the place is made up. Its files SHALL go to a folder of the user's, and a
file there that differs SHALL never be replaced. The elevation model SHALL be 0 m along the shoreline to within half a metre.

#### Scenario: First start
- **WHEN** "Try the sample harbor" is pressed in an empty viewer
- **THEN** the shoreline, the waterline as a constraint, the levee as a weir with its crest, the elevation model and two nests are in place and the tour is at its first step

#### Scenario: Edited copy
- **WHEN** the sample's shoreline was changed and saved over, and the sample is asked for again
- **THEN** the changed file stays as it is and the sample is written to the next free folder

#### Scenario: Floodplain
- **WHEN** the sample is generated
- **THEN** the mesh covers the land up to the 5 m contour and every piece of the shoreline kept in the constraint sets is an element edge

#### Scenario: Levee
- **WHEN** the sample is generated and takes its depths
- **THEN** the levee is one weir boundary with its crest above the ground on both faces, and water over the elements reaches the low ground behind it only at a level above the crest

### Requirement: Guided tour
The system SHALL offer a tour of the sample from its data to a finished mesh in nine steps. Each step SHALL say in a few sentences what it
does and why, mark the control it is about, and offer to press it. A step SHALL go on by itself when what it asks for is done, however
that was done. The tour SHALL not block the viewer and SHALL end with its close button.

#### Scenario: Pressed by hand
- **WHEN** the tour is at "Build the domain" and the user presses Build domain in the panel
- **THEN** the tour goes on to the size function when the domain is built

#### Scenario: Closed
- **WHEN** the tour is closed at any step
- **THEN** its card and its mark go and everything built stays

### Requirement: Autosave
While there is unsaved work the system SHALL keep a copy of the session in the cache folder, at most every 1, 3 (the default), 5 or 10
minutes, or never, as the user chose. Unsaved work SHALL mean nests, drawn or edited lines, constraint sets, nodal attributes, river discharge or a
mesh that differ from what was last opened or saved. The copy SHALL be removed when the work is saved or given up. An autosave SHALL not start
while another action runs, SHALL not hold up editing while it writes, and SHALL leave the earlier copy whole when it fails. The first failure
SHALL be reported and the following ones not repeated.

#### Scenario: Hand edits
- **WHEN** a node is moved and the interval passes
- **THEN** a copy with the moved node is in the cache folder and File shows when it was made

#### Scenario: Nothing unsaved
- **WHEN** a mesh is opened and only looked at, or the project is saved
- **THEN** no copy is kept

### Requirement: Restoring unsaved work
When a viewer starts and an earlier one ended with unsaved work, the system SHALL say what was kept and when, and offer to restore it, to keep
it for later or to discard it. Restoring SHALL bring back the mesh with its coordinates to the last bit, boundaries, attributes, constraints and
discharge, the layers, nests and settings, and SHALL leave the user's own files as they were. The earlier copy SHALL stay until the restored
work has been autosaved. Work of a viewer that is still running SHALL not be offered. The five newest are kept.

#### Scenario: The program was ended
- **WHEN** a viewer with an autosave is killed and another is started
- **THEN** it offers the work, and Restore brings back the mesh and the nests

#### Scenario: Two viewers
- **WHEN** a second viewer starts while the first, with unsaved work, is running
- **THEN** nothing is offered

#### Scenario: The viewer will not start
- **WHEN** `oceanmeshstudio recover 1 mesh.14` is run
- **THEN** the mesh of the newest copy is written to mesh.14
