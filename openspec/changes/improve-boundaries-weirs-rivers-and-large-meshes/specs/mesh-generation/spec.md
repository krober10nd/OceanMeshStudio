## MODIFIED Requirements

### Requirement: Stop
The system SHALL stop any long build at the Stop button or Esc without leaving a half-made state. For mesh generation it
SHALL offer:
- **Stop after this iteration**: finish the current iteration, then only the steps needed for a valid mesh (final
  triangulation, constraint and weir edges, orientation), and keep that mesh; cleaning is skipped, and Automatic
  improvement can do it later; during cleaning, end after the change in hand and keep what has been improved;
- **Stop now**: end at the next check and keep the previous mesh.
The request SHALL be acknowledged on screen within 0.5 s, naming what is being waited for, and a message SHALL say when
the process has stopped and which mesh is shown. "Stop now" SHALL be checked within distance and size evaluation and
between cleaning patches; only a single triangulation may delay it.

#### Scenario: Stop generation
- **WHEN** Stop now is pressed while generating
- **THEN** the job ends and the previous state stays

#### Scenario: Keep the mesh so far
- **WHEN** Stop after this iteration is pressed during iteration 23
- **THEN** no iteration 24 is run, the mesh shown has no inverted elements and holds every constraint edge that could be
  recovered, and the history reads "stopped after iteration 23"

#### Scenario: Stop while cleaning
- **WHEN** Stop after this iteration is pressed while the mesh is being cleaned
- **THEN** cleaning ends after the current patch and the mesh is kept

## ADDED Requirements

### Requirement: Run time before generating
Generate mesh SHALL show, before it is pressed, the expected number of nodes and run time for the current settings, as a
range and marked "at most" when the quality target may end it sooner. The rate SHALL come from earlier runs on the same
computer, or a short trial when there are none. While generating, the time left SHALL be updated at every iteration and
include the steps after the iterations.

#### Scenario: Estimate shown
- **WHEN** the size function is built and step 5 is opened
- **THEN** it reads, for example, "about 85,000 nodes; at most 40 to 60 s on this computer", and changes when the number
  of iterations is changed

#### Scenario: Close enough
- **WHEN** the ECGC example is generated to its last iteration, after one earlier run on that computer
- **THEN** the time taken is within a factor of 1.5 of the estimate

### Requirement: Mesh name and saving
Generate mesh SHALL have a mesh name field. The finished mesh SHALL be saved by itself as `<name>.14` in the project's
folder, or the last folder used when there is no project, and that name SHALL be used for its layer, its title line, its
constraints file and, by default, its project. The files ADCIRC looks for by name (fort.13, fort.15, fort.20) SHALL keep
their names and be offered in the same folder. An existing file SHALL NOT be
replaced: the next free `<name>_2` is used and the message says so. Characters a file name cannot hold SHALL be refused
as they are typed. If saving fails, the mesh SHALL stay open and the message SHALL say that it is not saved.

#### Scenario: Named mesh
- **WHEN** the name "Delaware Bay v3" is given and the mesh is generated
- **THEN** `Delaware Bay v3.14` exists, its first line and the layer read "Delaware Bay v3", and nothing is called
  "generated"

#### Scenario: Name taken
- **WHEN** it is generated again with the same name
- **THEN** the first file is unchanged, and the new one is `Delaware Bay v3_2.14`

### Requirement: Generation messages
Messages while generating SHALL be of four kinds, told apart by a word and a colour: progress, warning, error and done.
Progress SHALL update one line (iteration, nodes, elements, quality against the target, time left) and not add a line
each time; warnings and errors SHALL stay visible until the end and be counted in the closing message. The full log SHALL
be available under Details.

#### Scenario: Warning kept
- **WHEN** 3 constraint segments cannot be recovered
- **THEN** a warning says so with a link to them on the map, and the closing message reads "done, 1 warning"

### Requirement: Global meshes
The system SHALL generate a mesh of the whole ocean from a global extent (longitude -180 to 180, latitude -89 to 90), as
OceanMesh2D Example 7: meshing in a stereographic projection with element sizes true on the sphere. The mesh SHALL be
joined across 180 degrees longitude and over the North Pole, with no gap, overlap or repeated node. Lengths, areas,
quality, issue checks, bathymetry, edits and saving SHALL be right for elements that cross 180 degrees. Finer nests SHALL
go on top as in any domain, also across 180 degrees and round the pole. The usual smallest size is 4 km. Below it, or when the memory
estimated for the mesh is large for the computer, the viewer SHALL pause, say what the mesh needs (nodes, memory, time) and ask whether to
continue; it SHALL never refuse.

#### Scenario: Below 4 km
- **WHEN** the domain is built with a whole-globe nest at h0 = 2 km
- **THEN** a question gives the nodes, memory and time expected; "no" builds nothing, "yes" builds the domain as asked

#### Scenario: No Antarctica
- **WHEN** the shoreline leaves water at the southern limit
- **THEN** the domain is built, with a warning that the mesh gets an open boundary there

#### Scenario: Joined across 180 degrees
- **WHEN** a global mesh is generated from a coarse shoreline with sizes from 100 to 500 km
- **THEN** no node lies on a mesh boundary only because it is at 180 degrees, nodes on both sides share elements, and
  no element is reported as large or inverted there

#### Scenario: Pole
- **WHEN** elements north of 85 degrees are checked in the stereographic plane
- **THEN** none is inverted, the ocean at the pole is meshed, and their mean quality is within 0.03 of the whole mesh's

#### Scenario: File round trip
- **WHEN** the global mesh is saved as fort.14 and reopened
- **THEN** nodes, elements and element areas are identical

#### Scenario: Example 7
- **WHEN** GSHHS and SRTM15+ are used with sizes from 4 to 20 km
- **THEN** the mesh is generated, has no inverted elements, and its node count, time and memory are recorded in the guide
