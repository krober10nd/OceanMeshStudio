# Mesh generation Specification

## Purpose
Making the triangle mesh from the domain and size function (meshgen.py, delaunay.py, constraints.py).

## Requirements

### Requirement: Generate
The system SHALL generate a mesh with DistMesh-style iterations, keeping the triangulation between iterations (edge
flips), with fixed points and constrained edges. The constrained edges come from the constraint sets chosen in
Generate mesh (none, one or several; by default the up-to-date set of each nest) and are used exactly as given; with
sets built and none ticked, no constraints are enforced. Generation SHALL stop early when the mean minus 3 standard
deviations of element quality reaches the target (0.85 by default), then even out the connections (see Evening out the
connections; on by default), then optionally clean the mesh and optionally make boundaries (unticked by default). The mesh SHALL record its constraint segments, and their nodes are fixed. Cleaning
SHALL NOT move or delete a constraint node or remove a constraint edge. The log SHALL report the constraint edges
present after generation and after cleaning, and SHALL name any step that removed one.

#### Scenario: ECGC mesh
- **WHEN** the ECGC example with its New York inset is generated with the default settings, a gradation of 0.2, GSHHS and ETOPO2
- **THEN** about 113,000 nodes, mean quality about 0.98, in about 80 s on 2 cores

#### Scenario: Default target
- **WHEN** a mesh is generated with the default settings
- **THEN** generation stops once mean minus 3 standard deviations of quality reaches 0.85, or at the last iteration

#### Scenario: Cleaning keeps constraints
- **WHEN** a mesh with a constraint set is generated with "clean afterwards" ticked
- **THEN** the log reads "constraint edges: N of N after generation, N of N after cleaning" with the same N throughout

#### Scenario: Constraints kept after reload
- **WHEN** that mesh is saved as a project, reopened and improved automatically
- **THEN** every constraint segment is still an edge and no constraint node has moved

#### Scenario: Only constraint edges are locked
- **WHEN** two fixed nodes that are not a constraint segment share an edge whose flip raises quality
- **THEN** the flip is allowed

#### Scenario: None ticked
- **WHEN** constraint sets are built and every one is unticked in Generate mesh
- **THEN** the mesh has no constraint edges and the log says none were chosen

### Requirement: Stop
The system SHALL stop any long build at the Stop button or Esc without leaving a half-made state. For mesh generation it
SHALL offer:
- **Stop after this iteration**: finish the current iteration (of a mesh made in tiles, the block of ten in hand), then only the steps needed for a valid mesh (final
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
- **WHEN** Stop after this iteration is pressed during iteration 23 of a mesh not made in tiles
- **THEN** no iteration 24 is run, the mesh shown has no inverted elements and holds every constraint edge that could be
  recovered, and the history reads "stopped after iteration 23"

#### Scenario: Stop while cleaning
- **WHEN** Stop after this iteration is pressed while the mesh is being cleaned
- **THEN** cleaning ends after the current patch and the mesh is kept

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

### Requirement: Several processor cores
Building the domain, the size function and the mesh, opening, checking and saving meshes, putting elevation on the mesh and fixing problem
areas SHALL use the number of processor cores the user sets, all of them by default. The result SHALL be the same bit for bit whatever the
number. Stop SHALL work as on one core.

#### Scenario: Same mesh
- **WHEN** a design with two nests is built on 1, 2 and 5 cores
- **THEN** distances, sizes, nodes and elements are identical

#### Scenario: Same checks
- **WHEN** a mesh with every kind of problem is opened on 1, 2 and 5 cores
- **THEN** the problems, their values, every colouring and the drawing tiles are identical

#### Scenario: Triangulation in parts
- **WHEN** many points, some along straight sides, are triangulated in tiles
- **THEN** the triangles are those of the whole triangulation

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

### Requirement: Evening out the connections
After generation the connections SHALL be evened out unless the user turns it off: interior nodes brought to six neighbours where that makes
the mesh better, and nodes along the domain's boundary spaced in step with the sizes. The result SHALL be the same for any number of cores.

#### Scenario: Default
- **WHEN** a mesh is generated with the default settings
- **THEN** more than 80% of its interior nodes have six neighbours, no element is turned over, and the message says the share before and after
