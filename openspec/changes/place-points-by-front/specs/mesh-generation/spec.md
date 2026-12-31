## MODIFIED Requirements

### Requirement: Generate
The system SHALL place the points of a mesh by an advancing front (see First points by a front), or at random when the user
chooses so, and then improve them with DistMesh-style iterations, keeping the triangulation between iterations (edge
flips), with fixed points and constrained edges. The constrained edges come from the constraint sets chosen in
Generate mesh (none, one or several; by default the up-to-date set of each nest) and are used exactly as given; with
sets built and none ticked, no constraints are enforced. Generation SHALL stop early when the mean minus 3 standard
deviations of element quality reaches the target (0.85 by default) or, after a front, no longer changes, then even out the connections (see Evening out the
connections; on by default), then, after a front, improve the poorest elements left (see Worst elements last), then optionally clean the mesh and optionally make boundaries (unticked by default). The mesh SHALL record its constraint segments, and their nodes are fixed. Cleaning
SHALL NOT move or delete a constraint node or remove a constraint edge. The log SHALL report the constraint edges
present after generation and after cleaning, and SHALL name any step that removed one.

#### Scenario: ECGC mesh
- **WHEN** the ECGC example with its New York inset is generated with the default settings, a gradation of 0.2, GSHHS and ETOPO2
- **THEN** 113,000 nodes to within 10%, mean quality at least 0.98, in no more than 80 s on 2 cores

#### Scenario: Default target
- **WHEN** a mesh is generated with the default settings
- **THEN** generation stops, from iteration 5 on, once mean minus 3 standard deviations of quality reaches 0.85 or has changed by
  less than 0.002 over 6 iterations, or at the last iteration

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

#### Scenario: Random start
- **WHEN** a project is generated with the first points set to random, *Lines that meet* set to cut apart, and no other change
- **THEN** the mesh is the one version 1.8 makes from it on the same computer, to the last bit

### Requirement: Large meshes in tiles
The front, the iterations of generation (from 40,000 points) and evening out the connections (from 30,000 nodes) SHALL be done in tiles of about equal
numbers of nodes (of the live front, for the front) by helper programs, or one after the other where helpers cannot be started. The tiles SHALL depend on the mesh and not on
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

#### Scenario: Front on any number of cores
- **WHEN** a front of about 500,000 points is made on 1, 2 and 5 cores
- **THEN** the points are identical, and 2 cores take at most 0.8 of the time of 1

#### Scenario: No seam from the front
- **WHEN** a front made in tiles is compared with the same front made in one piece
- **THEN** the numbers of points differ by less than 1%, and nodes with six neighbours by less than 1 percentage point

### Requirement: Evening out the connections
After generation the connections SHALL be evened out unless the user turns it off: interior nodes brought to six neighbours where that makes
the mesh better, and nodes along the domain's boundary spaced in step with the sizes. After a front it SHALL NOT make an edge
shorter than 0.75 of the size the size function asks for, nor shorten one that already is. The result SHALL be the same for any number of cores.

#### Scenario: Default
- **WHEN** a mesh is generated with the default settings
- **THEN** more than 80% of its interior nodes have six neighbours, no element is turned over, and the message says the share before and after

#### Scenario: No short edges
- **WHEN** the sample harbor, generated from a front, is evened out
- **THEN** its number of edges shorter than 0.75 of their size is no larger than before

## ADDED Requirements

### Requirement: Boundary nodes first
Before a front starts, the system SHALL put nodes along the whole boundary of the domain, spaced by the size function, with nodes
at corners sharper than 40 degrees, measured over the length of an element. A node nearer than 0.8 of the local size to one already kept on the same piece of
shoreline, or to a constraint or weir node, SHALL be left out, a corner's too; also where the shorelines of two nests lie on top of each other. Loose ends of two lines that nearly touch SHALL give one node. Opposite banks SHALL both keep
their nodes, unless they are nearer than about 0.1 of the size. An island at least 1.5 sizes around SHALL keep at least three nodes.

#### Scenario: Many sharp corners
- **WHEN** a shoreline has corners closer together than the local size
- **THEN** no two nodes on it are nearer than 0.8 of the size, but for constraint and weir nodes and the last three nodes of an island

#### Scenario: Narrow creek
- **WHEN** the two banks of a creek are nearer to each other than the local size
- **THEN** both banks keep their nodes

### Requirement: First points by a front
The system SHALL fill the domain with points in rows that advance from its boundary and from both sides of constraint and weir
edges, each new point at the height over an edge that the size function asks for, until no element inside is too large. This SHALL be
the default for every domain, the whole globe included. Every new point SHALL be checked against every point there is, so that the
front always finishes. No point SHALL be added only to improve an element's shape. Where a channel is about one size wide or more and triangles
would reach from bank to bank, it SHALL get nodes in midstream. No point SHALL be lost, and time and memory SHALL not depend on how much the sizes in one domain differ.

#### Scenario: Open coast
- **WHEN** a crinkled island is meshed from 100 m to 600 m (about 50,000 nodes) with the default settings
- **THEN** at least 90% of the interior nodes have six neighbours before the connections are evened out and at least 94% at the end

#### Scenario: Never worse than a random start
- **WHEN** the sample harbor, the crinkled island, a domain with many constraints and a globe with nests are each generated from a front
  and from a random start
- **THEN** with the front, the share of nodes with six neighbours, the mean quality minus 3 standard deviations and the quality of the
  worst 1% are at least as high, and no more elements have an angle under 30 degrees

#### Scenario: The time step is kept
- **WHEN** the same meshes are compared
- **THEN** the share of edges shorter than 0.7 of their size is no larger with the front

#### Scenario: Sizes are followed
- **WHEN** a mesh is generated from a front
- **THEN** the median of edge length over wanted size is between 0.95 and 1.05 in every nest

#### Scenario: Faster
- **WHEN** a mesh of about 50,000 or 500,000 nodes is generated and evened out on 2 cores from a front and from a random start
- **THEN** the front takes less time altogether, itself included

#### Scenario: Whole globe
- **WHEN** a globe with three finer nests, one of them across 180 degrees, and a weir is generated
- **THEN** no element is turned over, there is no seam at 180 degrees or the pole, and every weir edge is present

#### Scenario: Stopped
- **WHEN** *Stop now* is pressed while the front advances
- **THEN** the job ends within one turn of the front and the previous mesh stays; *Stop after this iteration* finishes the front, skips
  the iterations and keeps a valid mesh

#### Scenario: A harbor in the world ocean
- **WHEN** a whole globe has a nest of 60 m, among elements of up to 400 km
- **THEN** every shoreline node is in the first triangulation, no water stays unfilled, and the median edge is within 8% of the size asked for at every
  distance from the nest

#### Scenario: Narrow channel
- **WHEN** a channel 1.1 to 1.5 sizes wide runs between two shorelines or two constraint lines
- **THEN** fewer than 6% of the elements in it have all three nodes on its banks

#### Scenario: Large and small elements in one mesh
- **WHEN** the forces run after a front
- **THEN** every edge counts against its own size, so elements in the open ocean do not decide how hard those of a harbor push

#### Scenario: Time shown
- **WHEN** step 5 is opened and while the front advances
- **THEN** the expected run time and the time left include the front

### Requirement: Constraints through every step
Constraint and weir nodes SHALL stay exactly where they are, and their edges SHALL be element edges, through the front, the
iterations, the evening out, the worst elements last and cleaning. The time and memory for constraints SHALL grow about in step with
their number, for millions of points and edges. The elements that touch constraints SHALL be nearly as good as the others.

#### Scenario: Many constraints
- **WHEN** a mesh of about 700,000 nodes is generated with 100,000 constraint edges and 25,000 single fixed points
- **THEN** every node is where it was and every edge is an element edge, and of all elements no more than 1 in 10,000 has an angle under
  30 degrees after the last step

#### Scenario: A million constraints
- **WHEN** a mesh is generated with a million constraint nodes
- **THEN** it finishes with all of them kept, and its time is no more than 12 times, and its memory no more than 10 times, that of the mesh with 100,000 made at the
  same share of constraints

#### Scenario: Good elements beside them
- **WHEN** a mesh of about 50,000 nodes has 3,000 constraint edges and 1,500 single points that do not meet at sharp angles
- **THEN** the elements that touch them have a quality of the worst 1% of at least 0.88, and none has an angle under 30 degrees

#### Scenario: Lines that cross
- **WHEN** 60 constraint lines cross each other at random
- **THEN** every edge of the constraint set is an element edge, and no more elements have an angle under 30 degrees than from a
  random start with the lines cut apart

### Requirement: The domain and sizes as they are
Generation from a front SHALL use the domain's signed distance and boundary, the size function and the constraint sets through what they
offer now, and SHALL NOT change the domain or the size function or how they are built. Every kind of domain that can be meshed from a random start SHALL
be meshed from a front.

#### Scenario: Nothing upstream changes
- **WHEN** a project is built up to its size function before and after this change
- **THEN** distances and sizes are identical to the last bit, and so are its constraint sets with *Lines that meet* set to cut apart

#### Scenario: Every kind of domain
- **WHEN** domains with nests, with a floodplain, with weirs, with land and water swapped, and of the whole globe are generated
- **THEN** each gives a valid mesh with nodes only inside the domain or on its boundary

### Requirement: Worst elements last
After evening out, the system SHALL improve the areas round the poorest elements left, keeping a change only where it makes the area
better, first opening corners of the domain that a single element holds, where that gives two sound elements. It SHALL say how many elements it could not bring to an angle of 30 degrees, with a link to them on the map.

#### Scenario: Something is left
- **WHEN** two constraint lines meet at 15 degrees
- **THEN** the message names the elements between them as left, and they are shown on the map

### Requirement: Points put into a kept triangulation
The system SHALL put many new points at once into a triangulation it keeps, by splitting the triangles that hold them and flipping
edges, without triangulating all points again. The result SHALL be Delaunay to rounding.

#### Scenario: Same as from scratch
- **WHEN** about 50,000 points are put in, a few thousand at a time
- **THEN** the triangles are those of a full triangulation of the same points, but for points on one circle

### Requirement: Exact side and circle tests
Which side of an edge a node is on, and whether it lies in a circle, SHALL be decided as exact arithmetic on the nodes' coordinates would.

#### Scenario: Nodes on an edge
- **WHEN** 200,000 nodes are placed on straight edges up to 1,000 km from the origin
- **THEN** every side is the one exact arithmetic gives, and no element is flat or turned over

#### Scenario: Cost
- **WHEN** a mesh of about 50,000 nodes is generated
- **THEN** it takes no more than 5% longer than without the exact tests

### Requirement: When constraints are lost
Generation SHALL go on when some constraints are not kept, and warn with their number and a link to them on the map. It SHALL stop with
an error only when more than half are not kept. Lines count by length: a stretch is kept when it lies within half the local size of
a constraint edge of the mesh. Single points count by number, and are kept when a node is where they are. More than half of either is enough. Parts outside
their nest, or that the user took out by hand, SHALL NOT count. The share SHALL be a setting, one half by default.

#### Scenario: Some are lost
- **WHEN** 10% of the length of the constraint lines is not kept
- **THEN** the mesh is finished, and a warning says how much was lost and links to it on the map

#### Scenario: Known beforehand
- **WHEN** more than half of the length is already dropped in the constraint sets
- **THEN** generation stops before any meshing, says so by layer, and names the setting that lets it go on

#### Scenario: Found at the end
- **WHEN** more than half is found missing after the last step
- **THEN** generation ends with an error and the previous mesh stays as it was
