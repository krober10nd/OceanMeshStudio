# How OceanMeshStudio makes a mesh

![The same stretch of shoreline meshed twice, with the nodes that do not have six neighbours marked: many more on the left than on the right](meshing_hero.png)

*An island with a crinkled shore, 48,000 nodes in all, same shoreline and element sizes. Left: version 1.8, right: version 2.0.*

## Summary

- Until version 1.8, generation scattered points at random and let spring forces arrange them, as [DistMesh](https://doi.org/10.1137/S0036144503429121) and OceanMesh2D do.
- Now points are first laid in rows that advance from the shoreline and the constraint lines (an *advancing front*). The forces then only even out what is left.
- More nodes get six neighbours, elements are closer to equilateral, and there are fewer small angles and short edges. Meshes have 2 to 16% more nodes.
- The front uses the same signed distance, size function, nests and constraint sets as the forces. Nothing has to be set up differently.
- The mesh is still identical for any number of processor cores ([parallel processing](PARALLEL.md)).
- The earlier way is still there: *First points: at random* in **Generate mesh**.

## From data to model files

![The nine steps from shorelines and elevation models to the files of a circulation model, with the five steps of generation in the middle](meshing_workflow.png)

1. **Data and nests.** A nest is a region with its own shoreline, elevation models and smallest element size, `h0`. Nests go from coarse to fine.
2. **Domain.** All nests together become one signed distance: where the water to be meshed is.
3. **Element sizes.** The size function gives the wanted edge length at every place, from the distance to the shoreline, the width of channels, the wavelength, the slope of the bed and more. It limits how
   fast sizes may grow.
4. **Constraint sets.** Lines the mesh must follow (levees, roads, channel beds) are divided into edges of the wanted size.
5. **Generation.** The subject of this page.
6. **Checks and cleaning**, 7. **depths**, 8. **boundaries and nodal attributes**, 9. **model files** (`fort.13`, `14`, `15`, `20`, `22` for ADCIRC, the Advanced Circulation model): see the [guide](GUIDE.md).

Generation sees only steps 2 to 4. It asks two questions, for any set of points: *how far is it to the boundary?* and *how large should an element be here?*

## The signed distance

![Left: the signed distance of a small bay. Middle: nodes outside the water are moved to the nearest point of the boundary. Right: the first new points of the front stay clear of a band along the boundary](meshing_distance.png)

The signed distance *d(x)* is the distance from *x* to the nearest boundary, negative in the water to be meshed and positive outside. So the sign tells whether a point is in the water, and the value how much room there is.

**How it is computed** (`domain.py`)

- Each nest has a grid with cells of `h0`/2. The shoreline is filled in on it and a distance transform gives the distance of every cell. Most points need one interpolation in this grid.
- Within about two cells of the boundary the distance to the shoreline's own segments is computed exactly, and the side is taken from their normals. The shoreline in the mesh is therefore the given one, not a stair-step of cells.
- Where nests overlap, the finest one that contains the point decides.
- Weirs are cut out as thin islands. Floodplains, swapped land and water, and meshes of the whole globe only change what counts as water. Generation does not know about them.

**What it is used for**

| | Forces | Front |
|---|---|---|
| Keeping points in the water | A node with *d* > 0 is moved to the nearest boundary point | A new point is refused unless *d* < &minus;0.45 *h* |
| Placing boundary nodes | Nodes reach the boundary by being pushed out and moved back | They are laid along the boundary first |
| Telling elements from gaps | A triangle belongs to the mesh if *d* < 0 at its centre | The same |
| Two shorelines close together | | *d* halfway between two nodes tells whether they are on one shore or on opposite banks |

Here *h* is the wanted size at that place. Forces need only the distance and the nearest boundary point; that made them simple and robust, and is why they are kept.

## Forces alone, and what they cannot do

Up to version 1.8 generation went like this:

1. Scatter points, denser where elements should be small. Drop those with *d* > 0.
2. Connect them by a Delaunay triangulation.
3. Treat every edge as a spring that pushes when it is shorter than wanted. Move all nodes a little. Move those that left the water back to the boundary.
4. Repeat 2 and 3, up to 100 times. Every tenth time merge short edges and split long ones.

The result has the right sizes and good elements, but only about 70% of the interior nodes have six neighbours, the number that equilateral triangles need. A node with five or seven neighbours forces unequal angles
around it. Moving nodes cannot change that: most flaws are locked in by the random start and only move about. Version 1.8 repaired many of them afterwards (*evening out*). Version 2.0 avoids most of them.

## The new chain

![Four stages in a small bay: nodes on the boundary and on a line, the first row, three rows, the finished mesh](meshing_rows.png)

| | Step | What it does | Code |
|---|---|---|---|
| 1 | Boundary nodes | Nodes along the shoreline, spaced by the size function | `front.py` |
| 2 | Front | Rows of points from the shoreline and from both sides of every line | `front.py` |
| 3 | Forces | About 10 to 20 iterations instead of 70 to 100 | `meshgen.py` |
| 4 | Evening out | A node more or less, or a few flips, wherever the surroundings get better | `regular.py` |
| 5 | Worst first | Areas around angles under 30 degrees are improved, and what is left is listed | `pipeline.py` |

Then the mesh is cleaned as before.

### 1. Nodes on the boundary

Nodes are placed along each shoreline so that every edge has the wanted length. A corner sharper than 40 degrees, measured over the length of an element, keeps a node. Where nodes on one shoreline come nearer than 0.8 *h*,
one is left out. Opposite banks of a creek both keep theirs, unless the creek is narrower than about 0.1 *h*.

### 2. The front

The points so far are triangulated. An element counts as finished when it is not much larger than wanted (its circumradius times &radic;3 is at most 1.35 *h*). In each turn:

1. **Find the front**: edges with a finished element on one side only, and all edges of the shoreline and the constraint lines.
2. **Propose a point** over the middle of each of these edges, at the height of an equilateral triangle, 0.866 *h*. It never goes beyond the centre of the circle through the unfinished element there, which keeps the
   triangulation Delaunay.
3. **Refuse** it if *d* > &minus;0.45 *h* (too near the boundary), if another point is nearer than 0.72 *h*, or if it lies in the circle that has a constraint edge as its diameter.
4. **Insert** the rest into the triangulation, which is kept and repaired by edge flips, not rebuilt.

Where fronts meet there may be elements still too large with no room for a regular point; those get a point at their centre. The front ends when no point fits. Because no two points can be too near, it always ends.

**Narrow channels.** In a channel a little wider than an element, triangles reach from bank to bank. They have the size asked for, but with nodes on the banks only, the channel would carry almost no water.
Where a channel is about one *h* wide or more, each gets a node in midstream.

This follows Rebay (1993), Erten and &Uuml;ng&ouml;r (2009) and the frontal Delaunay method of Engwirda (2014), the author of MESH2D and JIGSAW. It differs from those in these points:

- **Points are added for size only, never for shape.** Adding points to improve angles makes edges shorter than asked for, and one short edge can set the time step of the whole model. Shape is left to steps 3 to 5, which
  move, flip, merge and split.
- **Rows also start from constraint lines**, on both sides, so the elements along a levee are as regular as those along the shore.
- **The forces follow.** Rows from different shores do not fit where they meet. The forces spread that misfit over several elements.

### 3. Forces

The same iterations as before, but from a nearly finished mesh. They stop when the quality reaches the target, or no longer improves, after at least five. Two things differ:

- **Every edge counts against its own size.** DistMesh scales all springs by one number, the sum of the squared lengths over that of the squared sizes, which the longest edges decide. In a mesh from 50 km to 30 m the
  ocean then tells a harbor how hard to push. On the US East Coast example this left 342 elements much larger or smaller than a neighbour; with every edge weighed alike, 23.
- **Nodes pushed onto each other are merged.** On a crooked shore two nodes that left the water can be put back at nearly the same place. Of two nearer than 0.4 *h* one goes, but not across a creek or a spit.

### 4. Evening out

Trials around nodes that do not have six neighbours, each kept only if its patch gets better. After a front, a trial that would make an edge shorter than 0.75 *h* is refused.

### 5. Worst first

The areas around angles under 30 degrees are improved. A corner of the domain that is held by a single element, which carries no flow and would be cut off by cleaning, is opened by flipping an edge. The closing
message says how many elements still have an angle under 30 degrees; *show* goes to them one by one, the worst first. They are mostly where lines meet at a sharp angle.

## Constraint lines

![Left: two lines cut back where they come near a third. Right: they join it at a node](meshing_lines.png)

Every edge of a constraint set stays an edge of the mesh through all five steps. Its nodes do not move. Edges the triangulation does not have by itself are recovered by edge flips.

**Lines that meet share nodes.** Lines are laid longest first. Where a line comes nearer than 0.8 *h* to one already laid it uses that line's nodes, and one edge joins it where it comes clear. So a tributary reaches its river,
and two roads side by side become one line until there is room for two. *Lines that meet: are kept apart* gives the earlier way.

**When too much is lost.** The program measures how much of the length of the lines is kept: how much lies within half an element of a constraint edge. If more than 50% is lost, generation stops and the earlier mesh stays.
Where the sets show this already, it does not start. The limit can be changed. Parts on land or within half an element of the shoreline do not count, since the shoreline has its own nodes. Single points count by number.

**Where a line ends at the shoreline** it stops 0.85 *h* before it, so that an element fits in between. Ending closer, as at first, made the worst elements of meshes with many lines.

**Many constraints.** Time and memory grow in step with their number. Measured on 2 cores, with winding lines 2.6 elements apart, lines across them, and single points two elements apart, so that three in ten nodes are constraints:

| Constraint points | 117,000 | 1,012,000 |
|---|---|---|
| of them nodes of lines / single points | 93,000 / 24,000 | 804,000 / 208,000 |
| Nodes in the mesh | 378,000 | 3,237,000 |
| Constraint edges and points kept | all | all |
| Edges that had to be recovered by flips | 0 | 1 |
| Smallest angle (degrees) | 25.9 | 20.9 |
| Elements with an angle under 30 degrees | 30 | 895 (1 in 7,200) |
| Time, from the shoreline to the cleaned mesh | 1 min 46 s | 12 min 39 s |
| Memory, all programs together | 1.1 GB | 6.3 GB |

*`python docs/tools/constraints_at_scale.py 100000 860000`, one run each.*

## In parallel

The front is cut into tiles like the other steps, with one difference: only the front itself is cut, since there is no work behind it. A tile holds about 1,500 points of the front, gets eleven rows of its neighbours as a halo, and advances
eight rows. All new points are then checked against every point there is, and the tiles are cut again somewhere else. A tile is given every point within three *h* of the front, so that it never works in water already filled. Tiles depend only on the points, so one core and several cores give the same mesh to the last bit.
Tests check this.

A front of 518,000 points took 27 s on one core and 20 s on two. How the other steps use the cores is described in [Parallel processing](PARALLEL.md).

## Accuracy

Constraint nodes, weirs and straight shorelines put many points exactly on a line or circle, where rounding can give the wrong side. Both questions the triangulation asks, *which side of the line?* and *inside the circle?*, are
answered with an error bound, and exactly where the bound does not decide (`exact.py`, after Shewchuk 1997). The first triangulation comes from Qhull, which can drop points where a mesh
spans the globe and a harbor; those are put in one by one with the exact tests.

## Results

![Share of interior nodes with six neighbours after each step, for four domains and both starts](meshing_steps.png)

| At random &rarr; in rows | Sample harbor | Island | Island, 60 lines | Globe, 3 nests |
|---|---|---|---|---|
| Nodes | 10,831 &rarr; 11,633 | 47,971 &rarr; 49,701 | 48,254 &rarr; 49,390 | 5,637 &rarr; 6,404 |
| Interior nodes with six neighbours | 85% &rarr; 87% | 87% &rarr; 95% | 87% &rarr; 94% | 84% &rarr; 87% |
| Quality, mean minus 3 standard deviations | 0.892 &rarr; 0.917 | 0.937 &rarr; 0.960 | 0.921 &rarr; 0.947 | 0.902 &rarr; 0.925 |
| Quality of the worst 1% | 0.856 &rarr; 0.898 | 0.926 &rarr; 0.943 | 0.906 &rarr; 0.932 | 0.879 &rarr; 0.907 |
| Elements with an angle under 30 degrees | 7 &rarr; 0 | 3 &rarr; 0 | 48 &rarr; 3 | 1 &rarr; 0 |
| Elements with an angle over 90 degrees | 0.66% &rarr; 0.12% | 0.04% &rarr; 0.02% | 0.24% &rarr; 0.12% | 0.44% &rarr; 0.08% |
| Edges shorter than 0.7 *h* | 0.23% &rarr; 0.01% | 0.03% &rarr; 0.00% | 0.12% &rarr; 0.04% | 0.08% &rarr; 0.00% |
| Iterations of the forces | 93 &rarr; 14 | 79 &rarr; 9 | 100 &rarr; 9 | 74 &rarr; 11 |
| Time (s) | 5.6 &rarr; 3.3 | 13.5 &rarr; 7.8 | 14.0 &rarr; 8.7 | 2.8 &rarr; 1.9 |

*Quality is 1 for an equilateral triangle. All domains are made up, so that everyone can repeat this: `python docs/tools/compare_starts.py`. One run each on 2 cores.*

- **Open water gains most.** With 517,000 nodes in the island's domain, 97% have six neighbours, and the mesh took 69 s instead of 100 s.
- **Narrow water gains least.** In creeks one or two elements wide there is no room for rows. The harbor goes from 85 to 87%.
- **More nodes are the price**: 2 to 4% in the island's domains, 7% in the harbor and 14% on the small globe. The earlier meshes were a little coarser than the size function asks for; these follow it.

### On real coasts

![One mesh of the world ocean in four views, from the whole globe to New York Harbor](sphere_view.png)

*The world ocean with nests down to 100 m in New York Harbor: 136,000 nodes, 257,000 elements.*

With the full resolution GSHHS shoreline and ETOPO2 depths:

| At random &rarr; in rows | Mid-Atlantic Bight, 2 km and 300 m | US East and Gulf coasts, 1 km, New York at 30 m | World ocean, 45 km to 100 m |
|---|---|---|---|
| Nodes | 33,840 &rarr; 39,061 | 113,002 &rarr; 131,553 | 130,899 &rarr; 139,379 |
| Interior nodes with six neighbours | 86% &rarr; 87% | 85% &rarr; 87% | 85% &rarr; 87% |
| Quality of the worst 1% | 0.868 &rarr; 0.886 | 0.868 &rarr; 0.900 | 0.890 &rarr; 0.905 |
| Smallest angle (degrees) | 22.7 &rarr; 29.1 | 5.6 &rarr; 22.8 | 12.1 &rarr; 18.9 |
| Elements with an angle under 30 degrees | 18 &rarr; 1 | 39 &rarr; 12 | 64 &rarr; 13 |
| Elements with all nodes on the shore | 42 &rarr; 31 | 64 &rarr; 49 | 91 &rarr; 56 |
| Edges shorter than 0.7 *h* | 0.04% &rarr; 0.08% | 0.07% &rarr; 0.02% | 0.14% &rarr; 0.04% |
| Time (s) | 17 &rarr; 13 | 44 &rarr; 33 | 42 &rarr; 39 |

*Same steps as above, on 2 cores, one run each; nothing repaired by hand. The Bight has more short edges because channels get nodes in midstream.*

Real coasts showed what made-up ones had not, and four parts of the method come from them: points are never lost where sizes differ by a factor of thousands, the forces weigh every edge against its own size,
nodes pushed onto each other are merged, and narrow channels get nodes in midstream.

Not measured yet: more than 2 cores, and the effect on a model run.

## Settings

| | In the viewer | Command line (`oceanmeshstudio build ... --set`) | Python |
|---|---|---|---|
| How points start | **Generate mesh**, *First points* | `start=random` | `generate(D, S, init="random")` |
| Lines that meet | **Constraints**, *Lines that meet* | `lines=apart` | `build_constraints(D, S, meeting="apart")` |
| Share of the constraints that may be lost | **Generate mesh** | `lost=0.7` | `generate(D, S, lost=0.7)` |

`start=random` with `lines=apart` gives the meshes of version 1.8. A project saved with an earlier version uses the new way and says so when it is opened.

```python
from oceanmeshstudio import Domain, Nest, SizeOptions, build_size, generate, load_layer
from oceanmeshstudio import regular
from oceanmeshstudio.pipeline import improve, mend_worst

D = Domain([Nest("bay", outline=[ring], shorelines=[load_layer("shoreline.shp")], h0=100, size=SizeOptions(dis=0.15, max_el=2000))])
S = build_size(D)
D.sdf(points), S(points)                                      # the two questions generation asks (points in metres: D.from_lonlat)
mesh = generate(D, S)                                         # steps 1 to 3
mesh = regular.finish(mesh, D, S, short=regular.SHORT)[0]     # step 4
mesh = improve(mend_worst(mesh)).mesh                         # step 5 and cleaning
```

The numbers above are constants at the top of `front.py`, `meeting.py` and `regular.py`, each with a line on what it means.

## Sources

Written from these papers, not from other programs' code.

- S. Rebay (1993), *Efficient unstructured mesh generation by means of Delaunay triangulation and Bowyer-Watson algorithm*, Journal of Computational Physics 106, 125–138.
- H. Erten and A. &Uuml;ng&ouml;r (2009), *Quality triangulations with locally optimal Steiner points*, SIAM Journal on Scientific Computing 31, 2103–2130.
- D. Engwirda (2014), *Locally optimal Delaunay-refinement and optimisation-based mesh generation*, Ph.D. thesis, University of Sydney.
- D. Engwirda (2017), *JIGSAW-GEO (1.0)*, Geoscientific Model Development 10, 2117–2140.
- J. Ruppert (1995), *A Delaunay refinement algorithm for quality 2-dimensional mesh generation*, Journal of Algorithms 18, 548–585.
- J. R. Shewchuk (1997), *Adaptive precision floating-point arithmetic and fast robust geometric predicates*, Discrete & Computational Geometry 18, 305–363.
- P.-O. Persson and G. Strang (2004), *A simple mesh generator in MATLAB*, SIAM Review 46, 329–345.
- K. J. Roberts, W. J. Pringle and J. J. Westerink (2019), *OceanMesh2D 1.0*, Geoscientific Model Development 12, 1847–1868.
- K. J. Roberts, R. dos Santos Gioria and W. J. Pringle (2021), *SeismicMesh: Triangular meshing for seismology*, Journal of Open Source Software 6(57), 2687.

---

*Keith Roberts*
