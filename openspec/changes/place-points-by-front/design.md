# Design

## What was tried
A throwaway prototype outside the repository, against `main` at 51cafa5, on 2 cores of a Linux computer, one run each. Distances, sizes, constraint sets, forces, evening out and hill climb were those of `main`, unchanged. "Front" is the whole chain. No domain is a real coast.

| | Sample harbor | Crinkled island | The same, finer | With many constraints | Globe, 3 nests, a weir |
|---|---|---|---|---|---|
| Nodes, now | 10,849 | 47,977 | 509,335 | 48,362 | 5,637 |
| Nodes, front | 11,757 | 49,813 | 518,345 | 49,365 | 6,380 |
| Six neighbours | 85 → 88% | 87 → 96% | 87 → 98% | 87 → 93% | 84 → 90% |
| Mean quality minus 3 standard deviations | 0.893 → 0.923 | 0.937 → 0.964 | 0.942 → 0.980 | 0.910 → 0.941 | 0.903 → 0.933 |
| Quality of the worst 1% | 0.856 → 0.904 | 0.926 → 0.945 | 0.931 → 0.967 | 0.891 → 0.922 | 0.880 → 0.917 |
| Elements with an angle under 30 degrees | 6 → 2 | 3 → 0 | 8 → 0 | 32 → 0 | not measured |
| Elements with an angle over 90 degrees | 0.75 → 0.11% | 0.04 → 0.01% | 0.02 → under 0.01% | 0.28 → 0.03% | not measured |
| Edges shorter than 0.7 of their size | 0.23 → 0.08% | 0.03 → under 0.01% | 0.01 → under 0.01% | 0.15 → 0.03% | 0.08 → 0.05% |
| Iterations | 91 → 29 | 79 → 19 | 69 → 19 | 100 → 19 | 74 → 66 |
| Time altogether (s) | 3.9 → 3.3 | 10.5 → 7.0 | 80.6 → 65.9 | 12.8 → 8.4 | 2.2 → 2.6 |

- The worst-first step is in all figures of the front, and in those of today's mesh only for *many constraints* and the globe. Added to today's harbor and island it changed the worst 1% by at most 0.001 and no count of small angles.
- *Many constraints*: 3,290 line edges and 1,500 single points in the crinkled island.
- **Constraints at scale**: 105,549 line edges and 26,817 single points in a mesh of 717,847 nodes, front only. All were kept. 48 s to the mesh, 109 s with evening out, 1.7 GB in the main program. 18 elements of 1.4 million had an angle under 30 degrees.
- **The front in tiles** made the same points to the last bit on 1 and 2 cores wherever this was compared (harbor, both islands, globe). At 519,000 nodes it took 33 to 38 s on 1 core and 21 to 24 s on 2.

**Not tried**: all parts together in one run, a real coast, the ECGC example, a million constraints, more than 2 cores, more than 720,000 nodes. The spec's numbers for these are aims.

## What was measured with the finished code
`docs/tools/compare_starts.py`, on 2 cores, one run each, all steps included. The tables above are the prototype's and are kept as the record of what was decided on.

| At random &rarr; in rows | Sample harbor | Island | Island, 60 lines | Globe, 3 nests |
|---|---|---|---|---|
| Nodes | 10,831 &rarr; 11,633 | 47,971 &rarr; 49,701 | 48,169 &rarr; 49,327 | 5,637 &rarr; 6,404 |
| Interior nodes with six neighbours | 85% &rarr; 87% | 87% &rarr; 95% | 87% &rarr; 94% | 84% &rarr; 87% |
| Quality, mean minus 3 standard deviations | 0.892 &rarr; 0.917 | 0.937 &rarr; 0.960 | 0.924 &rarr; 0.946 | 0.902 &rarr; 0.925 |
| Quality of the worst 1% | 0.856 &rarr; 0.898 | 0.926 &rarr; 0.943 | 0.910 &rarr; 0.932 | 0.879 &rarr; 0.907 |
| Elements with an angle under 30 degrees | 7 &rarr; 0 | 3 &rarr; 0 | 30 &rarr; 7 | 1 &rarr; 0 |
| Elements with an angle over 90 degrees | 0.66% &rarr; 0.12% | 0.04% &rarr; 0.02% | 0.21% &rarr; 0.12% | 0.44% &rarr; 0.08% |
| Edges shorter than 0.7 *h* | 0.23% &rarr; 0.01% | 0.03% &rarr; 0.00% | 0.09% &rarr; 0.04% | 0.08% &rarr; 0.00% |
| Iterations of the forces | 93 &rarr; 14 | 79 &rarr; 9 | 100 &rarr; 9 | 74 &rarr; 11 |
| Time (s) | 5.6 &rarr; 3.3 | 13.5 &rarr; 7.8 | 15.3 &rarr; 9.8 | 2.8 &rarr; 1.9 |

- The island with half the sizes and more: 509,334 and 516,902 nodes, six neighbours 87% and 97%, 8 and 0 elements under 30 degrees, 99 and 61 s.
- The front alone, 518,000 points: 26 s on 1 core, 21 s on 2, the same points to the last bit. That is 0.8 of the time; the spec aimed at 0.75 and now says 0.8.
- Constraints at scale: 105,549 line edges and 29,579 single points in 713,602 nodes. All kept, no edge needed a flip, smallest angle 30.1 degrees, quality of the worst 1% of the elements beside them 0.886. Front 23 s, to the mesh 37 s, everything 131 s, 1.7 GB in the main program.
- A million constraints (1 January 2027): 1,012,250 points in 3,236,934 nodes, all kept, one edge flipped, 759 s, 6.3 GB. Lines that end at the shoreline had made most of the worst elements (smallest angle 4.5 degrees at 117,000 points); ending 0.85 of a size before it gives 25.9.

**Found while building**
- *A corner of the domain with one element* was cut off by cleaning, as an element with one neighbour carries no flow. The front leaves more of these than a random start (12 against 6 on the island). They are opened by a flip before the last step.
- *Shoreline and outline that end 0.2 of a size apart* gave two nodes there. Loose ends count as one corner now.
- *Real coasts* (GSHHS and ETOPO2: the world ocean to New York Harbor, the ECGC example, the Mid-Atlantic Bight) showed faults that no made-up domain had:
  - Steps along a shoreline went by the smallest size of the domain: 17 million for one line of the globe, and memory ran out. They go by the size there now.
  - Qhull dropped 5,958 of 15,229 shoreline nodes where a tile spanned 90,000 km and held elements of 120 m. Points it leaves out are put in exactly.
  - Tiles did not always know the finished points beside the front, proposed points in filled water, and the front ended with holes. Every point within three sizes goes along now.
  - The forces took one scale for all bars from the longest: 342 elements of the ECGC example differed from a neighbour by more than half; 23 with every bar against its own size.
  - Nodes put back on a crooked shore could land 0.002 of a size apart; of two nearer than 0.4 one goes.
  - Channels 1.0 to 1.4 sizes wide had nodes on their banks only and carried almost nothing (98% less in one section of the sample harbor). They get nodes in midstream; elements with all nodes on the shore are fewer than from a random start.
  - A tile triangulated anew in the middle of an iteration stopped the program; 1.8 has the same fault.
- *The estimate of nodes* is too high for a globe with a very fine nest (26,000 for 16,000 needed in a test). It was so before; not in this change.
- *Remeshing part of a mesh* (Build step *patch*) still starts at random; it can come out less regular than the mesh around it. Not in this change.

## Compared with JIGSAW and Triangle
JIGSAW (current source, built here) was run on the same domains and sizes, on its default settings for a plane mesh.

| | Island, 48,000: chain | JIGSAW | Island, 158,000: chain | JIGSAW |
|---|---|---|---|---|
| Six neighbours | 96% | 94% | 97% | 96% |
| Mean quality minus 3 standard deviations | 0.964 | 0.955 | 0.970 | 0.965 |
| Quality of the worst 1% | 0.945 | 0.933 | 0.952 | 0.942 |
| Smallest angle | 35.3 | 33.7 | 33.6 | 36.7 |
| 1 edge in 1,000 is shorter than, of its size | 0.76 | 0.80 | 0.76 | 0.82 |
| Time (s) | 9.2 | 5.3 | 24.6 | 18.5 |

So the chain is as good as JIGSAW, a little better on most measures and a little worse on short edges. JIGSAW is compiled and faster; its front alone took 0.7 s against 1.7 s. Triangle was not run; its methods are taken from its papers.

| Technique | From | Here |
|---|---|---|
| Points placed off edges by the size function | MESH2D, JIGSAW, Triangle | In the front |
| Merging, splitting and moving nodes, poorest first | MESH2D, JIGSAW | *Improve* has it; now part of generation |
| Limits on how fast sizes grow | MESH2D, JIGSAW | The size function has it |
| Work divided over the points | Triangle, by halving; SeismicMesh, by tiles | Tiles |
| No node in the circle over a constraint edge | Triangle (Ruppert) | **Taken** |
| Exact arithmetic for side and circle tests | Triangle (Shewchuk) | **Taken** |
| Edges not to become short while the mesh is improved | Seen in JIGSAW's meshes | **Taken** |
| Lines meeting at sharp angles treated on their own | Triangle, JIGSAW | **Taken in another form**, see below |
| Nodes on circles round a meeting point | Triangle | Tried and dropped: fine for one junction, but 135 elements under 30 degrees with 60 crossing lines, against 4 for sharing nodes |
| Refining until every angle is large enough | Triangle, MESH2D | Not taken: makes edges shorter than the size function asks for |
| Splitting constraint edges with new nodes | Triangle, JIGSAW | Not taken: with 120 crossing lines JIGSAW's mesh had 1.3% edges shorter than 0.7 of their size, against 0.3% |
| Improving the dual cells too | JIGSAW | Tried in JIGSAW itself: angles over 90 degrees were no fewer |

### Lines that share nodes
Now a line that comes nearer than the collar to another loses its nodes there, so a tributary stops short of its river. Instead, lines are laid longest first. Where a line is nearer than 0.8 of the size to those already laid, it uses their nodes; where it comes clear, one edge joins it on. Crossings, junctions and lines side by side need no rule of their own.

| | 60 crossing lines: cut apart (now) | sharing | 120 crossing lines: cut apart (now) | sharing |
|---|---|---|---|---|
| Line length within half an element of a constraint edge | 93% | 98% | 87% | 97% |
| Farthest a line is from one, in elements | 14.9 | 1.3 | 4.4 | 1.2 |
| Nodes where three or more edges meet | 0 | 72 | 0 | 201 |
| Elements under 30 degrees | 7 | 4 | 21 | 25 |
| Quality of the worst 1% | 0.885 | 0.890 | 0.855 | 0.837 |

Both meshes come from the chain. With 120 lines, lines that meet are paid for with slightly poorer elements beside them.

### A shortest edge while evening out
A trial is refused when it makes an edge shorter than 0.75 of its size, unless it was already so.

| | Island, without | with | Harbor, without | with |
|---|---|---|---|---|
| Shortest edge over its size | 0.67 | 0.73 | 0.62 | 0.70 |
| Edges shorter than 0.7 of their size | under 0.01% | 0 | 0.08% | under 0.01% |
| Six neighbours | 95.6% | 95.3% | 88.1% | 86.9% |
| Quality of the worst 1% | 0.945 | 0.943 | 0.904 | 0.900 |

A few edges between 0.70 and 0.75 remained; where they come from is still to be found. A limit of 0.8 or 0.85 cost clearly more quality. The tables under *What was tried* are without this limit.

### Exact arithmetic
On an island of 315,000 elements, a globe and the harbor no test was too close to call, so it changes no mesh there. For 200,000 nodes put on edges, 0.4% were too close, and 233 of those came out on the wrong side. This happens at straight edges, weirs and constraint lines. An error bound with every test costs little (57 ms instead of 23 ms for 472,000 edges); only what it cannot decide is worked out with whole numbers.

## Decisions
- **The front gives the points, the forces polish.** Forces cannot mend connections, so these have to be right at the start. A front alone leaves seams; forces smooth them.
- **Only questions the domain already answers.** The front asks for the signed distance of points, the boundary's segments, the wanted size at points and the constraint sets. So nests, floodplains, weirs, inverted domains and the globe need nothing of their own.
- **The globe is not special.** The first draft left it out only because it was untested. Its plane keeps angles, so the front runs in it as elsewhere. On a globe of 40 to 150 km it raised nodes with six neighbours from 85 to 90%, also across 180 degrees, with no element turned over.
- **Fronts start from both sides of constraint lines**, not only from shorelines. On the harbor this did more than anything else: obtuse elements fell from 0.38% to 0.10%, and the worst 1% rose from 0.888 to 0.907. It costs about 3% more nodes there.
- **Single points do not start a front**; the front meets them. A front from each would make a seam round each.
- **Every new point is checked against every point there is**, not only those its tile was given. Without this a tile filled water again that was finished, without end. With it no two points come too near, so the front must finish.
- **Only edges with a node of the live front advance**, for the same reason.
- **Crowded boundary nodes are left out.** Keeping every corner sharper than 40 degrees gave the harbor seven times as many short edges as now. Leaving out nodes nearer than 0.8 of the size to one kept brought that below today's.
- **Only along the same shoreline.** The prototype also thinned across narrow water, which could take away a creek's opposite bank. The real one compares nodes of the same piece of shoreline only. Untested.
- **Size only, never shape.** MESH2D also splits elements of the right size but poor shape, which gives its guarantee on angles. Here that would add short edges and cost time step. Poor elements are left to the worst-first step, which may move, flip, merge or split, and reports what it could not mend.
- **Constraint edges by themselves.** If no node lies in the circle that has an edge as its diameter, the edge is in the Delaunay triangulation without any repair. The front refuses such places and the forces push nodes out of them. In the trials without this rule every edge of today's constraint sets was there, and 4 of 1,808 needed flips with 120 lines sharing nodes; recovery by flips stays as a second safeguard. Edges of a set that cross each other cannot both be kept, so a set is checked for these before generation. As built, the rule on circles holds in the front only; in the forces nothing needed it, since recovery by flips found every edge.
- **When constraints are lost.** Generation goes on and warns. It stops when more than half of the line length, or more than half of the single points, is not kept: before any meshing when the sets already show it, else at the end, with the previous mesh left as it is. The share can be set.
- **Another smoother was tried and dropped.** Optimal Delaunay smoothing instead of, or before, the forces was no better on the harbor and the island, and left more small angles before evening out.

## The front in tiles
1. The live front is cut into tiles by `tiles.cuts`, by its own points and not by area, since work is only where the front is.
2. A tile gets the live points in its box, a halo 11 rows deep, and the finished points just behind. It triangulates these, advances 8 rows by itself, and gives back the new points in its box. What it cannot know comes in by a row at a time, so it does not reach the box.
3. The points of all tiles are joined. Where two are too near, the one first in a fixed order stays.
4. The next turn cuts the tiles elsewhere. The front is done when no point is added.

Tiles depend on the points alone, never on the number of cores. Helpers share distances and sizes through `crew.Shared`, as the force iterations do. These and evening out keep their tiles as they are.

## How a row goes
1. Too large: circumradius times the square root of 3 more than 1.35 of the mean size at the corners.
2. Edges to advance from: on the boundary, a constraint line, or shared with an element that is not too large.
3. The new point: on the perpendicular from the edge's middle, at 0.866 of the size, no farther than the circumcentre.
4. Left out: outside the domain or nearer than 0.45 of the size to its edge; nearer than 0.72 of the size to a point or to a better candidate.
5. Insert: split the triangle that holds the point, flip edges. No full triangulation: at 48,000 nodes this took 0.6 s instead of 9.6 s for the whole front.
6. Nothing left to place but elements too large: their circumcentres are tried.

## Risks
- **Real coasts.** Water one or two elements wide leaves no room for rows; expect gains nearer the harbor's than the island's.
- **Constraints that meet at sharp angles** limit the elements between them, whatever the method. With 60 crossing lines, 4 elements stayed under 30 degrees when they shared nodes.
- **A million constraints.** In the prototype the front was the largest single step at 106,000 edges (30 s of 48 s), part of it plain Python loops that become array work.
- **Small globes** gain less time, as most of their nodes are near a coast.

## Sources and licence
To be written from the papers, not from the packages' code and not from the prototype, whose author (Claude) had read `refine2.m`. MESH2D and JIGSAW allow no compensation for using them, and commercial distribution only by arrangement with their author. Triangle may not be sold or put into commercial products without a licence. None of this looks compatible with GPL-3.0-or-later. Shewchuk's exact tests are a separate file in the public domain. This is not legal advice.
- S. Rebay (1993), Journal of Computational Physics 106(1), 125-138.
- H. Erten and A. Ungor (2009), SIAM Journal on Scientific Computing 31(3), 2103-2130.
- D. Engwirda (2014), Ph.D. thesis, University of Sydney; D. Engwirda and D. Ivers (2016), Computer-Aided Design 72, 157-171.
- D. Engwirda (2017), Geoscientific Model Development 10, 2117-2140: JIGSAW-GEO, front and hill climb together.
- J. Ruppert (1995), Journal of Algorithms 18(3), 548-585; J. R. Shewchuk (2002), Computational Geometry 22(1-3), 21-74: constraint edges and their circles.
- J. R. Shewchuk (1997), Discrete & Computational Geometry 18, 305-363: exact tests.
- P.-O. Persson and G. Strang (2004), SIAM Review 46(2), 329-345: the forces.
- SeismicMesh (2021), Journal of Open Source Software, doi 10.21105/joss.02687: tiles and halos.

The guide names these as the sources of the method.
