# How OceanMeshStudio uses your processor cores

![New York Harbor and its rivers as a lit relief of the mesh, one colour for each tile, with a close-up of two tiles meeting in the East River at Roosevelt Island](parallel_hero.png)

*One mesh of the US East Coast and Gulf of Mexico: 194,000 nodes, 348,000 elements, from 35 m in New York's harbor and rivers to 60 km in the
open Atlantic. Here is the harbor, coloured by the tiles of one cut: the Hudson, East, Harlem, Passaic and Hackensack Rivers, both Kills and
Jamaica Bay, all joined to the sea. Depths are drawn 34 times and land 9 times too tall.*

**In short**

- All cores are used from the start, or as many as you choose. There is nothing to install or configure.
- **The mesh does not depend on the number of cores.** On the same computer it is the same to the last bit on 1 core and on many.
- From about 40,000 nodes a mesh is generated in tiles, several at a time.
- It is parallel on one computer, not across several.

## Two ways of sharing work

![Threads share one array in fixed pieces; helper programs take tiles and map one shared file](parallel_ways.png)

Python runs one thread at a time, but numpy and scipy let other threads run while they work on an array. So the kind of work decides:

| | Threads | Helper programs |
|---|---|---|
| Good for | a few long numpy steps on large arrays | thousands of short steps in Python |
| Unit of work | 32,768 rows | a tile, or an area of the mesh |
| Memory | everything shared | the tile is sent; the domain and its sizes lie in one file mapped into memory |
| Code | `parallel.py` | `crew.py`, `tiles.py` |

Helpers are Python programs without a window. They start when first needed, close after 30 seconds without work, and use one core each. If
none can be started, the work is done in the main program with the same result.

## Where each is used

| Step | How it is shared |
|---|---|
| Domain, sizes, joining nests | threads, over rows of the grids; nests side by side as far as memory allows |
| Iterations, under 40,000 points | threads |
| **Iterations, from 40,000 points** | **helpers, in tiles of about 20,000 points** |
| Delaunay triangulation, from 80,000 points | threads, in tiles of about 40,000 points, then joined |
| Evening out the connections, under 30,000 nodes | threads, in groups of 250 patches |
| **Evening out the connections, from 30,000 nodes** | **helpers, in tiles of about 15,000 nodes** |
| *Fix the obvious ones* | helpers, in rounds of up to 48 areas that do not touch |
| *Improve*, when it has several parts | helpers, one part each |
| Checks, quality, depths, `fort.14` | threads |
| Large elevation grids | netCDF-4: threads. GeoTIFF: separate decoding programs |

## Tiles that follow the grading

![The same mesh cut three times: the tiles lie elsewhere each time and hold similar numbers of nodes, from the whole Gulf of Mexico to part of New York Harbor](parallel_tiles.png)

*The finished mesh, cut as generation cuts it on its first three turns. Most tiles lie around New York, where nearly three quarters of the nodes are.*

A coastal mesh puts most of its nodes in a small part of the map, so strips or squares of equal size would leave most cores waiting. The points
are cut in two along their longer side, near the median, again and again. One tile can be the whole Gulf of Mexico and another a
reach of the Hudson, with a similar amount of work in each. Then, until the mesh is done:

1. **Cut.** Each tile gets its own points and eight rows of its neighbours'.
2. **Work.** Helpers take tiles as they become free. Each triangulates its tile and does ten iterations, mending the triangulation by edge flips where it can.
3. **Join.** Each tile gives back only its own points. Quality is added up over all tiles to decide whether to stop.
4. **Cut elsewhere.** Each cut moves by up to a quarter of a tile, so what was at an edge is soon inside.

The method grew out of [SeismicMesh](https://doi.org/10.21105/joss.02687) (Roberts, Gioria and Pringle 2021), which cut the domain into strips and
exchanged points after every iteration.

## What keeps the seams invisible

![Left: a tile's own nodes, the neighbours' nodes that move with them and the outermost ones held still. Right: coloured patches scattered over a mesh, none touching another](parallel_company.png)

**Company.** A tile's outermost points cannot know how the points beyond them move. That error comes in by about one row an
iteration, so with eight rows of company it reaches at most the tile's own outermost points, weakened, in the last iterations. The next cut lies elsewhere.

**Patches.** Evening out makes small trials around nodes that do not have six neighbours, each in a patch four rings wide. Patches share no element, so
all can be tried at once, and a trial is kept only if its patch comes out better. Nodes shared by two tiles stay for ten rounds; then the tiles are cut elsewhere.

**Areas.** *Fix the obvious ones* works the same way: areas in one round share no node, and what came out well goes into the mesh together, as one step of Undo.

## Why the result never changes

- Pieces, tiles and patches are cut by the mesh and fixed numbers, never by the number of cores.
- Each piece writes only its own rows, and sums are always added up in the same order.
- Every chance decision has a seed made from the turn and the tile, not from who does the work.

The mesh on this page was built with the number set to 1, 2 and 3: every coordinate and every element is the same. The tests check this too. On *another*
computer the last digits can differ, because numpy uses other processor instructions there.

## What to expect

![Left: a timeline of every tile of one run on two helpers. Right: 507,000 nodes on three computers, before and with tiles](parallel_time.png)

*Left: the mesh on this page on 2 cores. Right: a rough coast with one nest, 60 iterations and evening out
([details](GUIDE.md#7-speed-and-memory-measured)).*

- The mesh on this page takes about 150 s on 1 core and 105 s on 2, from shoreline to evened-out mesh (averages of two runs).
- With 507,000 nodes, 4 cores are 2.3 times as fast as 1 on Linux and 2.1 times on Windows. Four separate programs that share nothing
  get 2.7 and 2.6 times the work done there, so that is most of what those computers can give.
- The gaps in the timeline are work outside the helpers: cutting, joining, the last triangulation (on threads) and cleaning. They limit the
  gain from many cores. **More than 4 cores have not been measured yet.**
- Allow about 2.5 GB of memory for each million nodes. Helpers are limited to what fits in 30% of the computer's memory, at 300 MB each.

## Choosing the number of cores

| Where | How |
|---|---|
| Viewer | **File, Processor cores…** The choice is kept, and *Compare on this computer* times 1, 2, 4, ... cores |
| Command line | `oceanmeshstudio --cores 8 improve fort.14 out.14`; `oceanmeshstudio cores` prints the comparison |
| Python | `oceanmeshstudio.parallel.set_cores(8)` |
| Environment | `OCEANMESHSTUDIO_CORES=8`; `OCEANMESHSTUDIO_WORKERS` for reading GeoTIFF only |

*Stop* ends the work of all threads and helpers and leaves the mesh as it was. *Stop after this iteration* keeps the mesh so far; in tiles, it ends after the ten iterations in hand.

The tiles serve mesh generation only and are not saved. To run a model in parallel, divide the finished mesh with the model's own tool, such as `adcprep` for
ADCIRC (Advanced Circulation model).

## Adding parallel code

```python
import numpy as np
from oceanmeshstudio import crew, parallel as par

# long numpy work: one row of the answer for each row of the input
length = par.rows(lambda s: np.hypot(*(P[edges[s, 0]] - P[edges[s, 1]]).T), len(edges))

# any number of answers from each piece, joined in order
long_ones = par.pick(lambda s: s.start + np.flatnonzero(length[s] > 1000), len(length))

# many short steps in Python: name a function, so that a helper can find it
results = crew.each("oceanmeshstudio.regular:_tile", tasks)
```

1. Cut the work by the data, never by `par.cores()`.
2. Do not add up floating-point numbers across pieces: in another order they round differently.
3. Give each piece its own random numbers, with a seed from its position.
4. Batch short steps before using threads. Threads made *Improve* slower (20 s against 11 s); helpers made it faster.
5. Send large things that all tasks need once, with `crew.Shared`.
6. Test that 1 core and several give the same bits, as `tests/test_parallel.py` and `tests/test_tiles.py` do.

---

*Pictures: `docs/tools/parallel_pictures.py`, from the program's own functions, in the manner of the figures in
[Gmsh 5](https://arxiv.org/abs/2612.27461) (Geuzaine and Remacle 2026). Shorelines, joined by `docs/tools/parallel_shoreline.py`: New York City
Department of City Planning (the five boroughs, at mean high tide), New York State Civil Boundaries (Westchester's Sound shore and Nassau), NOAA medium
resolution shoreline (New Jersey, Connecticut, the Hudson above the city and the rest of the US coast), and GSHHS, full resolution, for other countries
only (Wessel and Smith 1996). Relief: the elevation model in [oceanmesh](https://github.com/CHLNDDEV/oceanmesh), smoothed over about 60 m. It is too
coarse for the smaller rivers, so many of the depths drawn in them are those of the nearest water it has: for the picture, not for a model.
Keith Roberts.*
