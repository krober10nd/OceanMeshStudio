# Parallel processing in OceanMeshStudio

![New York Harbor and its rivers as a shaded relief of the mesh, one colour for each tile, with a close-up of the boundary between two tiles in the East River at the Williamsburg Bridge](parallel_hero.png)

*Part of a mesh of the US East Coast and Gulf of Mexico with 228,000 nodes and 411,000 elements. Element size is 35 m in New York Harbor and its
rivers and up to 60 km in the open Atlantic. Each colour is one tile.*

## Summary

- OceanMeshStudio uses all processor cores by default. You can set a smaller number.
- The mesh is identical, to the last bit, for any number of cores on the same computer.
- Meshes of about 40,000 nodes or more are split into tiles, which are generated in parallel.
- It runs in parallel on one computer. It does not run across several computers.

## Threads and worker processes

![Left: threads work on fixed pieces of one shared array. Right: worker processes receive tiles and read one shared file](parallel_ways.png)

Two methods are used, because Python runs only one thread at a time except while numpy or scipy is working on an array.

| | Threads | Worker processes |
|---|---|---|
| Used for | long numpy operations on large arrays | many short Python operations |
| Unit of work | 32,768 rows of an array | one tile, or one area of the mesh |
| Memory | shared | each tile is copied to the worker; the domain and size function are in one memory-mapped file that all workers read |
| Code | `parallel.py` | `crew.py`, `tiles.py` |

A worker process is a separate Python program that uses one core. Workers start when first needed and close after 30 seconds without work. If they cannot
be started, the main program does the work and the result is the same.

## Method used for each step

| Step | Method |
|---|---|
| Domain, size function, joining nests | threads; several nests at once if memory allows |
| **First points, laid in rows, from 6,000 nodes on shorelines and lines** | **worker processes, tiles of about 1,500 points of the front** ([how it works](MESHING.md#in-parallel)) |
| Mesh generation iterations, under 40,000 points | threads |
| **Mesh generation iterations, 40,000 points or more** | **worker processes, tiles of about 20,000 points** |
| Delaunay triangulation, 80,000 points or more | threads, tiles of about 40,000 points |
| Improving node connectivity, under 30,000 nodes | threads |
| **Improving node connectivity, 30,000 nodes or more** | **worker processes, tiles of about 15,000 nodes** |
| *Fix the obvious ones* | worker processes, up to 48 separate problem areas at a time |
| *Improve*, when the mesh is processed in several parts | worker processes, one part each |
| Mesh checks, element quality, depths, reading and writing `fort.14` | threads |
| Reading large elevation grids | threads for netCDF-4, separate processes for GeoTIFF |

"Improving node connectivity" is the step the viewer calls *evening out the connections*. It gives as many interior nodes as possible six neighbours.

## How the mesh is split into tiles

![The same mesh split three times. The tile boundaries move each time](parallel_tiles.png)

*The finished mesh, split the way mesh generation splits it the first three times. About three quarters of the nodes are near New York, so most tiles are there.*

Tiles are balanced by number of nodes, not by area. The points are split in two near the median along the longer direction, and each half is split again until
tiles hold about 20,000 points. One tile can cover the whole Gulf of Mexico and another a few kilometres of the Hudson.

Mesh generation repeats these steps:

1. Split the points into tiles. Give each tile a copy of the nearby points of its neighbours (the halo, described below).
2. Send the tiles to the workers. A worker that finishes a tile takes the next one. Each tile does ten iterations.
3. Collect the new positions of each tile's own points and discard the halo.
4. Compute the quality of the whole mesh and stop if it is good enough.
5. Otherwise split again, with each boundary moved at random by up to a quarter of a tile width.

This is based on the domain decomposition in [SeismicMesh](https://doi.org/10.21105/joss.02687) (Roberts, Gioria and Pringle 2021), which used strips and exchanged points
after every iteration.

## Avoiding errors at tile boundaries

![Left: one tile, its halo and its boundary. Right: separate patches of elements changed at the same time](parallel_halo.png)

**Halo.** The force on a node depends on its neighbours, and at the edge of a tile some neighbours belong to another tile. Each tile therefore also gets a copy
of the nodes just outside its boundary, eight rows deep. This copy is called the halo; other codes call these ghost nodes. The outermost one to two rows of the halo are
held fixed and the rest move with the tile.

**Why ten iterations.** Holding the outer rows fixed is an approximation. Its effect moves inward by about one row per iteration, so within ten iterations it can only reach the
outermost few rows of the tile's own nodes. The boundaries then move, so those nodes are usually inside a tile for the next ten iterations.

**Improving connectivity.** This step makes small changes around nodes that do not have six neighbours: moving, adding or removing a node, or flipping edges. Each change is
made in a patch of elements about four rings of nodes in radius. Patches that are changed at the same time have no elements in common, so they cannot conflict. A change is kept
only if it improves its patch. Nodes on a tile boundary stay fixed for ten rounds, until the tiles are split again.

**Fix the obvious ones.** Problem areas repaired at the same time have no nodes in common.

## Why the mesh does not depend on the number of cores

- The size of the pieces, tiles and patches depends only on the mesh and on fixed settings.
- Each thread writes only its own rows of the result, and sums are always added in the same order.
- Random numbers use fixed seeds that depend on the tile, not on the worker.

The mesh on this page was generated with the number of cores set to 1, 2 and 3, and the three results were identical. The automatic tests check this as well. On a different
computer the last digits can differ, because numpy may use different processor instructions.

## Performance

![Left: when each tile was processed in one run with two workers. Right: time to generate 507,000 nodes on three computers, versions 1.7 and 1.8](parallel_time.png)

*Left: the mesh on this page, on 2 cores. Green: rows of points; blue: iterations; orange: connectivity. Right: a test domain with one nest, 60 iterations ([details](GUIDE.md#7-speed-and-memory-measured)).*

- The mesh on this page took 198 s on 1 core and 123 s on 2 cores, from the shorelines to the finished mesh (one run each).
- A mesh of 507,000 nodes was 2.3 times as fast on 4 cores as on 1 on Linux, and 2.1 times on Windows. Four independent programs on the same computers did 2.7 and 2.6 times the work
  of one, so that is close to the most they allow.
- More than 4 cores have not been measured yet.
- Speed is limited by the work done outside the workers (splitting, joining, the final triangulation and cleaning) and by waiting for the last tile before each new split.
- Mesh generation needs about 2.5 GB of memory for each million nodes. The number of workers is limited so that, at 300 MB each, they use at most 30% of the computer's memory.

### Scaling test

`docs/tools/parallel_scaling.py` measures how the speed changes with the number of cores on your computer. It makes one mesh of the world ocean with a refinement zone around New York:
1.24 million nodes and 2.37 million elements, about 25 km in the open ocean, 1 km at the coast from Virginia to Massachusetts, 100 m around New York and 35 m in its harbor and rivers. The shorelines are included.

```
python docs/tools/parallel_scaling.py --quick      # a small mesh first, to see that everything works
python docs/tools/parallel_scaling.py              # the test: every number of cores, twice
```

- It needs numpy, scipy and 10 GB of free disk space. On 2 cores, 8 GB of memory were enough. On a laptop, plug it in, close other programs and keep the lid open.
- Results are saved after every run in `scaling_full.json`. If the test is stopped, the same command continues it.
- For each number of cores it also measures the work of that many independent programs. This is the most the computer allows: slower cores, shared memory and heat keep it below the number of cores.
- The runs go from most cores to fewest and back, with pauses to cool down.

## Setting the number of cores

| Where | How |
|---|---|
| Viewer | **Settings and help, Processor cores…** The setting is saved. *Compare on this computer* times 1, 2, 4, ... cores; *Larger test* does so on a mesh that keeps them all busy |
| Command line | `oceanmeshstudio --cores 8 improve fort.14 out.14`; `oceanmeshstudio cores` prints the comparison, with `--larger` on a larger mesh |
| Python | `oceanmeshstudio.parallel.set_cores(8)` |
| Environment variable | `OCEANMESHSTUDIO_CORES=8`; `OCEANMESHSTUDIO_WORKERS` for reading GeoTIFF only |

*Stop* cancels the work and leaves the mesh as it was. *Stop after this iteration* keeps the mesh made so far. When tiles are used, it takes effect after the current ten iterations.

The tiles are used only while the mesh is being made and are not saved. To run a model in parallel, partition the finished mesh with the model's own tool, such as `adcprep` for
ADCIRC (Advanced Circulation model).

## Adding parallel code

```python
import numpy as np
from oceanmeshstudio import crew, parallel as par

# threads: one row of output for each row of input
length = par.rows(lambda s: np.hypot(*(P[edges[s, 0]] - P[edges[s, 1]]).T), len(edges))

# threads: any number of output rows from each piece, joined in order
long_ones = par.pick(lambda s: s.start + np.flatnonzero(length[s] > 1000), len(length))

# worker processes: the function is given by name so that a worker can import it
results = crew.each("oceanmeshstudio.regular:_tile", tasks)
```

1. Do not let the size of a piece of work depend on `par.cores()`.
2. Do not add floating-point numbers across pieces. A different order gives different rounding.
3. Give each piece its own random number seed, based on its position.
4. Use worker processes, not threads, for many short Python operations. Threads made *Improve* slower (20 s instead of 11 s).
5. Use `crew.Shared` for large data that every task needs.
6. Test that 1 core and several cores give identical results, as in `tests/test_parallel.py` and `tests/test_tiles.py`.

---

*Keith Roberts*
