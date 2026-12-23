# Change: Generate and even out large meshes in tiles

Status: built 2026-12-22 on `dev-v1.8` and merged by pull request #5 on 2026-12-23, at Keith's request ("if you think seismicmeshes parallelization can be made more efficient and scale
better please pursue that").

## Why
Version 1.7 gained 1.2 to 1.5 times from four cores in building a mesh. Threads wait for each other in Python between short numpy
calls, and evening out, three quarters of the time, is made of those.

## What changes
- Generation (from 40,000 points) and evening out (from 30,000 nodes) are done in tiles by helper programs, after SeismicMesh's domain decomposition:
  balanced tiles in two directions, many rows of neighbours' points so that ten iterations need one exchange, cuts elsewhere each time,
  tiles independent of the number of cores.
- The domain and sizes are shared through one file mapped into memory.
- In a tile, points that would turn a triangle over go in stages with edge flips in between; a tile is seldom triangulated anew.
- Evening out does three instead of seven turns of flips and smoothing after each trial: the same result with 29% less time.

## Impact
- Specs: `mesh-generation`.
- Code: new `tiles.py`; `crew.py` (`Shared`), `meshgen.py` (`Steps`), `regular.py`, `delaunay.py` (`drop`), `operators.py` (`_locate` in pieces).
- Large meshes differ from those of 1.7 in their nodes, not in their quality. Smaller ones keep their iterations bit for bit; evening out differs (fewer turns).
