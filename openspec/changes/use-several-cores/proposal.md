# Change: Use several processor cores

Status: parts A to D built 2026-12-22 on `dev-v1.7`, at Keith's request ("start incrementally and assess performance and accuracy of operations.
The user should specify how many cores/threads to use").

## Why
Everything but nearest-point searches and grid reading ran on one core. Building is where people wait longest.

## What changes
- The user says how many cores are used; the choice is kept, and can be compared on the computer at hand.
- Part A: domain, sizes and generation on several cores, with the same mesh bit for bit for any number.
- Part B: checks, quality and opening meshes of millions of nodes; elevation onto the mesh.
- Part C: Improve and *Fix the obvious ones*: separate problem areas at the same time.
- Part D: better meshes from the generator: six neighbours nearly everywhere, shoreline nodes spaced by the sizes, narrow water left out if wanted.

## Impact
- Specs: `mesh-generation`, `sizing-and-domain`, `mesh-improvement`, `viewer` (added).
- Code: new `parallel.py`; `delaunay.py`, `meshgen.py`, `domain.py`, `grid.py`, `edgefx.py`, `cones.py`, `globe.py`; `speed.py`; `tiff.py` and
  `h5lite.py` follow the setting.
- The mesh of a design differs from the one version 1.6 makes by rounding (triangles are listed in another order). Evening out, on by default, changes and improves meshes, and adds about half the time of the iterations.
