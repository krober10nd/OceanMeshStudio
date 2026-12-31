# Change: Refine a mesh that is too coarse for the time step, for models such as SCHISM

Status: asked for by Keith on 2026-12-30 (a smallest Courant number for Eulerian-Lagrangian schemes such as SCHISM's, with progressive refinement of what does not meet it; only for such models, not for ADCIRC); built on `schism-courant`, from `main`.

## Why
- The Courant tools only knew the limit of explicit models: elements that are too small. SCHISM has the opposite one, and its manual asks for a Courant number above 0.4.
- The size function had a smallest Courant number, but with OceanMesh2D's wave speed for ADCIRC, which adds √(g/h) and counts at least 1 m of water: at 1 m it allowed sides twice as long as SCHISM's manual does.

## What changes
**A. Measure** (`coarse.py`, `quality.side_courant`): Courant number of every side as in SCHISM's manual; the check `too_coarse`; places; about how many nodes refining adds.
**B. Refine** (`coarse.refine`): halve what is too long, even out, measure again. In `timestep`, `fix` and `build --fix` with `--model schism`, with a record for the viewer.
**C. Viewer**: what the mesh is for, in one choice; the list of places, refine one or all, colours, walkthrough, report.
**D. Building**: sizes held small enough for the time step.

## Impact
- Specs: `mesh-improvement`, `viewer`, `sizing-and-domain`.
- Nothing changes for ADCIRC, which stays the default.
- A size function with a smallest Courant number set by hand, and ADCIRC chosen, works as before.
- No new dependency.
