# Change: Can the mesh be relied on? Channels, time step, quality report

Status: agreed 2026-12-23 (Keith asked for the "trust in the mesh" ideas in this round); built on `trust-in-the-mesh`, on top of `build-transect-everyday`.

## Why
- The checks look at the shape of the elements. A mesh can pass them all and still choke a channel, because its elements are too coarse for it.
- The time step of a run is set by the worst node of a million, and nothing shows which one it is or what mending it would gain.
- Who gets a mesh has no record of how it was made, from what, and how good it is.

## What changes
**A. What the channels carry.** Cross-sections from bank to bank, placed by themselves or along given lines: flow area, conveyance, deepest point and elements across, mesh against elevation model. On the map, as a list
that leads to the transect, and as a table.
**B. Time step.** The largest one the mesh allows, what it would be without its tightest nodes, the places in the way of the one wanted, a colouring, and a way to mend them.
**C. Quality report.** One self-contained page. A generated mesh keeps the settings it was made with in its history, so that the report can state them.

## Impact
- Specs: `viewer`.
- Code: new `conveyance.py`, `timestep.py`, `quality_report.py`, `gui/trust.py`; a colour field `timestep`; `settings` in the first step of a mesh's history (projects keep it). Commands `conveyance`, `timestep`, `quality`.
- No new dependency.
