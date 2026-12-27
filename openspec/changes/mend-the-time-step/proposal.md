# Change: Make the mesh allow a time step, a place at a time

Status: agreed 2026-12-27 (Keith asked for a way to act on a Courant violation by rearranging nodes and elements or by changing the bathymetry, like the channel tool; agreed to the mesh first and the bed only when chosen); built on `courant-fix`, from `channels-carry`.

## Why
- The time step panel says which places hold the time step down. What could be done about them was to remove nodes on the whole mesh at once, or to work by hand.
- Removing nodes smoothed the whole mesh afterwards: one node removed moved nearly every other node.
- Changing the depths meant finding the right depth by hand and cutting the bed off flat.

## What changes
**A. A fix for one place** (`stepfix.py`): inside an outline, nodes are moved apart, then edges flipped, then nodes removed, each only where the ones before are not enough; the bed made shallower only when asked, for what is left. Nothing outside the outline changes.
**B. The view of a place**: outline, the mesh before and after coloured by the time step it allows, the bed, the channel's flow before and after, and the reason when the target is not reached. Apply, Skip, or all at once. Also opened from the issue walkthrough.
**C. Removing nodes** (`bound_courant`, `mend`) smooths only the three rings of nodes round each removed one.

## Impact
- Specs: `viewer`.
- Code: new `stepfix.py`, `gui/stepping.py`; `timestep.py` (`groups`, `side_for`, `depth_for`), `meshops.py` (local smoothing), `gui/index.html` (the outline shared with the channel view), `cli.py` (`timestep --fix`).
- A click on a place in the list opens its view instead of only going there.
- No new dependency.
