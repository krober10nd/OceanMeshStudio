# Design

## Bathtub fill
- Cells joined by their sides (not corners) on each nest's grid (h0/2): a gap an element cannot pass is not a way in.
- **Unreached low ground is raised just above the level** in a copy of the elevations used only to tell water from land. The contour, the tests of points and the grids then agree without a special case; sizes and depths use the real elevations.
- **Seeds add to the open water** rather than replace it: a seed behind a levee must not lose the ocean. Both sides of a weir are always seeds, because a weir is meaningless with one side dry.
- A finer nest is seeded along its edge from the coarser ones, outermost first.
- Not on the coarse cells of the whole globe itself.

## Sizes
- Distance and feature size take the shoreline polygons only. With no shoreline (all land from an elevation contour) the contour is the shoreline, as before.
- `max_el_land` comes after the other largest sizes and before the bounds by elevation and the gradation, so the change at the shoreline is graded.

## Heights
- The points are joined by the shortest tree over them (part of their triangulation), so the order in the file does not matter, and no link is longer than a gap.
- Stretches (mean, highest, lowest) reach half way to the neighbouring nodes along the line and `within` to the side.
- The faces and tips of a weir keep the ground's height, whatever the target.
