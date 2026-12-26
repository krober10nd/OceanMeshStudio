# Design

- **A region along the water, not a circle.** Distance is measured through wet cells from the flagged sections, so a neighbouring creek behind a bank stays out. The outline is that water and a little of its banks, with at most 48 corners so
  that it can be dragged. Long stretches (over 25 widths) become several regions.
- **One least squares problem for all nodes of a region**: the mesh's surface against every wet cell; (conveyance / wanted)^0.6 - 1 of every section, which is a share of the depth; differences of the change between neighbours; the change
  itself, growing heavy towards the open ends. Gauss-Newton with bounds: at most 1.25 times the deepest water in a node's elements, at least half its depth, and what the time step allows.
- **Scaling each node by its own sections was tried first** and dropped: nodes that serve two sections were pushed back and forth, with single places at +116%. On a winding river 80 m wide with 120 m elements (sections of their own, 40 m apart), the error went
  from 74% to 11% that way and to 8% with the surface; with the time step kept, 46% and 35%.
- **Nodes on sides, not a remesh.** The sides under which the elevation model hides most of its water are split at the deepest place, then sides are turned and only the new nodes moved. What was there keeps its place.
- **Doubt is one-sided.** Where the elevation model seems wrong the mesh may be made to carry more, never less.
- **Not doubted**: ground with the two waters going on beside each other (levee, spit), a pond (less than 4 widths long), waters that are joined elsewhere, a narrows that is deeper in turn.
- **A preview works on a copy of the surroundings** (`workarea.py`), so it takes under 0.1 s also in a mesh of a million nodes, and is put in as one undo step.
