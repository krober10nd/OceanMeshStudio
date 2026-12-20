## MODIFIED Requirements

### Requirement: Constraints kept and dropped
The system SHALL enforce a constraint layer only in the nests it is assigned to (ticked in each nest's card; by default the finest nest whose outline holds the layer's centre, else the outer nest): resampled points where another nest decides the domain are left out first, as outside their nest, and lines are cut to the nests' surroundings before resampling. The system SHALL show, before generation, which constraint lines will be mesh edges and which pieces are dropped and why: kept (green, with their fixed points), dropped near the meshing boundary, dropped in a conflict with another constraint (within the collar or crossing), dropped as a piece too short, each with its own colour and a legend, with a per-layer table of points kept and dropped for each reason (and outside the nest) that fits the panel; the original lines are hidden while the preview is shown. After generation, segments that could not be made mesh edges SHALL be counted and marked.

#### Scenario: Dropped near the boundary
- **WHEN** a constraint line runs closer than half the local size to the shoreline for part of its length
- **THEN** that part is drawn as dropped near the boundary and counted against its layer, and the rest is drawn as kept

#### Scenario: Only in its nest
- **WHEN** a constraint layer that crosses the whole domain is assigned to nest 2
- **THEN** only its pieces inside nest 2 (and outside any finer nest) are resampled and kept; the rest is counted as outside its nest and not drawn
