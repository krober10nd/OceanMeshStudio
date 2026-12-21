## ADDED Requirements

### Requirement: Edit boxes and polygons
A drawn box or polygon, before or after it becomes a nest outline, SHALL be editable:
- **insert a vertex** on any side (a box with an extra vertex becomes a polygon, keeping its tilt);
- **delete a vertex**, down to three;
- **resize** by dragging a corner or vertex; a box stays a rectangle, with the opposite corner still, unless Alt is held;
- **lock**: a locked shape cannot be moved, resized or edited, is marked with a padlock, and stays locked in project
  files.
Each edit SHALL be one undo step. Editing the outline of a built nest SHALL mark its steps out of date.

#### Scenario: Insert into a box
- **WHEN** a vertex is inserted on a tilted box's side and dragged out
- **THEN** the shape has five vertices and the other four have not moved

#### Scenario: Resize a tilted box
- **WHEN** a corner of a box tilted 30 degrees is dragged
- **THEN** it is still a rectangle tilted 30 degrees and the opposite corner has not moved

#### Scenario: Locked
- **WHEN** a locked outline is dragged
- **THEN** the map pans, the outline does not change, and the padlock is highlighted

### Requirement: Options that need an elevation model
For a nest with no elevation model, the Mesh size form SHALL disable wavelength, slope, channels, the Courant limit and
sizes by elevation range, each with the reason beside it ("needs an elevation model in this nest") and a link to add one.
Values already typed SHALL be kept but not used, and return when a model is added.

#### Scenario: No model
- **WHEN** a nest with only a shoreline is chosen
- **THEN** those options are greyed out with the reason, distance and feature size are not, and the size function builds
  without an error

#### Scenario: One nest of two
- **WHEN** only nest 1 has an elevation model
- **THEN** the options are available for nest 1 and disabled for nest 2

### Requirement: Transition between nests
The system SHALL show, before meshing, how element size passes from one nest to the next: each nest's outline, the
blending region shaded between them, and size contours in it. Clicking across a nest's edge SHALL plot size against
distance with the steepest growth rate marked. The user SHALL be able to adjust smoothness (gradation rate, or blend width
and power, also by dragging the edge of the blending region), per pair of nests, and see a quick preview before building
the full size function. A growth rate above the nest's gradation SHALL be flagged.

#### Scenario: Preview
- **WHEN** a 30 m nest lies in a 1 km nest and the blend width is dragged from 2 km to 10 km
- **THEN** the shaded region and the plot update within 2 s, the largest growth rate shown falls, and the full size
  function is marked out of date

#### Scenario: Preview against the result
- **WHEN** the full size function is then built
- **THEN** sizes along the plotted line agree with the preview within 10 %

### Requirement: Boundary spacing explained
Nests and domain SHALL explain the boundary spacing colours in place, without hovering: the target distance between points
on the meshing boundary is half the nest's h0, given in metres. The legend SHALL read:
- blue, closer than the target (under 0.75 times): more points than needed, which can force small elements on the coast;
- green, on target;
- red, farther than the target (over 1.5 times): the coast is simplified and may cut corners.

#### Scenario: In metres
- **WHEN** the domain of a nest with h0 = 30 m is shown
- **THEN** the legend gives the target as 15 m, blue as under 11 m and red as over 23 m
