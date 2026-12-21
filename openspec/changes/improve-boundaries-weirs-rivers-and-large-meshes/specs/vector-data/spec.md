## MODIFIED Requirements

### Requirement: Edit points
The system SHALL let the user drag, add and delete (Alt-click) points of a layer in view (up to 30,000 points), and
delete sections (see Delete sections), with Ctrl+Z undo and Esc to stop; closed rings stay closed unless a section of
them is deleted. Points SHALL be added with a visible **Add points** tool: a click on a line inserts a point there, and a
click beyond the end of an open line, after choosing that end, extends it; double-clicking a line also inserts a point.
Several points SHALL move together (see Select and move points together). Editing a layer that a nest or a constraint set
uses SHALL mark the steps that used it out of date.

#### Scenario: Move and undo
- **WHEN** a vertex is dragged and Ctrl+Z pressed
- **THEN** the layer shows the move, then returns to the original point

#### Scenario: Add points to a boundary
- **WHEN** Add points is on and a ring of 20 points is clicked at three places along its lines, its closing line included
- **THEN** the ring has 23 points in order, is still closed, and three undos restore it

#### Scenario: Extend a line
- **WHEN** Add points is on, the last point of an open line is clicked, and then two places beyond it
- **THEN** the line is two points longer

## ADDED Requirements

### Requirement: Select and move points together
While editing a layer's points, the system SHALL let the user select points by dragging a box with the mouse and move
them as a group:
- a drag that starts on empty map draws the box; every point inside is selected and highlighted, with their number;
- Shift adds to the selection; Alt takes away from it;
- dragging any selected point moves them all by the same shift, shown while dragging;
- the arrow keys nudge the selection by 1 pixel (Shift: 10); Delete removes the points and
  joins their neighbours; Esc clears the selection, then stops editing;
- hold Space to pan.
Selected points MAY belong to several lines of the layer. Lines SHALL stay joined to their points that were not
selected, and rings SHALL stay closed. One group move SHALL be one undo step. Crossings made by the move SHALL be marked
on the map.

#### Scenario: Move a group
- **WHEN** a box is dragged round 12 points on two lines and one of them is dragged 300 m east
- **THEN** all 12 move by the same shift, every other point is unchanged, and one Ctrl+Z puts the 12 back

#### Scenario: Ring start in the group
- **WHEN** the selection includes the first point of a ring whose first point is repeated at its end
- **THEN** both copies move and the ring stays closed

#### Scenario: Crossing
- **WHEN** a group is moved so that its line crosses another line
- **THEN** the move is kept and each crossing is marked

#### Scenario: Step status
- **WHEN** points of a shoreline that a built nest uses are moved as a group
- **THEN** steps 2, 3 and 4 show red crosses
