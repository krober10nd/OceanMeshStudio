# Mesh quality and improvement Specification

## Purpose
Issue detection, operators and the walkthrough (issues.py, operators.py, patch.py, pipeline.py).

## Requirements

### Requirement: Issue markers
The system SHALL detect and mark inverted or zero-area elements, empty one-element holes, low quality, small and large angles, high and low valence and large area change, with a legend; unticked categories are neither drawn nor suggested.

#### Scenario: Turn a category off
- **WHEN** Small angle is unticked
- **THEN** its markers vanish and the walkthrough skips them

### Requirement: Operators
The system SHALL provide untangle, fill holes, delete dangling, make traversable, keep largest piece, delete poor
boundary, collapse thin, valence fixes, flips and smoothers, on the whole mesh, a selected area or a patch, carrying
node attributes along. "Remesh the drawn area" in Mesh operations SHALL use the same code as the Patch tool's Remesh.

#### Scenario: Patch
- **WHEN** an operator runs on a selected area
- **THEN** only that area changes and can be undone

#### Scenario: Same remesh in both places
- **WHEN** the same area is remeshed from Mesh operations and from the Patch tool with the same size setting
- **THEN** the two results are identical

### Requirement: Walkthrough with review estimate
The system SHALL visit problem areas worst first (N), improve (R), show each change before and after with how likely it needs review (from server change facts; boundary-string nodes count only when the boundary changes), and Fix the obvious ones: keep changes under a chosen level automatically and set the rest aside.

#### Scenario: ECGC batch
- **WHEN** Fix the obvious ones runs on the ECGC mesh at 'routine'
- **THEN** 69 changes kept, 7 set aside, flagged items 418 to 386

### Requirement: Ready-to-simulate gate
The system SHALL warn before saving a mesh with invalid elements.

#### Scenario: Invalid mesh
- **WHEN** Save is pressed with an inverted element
- **THEN** the viewer asks first

### Requirement: Patches in Edit by hand
Edit by hand SHALL offer a Patch tool. The user draws a polygon or box, chooses what to do, and previews the result:
- **Fill empty space**: mesh the part of the area that is inside the meshing region and holds no elements;
- **Remesh**: replace the elements whose centres are inside the area;
- **Both**: do both in one step.
The patch SHALL:
- join the existing mesh edge to edge, reusing its nodes on the patch's edge, and never leave a gap or an overlap;
- follow the meshing boundary where the drawn area reaches past it (when a domain is built);
- take element sizes from the size function when one is built and up to date, else from the neighbouring elements,
  or from a typed size in metres;
- keep constraint segments, weirs, depths, nodal attributes, and boundary strings away from the patch;
- be shown with its element qualities before it is accepted, and be accepted or discarded as one undoable step.
Patches are for small areas: an area that would remove or add more than 20,000 elements SHALL ask first, naming the
element count and Generate mesh, and then run if the user goes ahead. `oceanmeshstudio patch` (which needs
`--allow-large` above the limit) and `meshops.patch()` SHALL do the same.

#### Scenario: Fill a gap along a creek
- **WHEN** a polygon is drawn over an empty strip between the mesh and the meshing boundary in a tidal creek, and
  Fill empty space is previewed and accepted
- **THEN** the strip is meshed out to the meshing boundary, every new element shares its edges with the mesh or the
  boundary, the mesh has no inverted elements, and one Undo removes the patch

#### Scenario: Remesh poor elements
- **WHEN** a box is drawn over elements of quality 0.4 to 0.6 and Remesh is accepted with the size function
- **THEN** those elements are replaced, the smallest quality in the box rises, and the new element sizes are within
  25 % of the size function

#### Scenario: Large area
- **WHEN** a polygon covering 50,000 elements is remeshed
- **THEN** the viewer asks first, naming the element count and Generate mesh, fills nothing until the answer is Go
  ahead, and then makes the patch as one undo step

#### Scenario: Constraints kept
- **WHEN** a patch is drawn across a constraint segment
- **THEN** every constraint segment is still a mesh edge after the patch
