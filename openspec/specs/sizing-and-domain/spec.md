# Sizing functions and domain Specification

## Purpose
Nests, the meshing domain, OceanMesh2D size functions and estimates (domain.py, edgefx.py, grid.py).

## Requirements

### Requirement: Multiscale nests
The system SHALL build a domain from nests (outline, shorelines, elevation models or an elevation model stack, h0,
sizing options; boxes that rotate with a tilt dial, polygon edges bowed into arcs), with sizes
joined smoothly (see Smooth sizes across nests). A nest's elevation models SHALL be applied in order with later ones taking precedence where they have
data, coarsest to finest by default. Each nest SHALL use only the shoreline layers assigned to it: inside a nest, its
outline and its own shorelines alone decide what is meshed (as each nest's geodata in OceanMesh2D), so the meshing
boundary there follows them. Shoreline smoothing SHALL say that 0 or 1 turns it off, and SHALL be off (0) by default
for every nest, the outer nest included, because smoothing moves the meshing boundary off the shoreline. A project
SHALL keep the smoothing value it was saved with.

#### Scenario: ECGC
- **WHEN** File > Example region: ECGC is built with GSHHS and SRTM15+
- **THEN** the outer nest (1 km) and the New York inset (30 m) build in about 30 s on 2 cores, reading the files included
  (measured with ETOPO2 in place of SRTM15+)

#### Scenario: Fine model in a nest
- **WHEN** a nest uses SRTM15+ and a finer regional model loaded after it
- **THEN** the nest's size function and shoreline-from-elevation use the regional values where it has data

#### Scenario: Nest's own shoreline
- **WHEN** the outer nest uses a coarse shoreline and an inner nest a detailed one that differs from it
- **THEN** inside the inner nest the meshing boundary follows only the detailed shoreline, and the coarse shoreline is not drawn there

#### Scenario: Default assignment
- **WHEN** a shoreline layer lying inside nest 2's outline is added to a two-nest design
- **THEN** it is used by nest 2 only, and the nest card shows it ticked

#### Scenario: No smoothing by default
- **WHEN** a first nest is made and its domain built
- **THEN** its shoreline smoothing reads 0, and the meshing boundary passes through the resampled shoreline points
  without a moving average

#### Scenario: Older project
- **WHEN** a project saved with smoothing 5 on its outer nest is opened
- **THEN** the outer nest's smoothing still reads 5

### Requirement: Size functions
The system SHALL compute OceanMesh2D size functions in the "Mesh size" step:
- from the shoreline, one of distance or feature size (or neither), as a single choice;
- wavelength, slope, channels, maximum size, attractors, Courant limit and gradation.
They are shown as banded colours with GeoTIFF export. A project saved with both distance and feature size on SHALL
open with feature size chosen, and the viewer says so.

#### Scenario: Estimate after building
- **WHEN** the ECGC size function is built
- **THEN** it reports the nodes a mesh will have (85,115 with version 1.5's settings, where the mesh had 81,657)

#### Scenario: One shoreline function
- **WHEN** feature size is chosen for a nest that had distance 0.15
- **THEN** the distance setting is turned off and greyed out, and the size function contains no distance part

### Requirement: Size settings checked against each other
The Mesh size form SHALL show, for the nest being edited, its smallest size (h0) and the range of sizes its settings
allow. The form SHALL check the settings as they are typed and flag, beside the field concerned, each one that
conflicts with another or can never take effect, with the reason.
- **Errors**, which stop Build size function:
  - a maximum size (everywhere or in an elevation range) below h0;
  - a nearshore maximum below h0;
  - an upper size bound below the lower one;
  - an attractor maximum below its minimum.
- **Warnings**:
  - a nearshore maximum not below the maximum size;
  - overlapping elevation ranges with different values;
  - a lower size bound, smallest channel size or attractor minimum below h0 (raised to h0);
  - a Courant number limit that cannot keep h0 in deep water (the largest Courant number needs larger elements there),
    cannot keep the largest size in the deepest water, or needs elements below h0 in shallow water (the smallest
    Courant number);
  - an outer nest's maximum size below a finer nest's h0;
  - growth around a finer nest above the gradation of the nest around it.
Checks across nests SHALL run when the size function is built, and their results SHALL be listed with it.

#### Scenario: Maximum below h0
- **WHEN** a nest with h0 = 30 m is given a maximum size of 20 m
- **THEN** the field is flagged "below this nest's smallest size (h0 = 30 m)" and Build size function is disabled

#### Scenario: Range shown
- **WHEN** the New York inset of the ECGC example (h0 = 30 m) is chosen in the size form
- **THEN** the form reads "Smallest size in this nest (h0): 30 m" with the allowed range up to its maximum size

#### Scenario: Ineffective nearshore limit
- **WHEN** max_el_ns is set to 5,000 m in a nest whose maximum size is 2,000 m
- **THEN** a warning says the nearshore maximum can never take effect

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

### Requirement: Smooth sizes across nests
The joined size function SHALL change by no more than a growth rate times the distance between any two places, within nests
and across their edges: the largest of the nests' gradations and the growth set around the nests met on the way. It SHALL
have no step at a nest's edge, also where the outer nest is the finer one, and SHALL not be smaller than that needs. The
growth SHALL be set per finer nest, as a rate or as the distance within which the change is complete; by default it is the
gradation of the nest around it.

#### Scenario: Large step
- **WHEN** a 30 m nest lies in a 1 km nest with a gradation of 0.2
- **THEN** along any line across its edge the size changes by no more than 0.2 m per metre (within 10% as held on the
  grids), from the first element on

#### Scenario: Finer outside
- **WHEN** the outer nest's sizes at the edge are smaller than the inner nest's
- **THEN** sizes grow from the edge into the inner nest at its gradation

### Requirement: Transition between nests
The system SHALL show, before building the size function, how element size grows away from each finer nest: the region
where the nest changes the sizes around it, contours of size, and size against distance along a line across its edge, moved by a
click. The growth SHALL be adjustable with a slider, as a percentage, as a distance, and by dragging the edge of the region.
Growth above the gradation of the nest around SHALL be flagged, with the distance it would need.

#### Scenario: Preview
- **WHEN** the distance is changed from 2 km to 10 km
- **THEN** the region and the plot update within 2 s, the growth shown falls, and the size function is marked out of date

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

### Requirement: Domains anywhere
A domain SHALL be meshed where its outline was drawn, at any size up to 115 degrees from its middle, across 180 degrees and round a pole, with
sizes in true metres. Its boundary, its shading and its mesh SHALL agree with the outline on every map. Where nest 1 has no outline and
its shoreline goes round the globe, or its outline is wider than that, the build SHALL stop, say why, and offer the whole globe.

#### Scenario: Across 180 degrees
- **WHEN** an outline from 150 to 260 degrees east is drawn over a world shoreline split at 180, and meshed
- **THEN** the mesh covers the water in it on both sides of 180, its area on the sphere is within 2% of the drawn one, and it ends on the outline

#### Scenario: No outline
- **WHEN** a world shoreline is added and Build domain is pressed without an outline
- **THEN** nothing is built, and the message offers to make nest 1 the whole globe

### Requirement: Estimate of the number of nodes
*Estimate nodes* SHALL work with the sizes as set, on a coarser grid, and show the nodes, a likely range, the nodes of each nest and the count with every
h0 halved and doubled, without building anything. The guide SHALL say how to read and use it, and how close it is.

#### Scenario: Before building
- **WHEN** Estimate nodes is pressed for a design with nests and largest sizes set
- **THEN** in a few seconds the nodes, their likely range, the nodes of each nest and the counts with h0 halved and doubled are shown, and
  no build step is marked as done

### Requirement: Water too narrow for an element
The user SHALL be able to leave out water narrower than a number of times h0, per nest, off by default. The shoreline SHALL stay exact elsewhere.

#### Scenario: A narrow inlet
- **WHEN** a nest with h0 = 1 km is set to leave out water narrower than 1 times h0
- **THEN** a 300 m wide inlet is not in the domain, the coast beside it is unchanged, and the domain's notes say how much was left out
