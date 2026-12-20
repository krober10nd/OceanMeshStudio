# Sizing functions and domain Specification

## Purpose
Nests, the meshing domain, OceanMesh2D size functions and estimates (domain.py, edgefx.py, grid.py).

## Requirements

### Requirement: Multiscale nests
The system SHALL build a domain from nests (outline, shorelines, elevation models or an elevation model stack, h0,
sizing options; boxes that rotate with a tilt dial, polygon edges bowed into arcs), with gradation or blend-width
transitions. A nest's elevation models SHALL be applied in order with later ones taking precedence where they have
data, coarsest to finest by default. Each nest SHALL use only the shoreline layers assigned to it: inside a nest, its
outline and its own shorelines alone decide what is meshed (as each nest's geodata in OceanMesh2D), so the meshing
boundary there follows them. Shoreline smoothing SHALL say that 0 or 1 turns it off, and SHALL be off (0) by default
for every nest, the outer nest included, because smoothing moves the meshing boundary off the shoreline. A project
SHALL keep the smoothing value it was saved with.

#### Scenario: ECGC
- **WHEN** File > Example region: ECGC is built with GSHHS and SRTM15+
- **THEN** the outer nest (1 km) and the New York inset (30 m) build in about 9 s (to be measured again with the
  new default)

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
- **THEN** it reports about 85,115 nodes

#### Scenario: One shoreline function
- **WHEN** feature size is chosen for a nest that had distance 0.15
- **THEN** the distance setting is turned off and greyed out, and the size function contains no distance part

### Requirement: Estimate before meshing
The system SHALL estimate the node count from nest settings in seconds by building at h0 x f, 2f and 4f (grids near 2 million cells) and extrapolating along a log-log quadratic, per nest, with what halving or doubling h0 gives.

#### Scenario: ECGC quick estimate
- **WHEN** Estimate nodes is pressed for ECGC
- **THEN** about 87,353 nodes in about 4 s (the mesh has 81,657)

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
  - a gradation that cannot step from a finer nest's h0 to this nest's sizes within the blend width.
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
