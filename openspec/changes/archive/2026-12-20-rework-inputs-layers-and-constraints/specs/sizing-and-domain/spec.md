## MODIFIED Requirements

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

## ADDED Requirements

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
