## MODIFIED Requirements

### Requirement: Check for meshing
The system SHALL check a layer (whole or the view) at a given h0 for:
- lines crossing themselves or each other;
- repeated parts;
- nearly closed rings;
- gaps between line ends within h0;
- spikes (turn under 5 degrees);
- repeated points;
- too few points;
- polygons smaller than (4 h0)^2;
- polygons narrower than h0/2 on average.
It SHALL mark each on the map and list them as links. Distances SHALL be measured in one local frame from a shared
reference longitude (no shear with latitude), and gaps exactly. A repeated part is the same path, whichever end it
starts from (and, for a ring, whichever point it starts at), with the same closure; the same points in another order
are not a repeat. The first and last segments of a part are neighbours only on a ring.

#### Scenario: Problems found
- **WHEN** a layer with a bow-tie ring and two crossing lines is checked
- **THEN** both are reported as errors at the crossing points

#### Scenario: Open bow-tie
- **WHEN** the open line (-1,-1), (1,1), (-1,1), (1,-1) (in kilometres) is checked
- **THEN** a self-crossing is reported at its middle, and the fixed copy has none

#### Scenario: Gap at 40 degrees north
- **WHEN** two lines end 850 m apart north to south at 75 W, 40 N and gaps are checked at 1,000 m
- **THEN** the gap is reported as about 850 m
