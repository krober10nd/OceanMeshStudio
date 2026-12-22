## ADDED Requirements

### Requirement: Bilinear by default
Putting elevation on mesh nodes SHALL use bilinear interpolation unless cell averaging is chosen, in the viewer, the
command line and Python. When the median element is more than 4 elevation cells wide, the panel SHALL say that bilinear
skips what lies between nodes and offer cell averaging. The method used SHALL be recorded in the mesh's history. A
project SHALL keep the method it was saved with.

#### Scenario: Default
- **WHEN** Interpolate bathymetry is opened in a new session, or `grid_data` is called with no method
- **THEN** the method is bilinear

#### Scenario: Coarse mesh on a fine model
- **WHEN** a mesh with 1 km elements is given a 30 m elevation model
- **THEN** the panel shows the note and the offer, and still uses bilinear unless it is changed
