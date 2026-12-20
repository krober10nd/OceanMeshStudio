## MODIFIED Requirements

### Requirement: Multiscale nests
The system SHALL build a domain from nests (outline, shorelines, elevation models or an elevation model stack, h0, sizing options; boxes that rotate with a tilt dial, polygon edges bowed into arcs), with gradation or blend-width transitions. A nest's elevation models SHALL be applied in order with later ones taking precedence where they have data, coarsest to finest by default.

#### Scenario: ECGC
- **WHEN** File > Example region: ECGC is built with GSHHS and SRTM15+
- **THEN** the outer nest (1 km) and the New York inset (30 m) build in about 9 s

#### Scenario: Fine model in a nest
- **WHEN** a nest uses SRTM15+ and a finer regional model loaded after it
- **THEN** the nest's size function and shoreline-from-elevation use the regional values where it has data
