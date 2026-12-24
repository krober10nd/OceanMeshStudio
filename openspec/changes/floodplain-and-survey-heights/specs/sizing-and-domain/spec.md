## ADDED Requirements

### Requirement: Floodplain
A nest SHALL mesh land up to an elevation only where water reaches it from the open water, both sides of a weir or a seed, cell by cell over water and ground below that elevation; or inside closed areas the user has. Low ground and lakes
not reached SHALL be left out and their area reported.

#### Scenario: A pit
- **WHEN** ground of 2 m lies in hills of 10 m and the floodplain goes up to 5 m
- **THEN** the pit is not meshed, unless a seed lies in it

#### Scenario: A drawn floodplain
- **WHEN** a closed area over land is chosen, with no elevation model
- **THEN** the mesh ends at its edge on land and holes in it stay out

### Requirement: Sizes over land
With a floodplain, distance and feature size SHALL be measured from the shoreline and not from the edge of the mesh on land. A largest size over land SHALL apply inside the shoreline's land and above 0 m, or from an elevation the user gives.

#### Scenario: At the contour
- **WHEN** the floodplain's edge lies 2 km from the shoreline and the largest size over land is 300 m
- **THEN** elements there are about 300 m
