## ADDED Requirements

### Requirement: Water too narrow for an element
The user SHALL be able to leave out water narrower than a number of times h0, per nest, off by default. The shoreline SHALL stay exact elsewhere.

#### Scenario: A narrow inlet
- **WHEN** a nest with h0 = 1 km is set to leave out water narrower than 1 times h0
- **THEN** a 300 m wide inlet is not in the domain, the coast beside it is unchanged, and the domain's notes say how much was left out

## REMOVED Requirements

### Requirement: Estimate before meshing
Replaced by *Estimate of the number of nodes* (it could come out three times too low where largest sizes were set).
