## ADDED Requirements

### Requirement: System packages
The system SHALL run from a copy of its source with only the Python, numpy and scipy packages of Debian 12 or newer and Ubuntu 24.04 or newer, without pip and without a build step.

#### Scenario: Ubuntu 24.04 without pip
- **WHEN** python3-numpy and python3-scipy are installed with apt and `python3 -m oceanmeshstudio` is run in a copy of the repository
- **THEN** the viewer opens

#### Scenario: Large mesh with scipy before 1.12
- **WHEN** the direct smoother runs on more unknowns than its direct solve allows (300,000), with scipy 1.10 or 1.11
- **THEN** it solves to the same tolerance as with newer versions
