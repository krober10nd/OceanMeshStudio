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
The system SHALL provide untangle, fill holes, delete dangling, make traversable, keep largest piece, delete poor boundary, collapse thin, valence fixes, flips and smoothers, on the whole mesh, a selected area or a patch, carrying node attributes along.

#### Scenario: Patch
- **WHEN** an operator runs on a selected area
- **THEN** only that area changes and can be undone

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
