## MODIFIED Requirements

### Requirement: Project files
The system SHALL save and reopen the whole session (layers, nests, sizes, mesh) as a .om2c project file. A layer
removed before saving SHALL leave no path, id or reference in the file. A line layer with edits not yet saved to a
file SHALL be embedded in the project (its lines and attributes) and reopen as edited, still able to be saved next to
or over its original file.

#### Scenario: Reopen
- **WHEN** a saved project is opened
- **THEN** layers, nests and settings return as they were

#### Scenario: Unsaved shoreline edits
- **WHEN** a section of a shoreline is deleted, the project saved without saving the layer, and the project reopened
- **THEN** the shoreline shows the deletion and is marked "edited, not saved to a file"
