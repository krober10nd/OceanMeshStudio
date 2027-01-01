## ADDED Requirements

### Requirement: Quit
The viewer SHALL end the whole program from its menu. It SHALL NOT end while work is unsaved or running unless the person says so.

#### Scenario: Unsaved work
- **WHEN** a person quits with an edited mesh or nests that are not in a project file
- **THEN** it says what is not saved and offers to save and quit, to quit without saving, or to go back

#### Scenario: Saving is given up or fails
- **WHEN** the file dialog is closed or the file cannot be written
- **THEN** the program goes on

#### Scenario: Work in progress
- **WHEN** a mesh is being made
- **THEN** it asks first, then stops it, and a file that is being written is finished

#### Scenario: The next start
- **WHEN** the program was ended this way
- **THEN** the next start offers nothing to restore

### Requirement: Two menus
*File* SHALL hold projects, meshes, exports and *Quit*; *Settings and help* SHALL hold settings, examples and help. Both SHALL be within reach in windows from 900 pixels wide.
