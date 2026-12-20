## ADDED Requirements

### Requirement: Removing a layer
The cross on a layer row SHALL remove the layer and every reference to it:
- in the nests (outline, shorelines, elevation models, constraint ticks), on the page and on the server;
- in the elevation model stack and its order;
- in vector checks, edit sessions, colourings and per-layer settings.
A nest whose outline layer is removed SHALL be removed with it. When the layer is used by a nest, the elevation model
stack, a constraint set or a nest merge plan, or has unsaved edits, the system SHALL first ask, naming those uses.
Build steps that used the layer SHALL be marked out of date. Mesh history SHALL keep only the layer's name, marked
"(removed)". After removal, the layer SHALL not come back through a page reload, a saved and reopened project or the
debug report's summary. Generated layers made from it are kept as layers of their own. A fast copy in the cache folder
is kept for when the file is added again.

#### Scenario: Shoreline used by a nest
- **WHEN** a shoreline used by nest 1, whose domain is built, is removed with the cross and the question is answered
  Remove
- **THEN** nest 1 no longer lists it, step 2 shows a red cross, and after a page reload neither the layer nor its id
  appears anywhere in the page's state

#### Scenario: Saved project
- **WHEN** an elevation model is removed and the project is then saved and reopened
- **THEN** the project file holds no path or id of the elevation model, and no nest or stack refers to it

#### Scenario: Unused layer
- **WHEN** a layer that nothing uses is removed
- **THEN** it is removed at once, without a question

## MODIFIED Requirements

### Requirement: Build step status
The system SHALL mark each Build step:
- with its number before it has been run;
- with a green check when it is done and up to date;
- with a red cross when something it depends on changed after it was run, so it must be run again.
These changes mark steps:
- a change to nests or inputs marks the domain, size function and constraints steps; removing an input layer that a
  step used, and editing or saving the points of a shoreline that a nest uses, count as changes to inputs;
- a change to sizes marks the size function and constraints steps;
- a change to constraint layers or constraint settings, or an edit to a constraint layer's points, marks the
  constraints step;
- deleting every constraint set returns the constraints step to its number;
- the generate step is marked when the inputs, nest settings or chosen constraint sets differ from those recorded
  with the generated mesh.

#### Scenario: Earlier change invalidates later steps
- **WHEN** the domain, size function and constraints have been built and a nest's h0 is changed
- **THEN** steps 2, 3 and 4 show red crosses, and after the domain is rebuilt step 2 shows a green check while steps
  3 and 4 keep their crosses

#### Scenario: Shoreline edited after the domain
- **WHEN** the domain is built and a section of a shoreline that nest 1 uses is deleted
- **THEN** steps 2, 3 and 4 show red crosses
