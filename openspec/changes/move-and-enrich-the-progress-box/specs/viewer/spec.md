## RENAMED Requirements
- FROM: `### Requirement: Status strip`
- TO: `### Requirement: Progress box`

## MODIFIED Requirements

### Requirement: Progress box
While a long action runs, the system SHALL show one box with the action, its stage, its progress, the time left and Stop, and in short in any open dialog. For a generation it SHALL list the steps with the time each took or is expected to take, divide the bar by
them, and show the quality after every iteration with the value at which it stops. The share done SHALL never go back. The box SHALL stay in view when a panel is scrolled or the stage is switched, and end with the result: done, stopped or failed.
The user SHALL be able to dock it above the side panel (at first) or below the map, or let it float anywhere, by dragging it or from a menu usable by keyboard. Docked it SHALL cover neither the panel nor the map. Its place and whether its details show SHALL be
remembered in the browser, and a floating box SHALL stay within the window.

#### Scenario: Scrolling and switching
- **WHEN** a mesh is being generated and the user switches to Improve mesh and scrolls down
- **THEN** the box is still visible with the current iteration

#### Scenario: Docked below the map
- **WHEN** the box is dragged to the place below the map and let go
- **THEN** the map ends above it and every place on the map stays where it was on the screen

#### Scenario: Dragging given up
- **WHEN** Esc is pressed while the box is dragged
- **THEN** it goes back to where it was, and the run goes on
