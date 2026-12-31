## ADDED Requirements

### Requirement: Stopping the viewer from the page
The File menu SHALL have Quit, which stops the viewer after asking about unsaved work. In the Windows app the viewer SHALL also stop by itself 10 minutes after its last page is closed, but not while work is going on.

#### Scenario: Quit
- **WHEN** Quit is chosen and nothing is unsaved
- **THEN** the viewer stops and the page says that it can be closed

#### Scenario: Page closed during a long build
- **WHEN** the last page is closed while a mesh is being made in the Windows app
- **THEN** the viewer goes on until the mesh is made, and stops 10 minutes later if no page has been opened
