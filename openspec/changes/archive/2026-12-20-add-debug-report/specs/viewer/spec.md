## ADDED Requirements

### Requirement: Debug report
The system SHALL record, as they happen, every action that changes something (its settings in short, its duration
and how it ended), every error with its traceback (in the server, in mesh generation and on the command line), and
the page's own errors and failed actions, in memory and in a session log in the cache folder that survives a crash
(the last 20 sessions are kept). Every error message SHALL offer **Save a debug report…** (also under File and in
Messages), which asks what the user was doing and writes one zip holding that note, the system (versions,
processors, optional packages), the errors and last actions, the last error in full, a summary of the session (mesh
counts, layers with their names and files, nests, constraint sets, the running job) and the session log. The report
SHALL hold no data files and no mesh. `oceanmeshstudio report` SHALL write the same from the recent session logs
when the viewer is not running.

#### Scenario: A failed action
- **WHEN** adding a layer fails and *Save a debug report…* is pressed on the error message with a note
- **THEN** the zip's report.txt holds the note and the failed action, and its page record holds the error message
  and any console errors

#### Scenario: A server error
- **WHEN** an action raises an exception in the server
- **THEN** the page receives an error answer, and the session log holds the action's settings and the traceback

#### Scenario: The viewer will not start
- **WHEN** `oceanmeshstudio gui` fails and `oceanmeshstudio report` is run
- **THEN** a zip with the recent session logs and the error is written to the cache folder's reports/
