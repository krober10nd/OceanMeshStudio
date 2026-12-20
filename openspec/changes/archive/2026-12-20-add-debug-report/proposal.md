# Change: A debug report when something goes wrong

Status: built 2026-12-20 on `dev-v1.5` (part of 1.5.0), at Keith's request.

## Why
When an action fails, the viewer shows a short message and the details are only in the terminal, if anywhere. To
improve the tool from real use, a failure needs to come back with what was being done, the settings, the error in
full and the system it happened on, in one file that is safe and easy to send.

## What changes
- A session log: every action that changes something (its settings summarised, its time, how it ended), every
  error with its traceback (server actions, mesh generation, the command line), and the page's own errors and
  failed actions, written as they happen to `~/.cache/oceanmeshstudio/logs/session-*.log` (last 20 sessions).
- **Save a debug report…** on every error message, under File and in Messages: asks what the user was doing and
  writes a zip with report.txt (the note, the system, errors and last actions, the last error in full, a summary
  of the mesh, layers, nests, constraint sets and job), events.jsonl, the page's record and the session log. No
  data files and no mesh.
- `oceanmeshstudio report`: the same from the recent session logs, for when the viewer will not start; a command
  that fails says so and points to it.

## Impact
- Specs: `viewer` (Debug report, added).
- Code: new `debuglog.py`; `gui/server.py` (recording in the request handlers and generation, `/api/debug/client`,
  `/api/debug/report`, `State.debug_summary`); `gui/index.html` (error capture, report button, dialog); `cli.py`
  (`report`, errors recorded).
- Tests: `tests/test_debug_report.py`, browser check `debug_report.js`; guide text.
