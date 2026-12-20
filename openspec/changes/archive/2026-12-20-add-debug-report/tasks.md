## Part A: session log and debug report
- [x] `debuglog.py`: events in memory and in the session log file; errors with tracebacks; settings summarised
- [x] Server: every non-quick action and every error recorded (requests, generation thread); page events route;
      report route; `State.debug_summary`
- [x] Viewer: page errors, unhandled rejections, console errors and error messages recorded; *Save a debug
      report…* on error messages, in File and in Messages, with a note
- [x] Command line: `oceanmeshstudio report`; failing commands recorded and pointed to it
- [x] Tests (library, `State`, HTTP handler, command line, browser check `debug_report.js`); guide text
