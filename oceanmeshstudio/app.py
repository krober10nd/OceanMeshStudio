"""The viewer as an app, started from a menu instead of a terminal (the Windows app: packaging/windows).

    python -m oceanmeshstudio app [mesh.14 or project.om2c]

What differs from `gui`:
  One at a time: started again, the viewer that is running is shown (and opens the file, if one was given).
  It ends by itself ten minutes after its last page was closed, but not while something is being worked on, nor with unsaved work
  that could not be copied.  The copy is offered at the next start, as after any other end (recovery.py).
  What it says goes to a file, as there may be no window for it.

Author: Keith Roberts.
"""
from __future__ import annotations

import json
import os
import sys
import threading
import time
import urllib.request
from pathlib import Path
from urllib.parse import quote

from . import debuglog as DEBUG
from .recovery import _hold, _let_go

AFTER = 600.0                                 # seconds without a page until it ends
TICK = 5.0


def folder():
    return DEBUG.cache_dir() / "app"


def _say_to_file():
    """Without a console (pythonw) there is nowhere to print to."""
    if sys.stdout is None or sys.stderr is None:
        d = DEBUG.logs_dir()
        d.mkdir(parents=True, exist_ok=True)
        f = open(d / "app.log", "w", encoding="utf-8", buffering=1, errors="replace")
        sys.stdout, sys.stderr = sys.stdout or f, sys.stderr or f


def address(port, path=None):
    return f"http://127.0.0.1:{port}/" + (f"?open={quote(str(path), safe='')}" if path else "")


def running():
    """The port of the viewer that runs as an app, if it answers."""
    try:
        port = int(json.loads((folder() / "running.json").read_text(encoding="utf-8"))["port"])
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/app", timeout=5) as r:
            return port if json.loads(r.read()).get("app") else None
    except (OSError, ValueError, KeyError):
        return None


class Watch(threading.Thread):
    """Ends the viewer some time after its last page was closed.  The time is counted in steps, so that a computer that slept does not count as time without a page."""

    def __init__(self, state, end, after=AFTER, tick=TICK):
        super().__init__(daemon=True, name="app-watch")
        self.state, self.end, self.after, self.tick, self.alone = state, end, after, tick, 0.0

    def step(self, seconds):
        """Count so many seconds; True when it is time to end."""
        if self.state.pages > 0 or self.state.at_work():
            self.alone = 0.0
            return False
        self.alone += min(seconds, 2 * self.tick)
        if self.alone < self.after:
            return False
        if self.state.keep_copy():
            return True
        self.alone = 0.0                                          # unsaved work with no copy: stay, and try again later
        return False

    def run(self):
        last = time.monotonic()
        while not self.state.quitting:
            time.sleep(self.tick)
            now = time.monotonic()
            if self.step(now - last):
                DEBUG.record("note", message="viewer ended: no page was open any more")
                self.state.quitting = True
                self.end()
            last = now


def start(path=None, port=8765, show=None, wait=60.0):
    """Start the viewer, or show the one that runs.  show(address): how a page is opened (the browser).  Returns 0."""
    if show is None:
        import webbrowser
        show = webbrowser.open
    _say_to_file()
    path = Path(path).expanduser().resolve() if path else None
    if path is not None and not path.is_file():
        print(f"{path} is not there; starting without it", flush=True)
        path = None
    d = folder()
    d.mkdir(parents=True, exist_ok=True)
    end = time.monotonic() + wait
    while True:
        lock = _hold(d / "running.lock")
        if lock is not None:
            break                                                 # the only one
        p = running()
        if p is not None:
            show(address(p, path))
            return 0
        if time.monotonic() > end:                                # (it is starting, or ending, all this time)
            print("The viewer that is running does not answer.", file=sys.stderr, flush=True)
            return 1
        time.sleep(0.2)
    note = d / "running.json"
    try:
        note.unlink(missing_ok=True)
        if Path.cwd() != Path.home():                             # started from a menu: not in the program's own folder
            os.chdir(Path.home())
        from .gui.server import serve

        def ready(state, httpd, p):
            part = note.with_suffix(".part")
            part.write_text(json.dumps({"port": p, "pid": os.getpid()}), encoding="utf-8")
            os.replace(part, note)
            Watch(state, httpd.shutdown, float(os.environ.get("OCEANMESHSTUDIO_APP_AFTER") or AFTER)).start()
            threading.Timer(0.3, show, (address(p, path),)).start()
        serve(port=port, open_browser=False, ready=ready)
    finally:
        note.unlink(missing_ok=True)
        _let_go(lock)
    return 0
