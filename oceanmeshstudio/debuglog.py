"""A record of the session for finding out what went wrong: every action, with a short summary of its settings, how
long it took and how it ended; every error with its traceback; errors the page reports.  The record is kept in
memory (the last few thousand events) and written as it happens to a session log in the cache folder
(~/.cache/oceanmeshstudio/logs, or $OCEANMESHSTUDIO_CACHE/logs), so it survives a crash.  A debug report (report())
packs the log, the system, a summary of the session's state and the user's note into one zip file to send.

Nothing in the record is a data file or a mesh: settings, layer names, file paths, counts and messages only.

Author: Keith Roberts.
"""
from __future__ import annotations

import collections
import json
import os
import platform
import sys
import threading
import time
import traceback
import zipfile
from pathlib import Path

_lock = threading.Lock()
_events = collections.deque(maxlen=4000)
_file = None
_file_path = None
KEEP_SESSIONS = 20                  # session logs kept in the cache folder


def cache_dir():
    return Path(os.environ.get("OCEANMESHSTUDIO_CACHE") or Path.home() / ".cache" / "oceanmeshstudio")


def logs_dir():
    return cache_dir() / "logs"


def session_log():
    """The path of this session's log file (made on first use; older ones beyond KEEP_SESSIONS are removed)."""
    global _file, _file_path
    if _file_path is None:
        d = logs_dir()
        try:
            d.mkdir(parents=True, exist_ok=True)
            old = sorted(d.glob("session-*.log"))
            for p in old[:max(0, len(old) - KEEP_SESSIONS + 1)]:
                try:
                    p.unlink()
                except OSError:
                    pass
            _file_path = d / f"session-{time.strftime('%Y%m%d-%H%M%S')}-{os.getpid()}.log"
            _file = open(_file_path, "a", encoding="utf-8", buffering=1)
        except OSError:
            _file_path = Path("")
    return _file_path if _file_path and str(_file_path) else None


def summarise(value, depth=0):
    """A short form of request settings: numbers, short text and small lists as they are, long ones as counts."""
    if isinstance(value, dict):
        if depth > 3:
            return f"{{{len(value)} keys}}"
        return {str(k): summarise(v, depth + 1) for k, v in list(value.items())[:40]}
    if isinstance(value, (list, tuple)):
        if len(value) > 12 or (value and isinstance(value[0], (list, tuple)) and len(value) > 3):
            return f"[{len(value)} items]"
        return [summarise(v, depth + 1) for v in value]
    if isinstance(value, str):
        return value if len(value) <= 300 else value[:300] + f"... ({len(value)} characters)"
    if isinstance(value, (int, float, bool)) or value is None:
        return value
    return str(value)[:200]


def record(kind, **fields):
    """Add an event: kind 'action', 'error', 'page', 'note' ...; fields are kept short (see summarise)."""
    ev = {"t": time.strftime("%Y-%m-%d %H:%M:%S"), "kind": kind}
    ev.update({k: summarise(v) if k != "traceback" else str(v)[-20000:] for k, v in fields.items()})
    with _lock:
        _events.append(ev)
        if session_log() is not None and _file is not None:
            try:
                _file.write(json.dumps(ev, default=str) + "\n")
            except (OSError, ValueError):
                pass
    return ev


def error(where, exc=None, **fields):
    """An error with its traceback (the one being handled when exc is None)."""
    tb = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__)) if exc is not None else traceback.format_exc()
    return record("error", where=where, message=f"{type(exc).__name__}: {exc}" if exc is not None else tb.strip().splitlines()[-1],
                  traceback=tb, **fields)


def events(kind=None):
    with _lock:
        ev = list(_events)
    return [e for e in ev if kind is None or e["kind"] == kind]


def clear():
    with _lock:
        _events.clear()


def system_info():
    """Versions and the machine: what a fix usually depends on."""
    from . import __version__
    from .parallel import cores
    info = {"oceanmeshstudio": __version__, "python": sys.version.split()[0], "platform": platform.platform(),
            "machine": platform.machine(), "processors": os.cpu_count(), "cores_used": cores()}
    try:
        from .gui.server import build_info
        info["commit"] = build_info().get("commit")
    except Exception:
        pass
    for mod in ("numpy", "scipy", "pyproj", "rasterio", "imagecodecs"):
        try:
            m = __import__(mod)
            info[mod] = getattr(m, "__version__", "installed")
        except Exception:
            info[mod] = "not installed"
    try:
        from . import tiff
        info["block decoding workers"] = tiff.workers()
        info["LZW decoder"] = tiff.lzw_decoder_name()
    except Exception:
        pass
    return info


def report(path=None, state=None, note="", client=None):
    """Write a debug report: a zip with report.txt (what happened, the system, the session's state), events.jsonl
    (every recorded event), the session log and the page's own record.  Returns the path."""
    if path is None:
        d = cache_dir() / "reports"
        d.mkdir(parents=True, exist_ok=True)
        path = d / f"oceanmeshstudio-report-{time.strftime('%Y%m%d-%H%M%S')}.zip"
    path = Path(path)
    if path.suffix.lower() != ".zip":
        path = path.with_suffix(".zip")
    path.parent.mkdir(parents=True, exist_ok=True)
    ev = events()
    errs = [e for e in ev if e["kind"] in ("error", "page")]
    st = {}
    if state is not None:
        try:
            st = state.debug_summary()
        except Exception as exc:                       # the report is still made
            st = {"summary failed": f"{type(exc).__name__}: {exc}"}
    lines = ["OceanMeshStudio debug report", "=" * 28, f"made {time.strftime('%Y-%m-%d %H:%M:%S')}", ""]
    if note:
        lines += ["What the user was doing:", str(note).strip(), ""]
    lines += ["System:"] + [f"  {k}: {v}" for k, v in system_info().items()] + [""]
    lines += [f"Errors this session: {len(errs)}"]
    for e in errs[-10:]:
        lines += [f"  {e['t']}  {e.get('where', e['kind'])}: {e.get('message', '')}"]
    last = [e for e in ev if e["kind"] == "action"][-15:]
    lines += ["", "Last actions:"] + [f"  {e['t']}  {e.get('path')}  {e.get('result', '')}  {e.get('seconds', '')} s  {e.get('message', '')}"[:300]
                                      for e in last]
    if errs:
        e = errs[-1]
        lines += ["", "The last error in full:", e.get("traceback") or json.dumps(e, indent=1, default=str)]
    lines += ["", "State of the session:", json.dumps(st, indent=1, default=str)]
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("report.txt", "\n".join(str(x) for x in lines))
        z.writestr("events.jsonl", "\n".join(json.dumps(e, default=str) for e in ev))
        if client:
            z.writestr("page.json", json.dumps(client, indent=1, default=str))
        log = session_log()
        if log is not None and log.exists():
            z.write(log, "session.log")
    record("note", message=f"debug report written to {path}")
    return path


def report_from_logs(path=None, sessions=3, note=""):
    """A debug report from the session logs alone (the viewer is not running, or would not start): the latest
    `sessions` logs and the system.  Returns the path, or None when there are no logs."""
    logs = sorted(logs_dir().glob("session-*.log"))[-sessions:]
    if path is None:
        d = cache_dir() / "reports"
        d.mkdir(parents=True, exist_ok=True)
        path = d / f"oceanmeshstudio-report-{time.strftime('%Y%m%d-%H%M%S')}.zip"
    path = Path(path).with_suffix(".zip")
    path.parent.mkdir(parents=True, exist_ok=True)
    errs = []
    for p in logs:
        for ln in p.read_text(encoding="utf-8", errors="replace").splitlines():
            try:
                e = json.loads(ln)
            except ValueError:
                continue
            if e.get("kind") in ("error", "page"):
                errs.append((p.name, e))
    lines = ["OceanMeshStudio debug report (from the session logs)", "", f"made {time.strftime('%Y-%m-%d %H:%M:%S')}", ""]
    if note:
        lines += ["What the user was doing:", str(note).strip(), ""]
    lines += ["System:"] + [f"  {k}: {v}" for k, v in system_info().items()] + ["", f"Session logs: {len(logs)}",
                                                                                f"Errors in them: {len(errs)}"]
    for name, e in errs[-10:]:
        lines += [f"  {name}  {e['t']}  {e.get('where', e['kind'])}: {e.get('message', '')}"]
    if errs:
        lines += ["", "The last error in full:", errs[-1][1].get("traceback") or json.dumps(errs[-1][1], indent=1)]
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("report.txt", "\n".join(lines))
        for p in logs:
            z.write(p, p.name)
    return path
