"""Stopping long actions part-way.

The viewer's Stop button sets a flag; long loops (building the domain and the size function, generation,
improvement, reading large grids, contours, bathymetry) call check() between steps, which raises Cancelled.
Results are only put in place when an action finishes, so a stopped action changes nothing.  Work that puts them in place, or
writes a file, is marked `unbroken`: a stop asked for meanwhile is seen after it.
"""
import contextvars
import functools
import threading


class Cancelled(BaseException):
    """Raised by check() once a stop has been asked for (a BaseException, so that broad error handlers
    inside operators do not swallow it)."""


_flag = threading.Event()
_finish = threading.Event()
_whole = contextvars.ContextVar("oceanmeshstudio_unbroken", default=False)      # (goes along to the threads of parallel.py)


def request():
    """Ask the running action to stop (safe from any thread)."""
    _flag.set()


def request_finish():
    """Ask mesh generation to end after the iteration (or cleaning patch) in hand and keep what it has made."""
    _finish.set()


def finish_requested():
    return _finish.is_set()


def clear():
    """Called when a new action starts, and when one ends."""
    _flag.clear()
    _finish.clear()


def requested():
    return _flag.is_set()


def check():
    if _flag.is_set() and not _whole.get():
        raise Cancelled("stopped")


def unbroken(fn):
    """fn, never stopped part-way."""
    @functools.wraps(fn)
    def whole(*a, **kw):
        if _whole.get():
            return fn(*a, **kw)
        was = _whole.set(True)
        try:
            return fn(*a, **kw)
        finally:
            _whole.reset(was)
    return whole
