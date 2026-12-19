"""Stopping long actions part-way.

The viewer's Stop button sets a flag; long loops (building the domain and the size function, generation,
improvement, reading large grids, contours, bathymetry) call check() between steps, which raises Cancelled.
Results are only put in place when an action finishes, so a stopped action changes nothing.
"""
import threading


class Cancelled(BaseException):
    """Raised by check() once a stop has been asked for (a BaseException, so that broad error handlers
    inside operators do not swallow it)."""


_flag = threading.Event()


def request():
    """Ask the running action to stop (safe from any thread)."""
    _flag.set()


def clear():
    """Called when a new action starts."""
    _flag.clear()


def requested():
    return _flag.is_set()


def check():
    if _flag.is_set():
        raise Cancelled("stopped")
