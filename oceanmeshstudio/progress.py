"""How far a long action has got: stage, share done, time elapsed and an estimate of the time left.

The viewer starts a record when an action begins (start) and ends it when the action returns (finish); long loops
in the library report what they are doing (stage, note) and count their steps (advance, set_done).  A loop inside
another (reading the blocks of a large grid while a size function is built) reports a detail (detail,
detail_advance), which is shown under the stage without resetting it; with no stage, the detail is shown as the
stage.  snapshot() can be read from any thread at any time, so the page can ask while the action holds the
server's state.  With no action started, every call still works and costs almost nothing, so the library never
needs to know who is watching.

Author: Keith Roberts.
"""
from __future__ import annotations

import threading
import time

_lock = threading.Lock()
_s = {"active": False, "label": "", "t0": 0.0, "token": 0,
      "stage": "", "done": 0, "total": None, "ts": 0.0,
      "detail": "", "ddone": 0, "dtotal": None, "dts": 0.0, "first": "", "past": []}

PAST = 12                      # stages an action remembers

ETA_AFTER_S = 3.0              # an estimate of the time left is given only after this long in the stage ...
ETA_AFTER_SHARE = 0.02         # ... and after this share of it


def start(label=""):
    """A new action begins (the viewer calls this for every action that is not answered at once).  Returns a
    token for finish(), so that an action ending late cannot end the record of a newer one."""
    now = time.monotonic()
    with _lock:
        _s["token"] += 1
        _s.update(active=True, label=str(label), t0=now, stage="", done=0, total=None, ts=now,
                  detail="", ddone=0, dtotal=None, dts=now, first="", past=[])
        return _s["token"]


def stage(text, total=None):
    """The action moves to a new stage of `total` steps (None: the share is not known)."""
    now = time.monotonic()
    with _lock:
        if not _s["active"]:
            _s["t0"] = now
        if _s["first"] and _s["first"] != str(text):
            _s["past"] = (_s["past"] + [(_s["first"], now - _s["ts"])])[-PAST:]
        _s.update(first=str(text), stage=str(text), done=0, total=(int(total) if total else None), ts=now,
                  detail="", ddone=0, dtotal=None, dts=now)


def note(text):
    """New words for the current stage, keeping its count."""
    with _lock:
        _s["stage"] = str(text)


def set_total(total):
    with _lock:
        _s["total"] = int(total) if total else None


def advance(n=1):
    with _lock:
        _s["done"] += int(n)


def set_done(n):
    with _lock:
        _s["done"] = int(n)


def detail(text, total=None):
    """A loop inside the current stage (or the stage itself when there is none)."""
    now = time.monotonic()
    with _lock:
        if not _s["active"]:
            _s["t0"] = now
        _s.update(detail=str(text), ddone=0, dtotal=(int(total) if total else None), dts=now)


def detail_advance(n=1):
    with _lock:
        _s["ddone"] += int(n)


def detail_done():
    with _lock:
        _s.update(detail="", ddone=0, dtotal=None)


def finish(token=None):
    with _lock:
        if token is None or token == _s["token"]:
            _s.update(active=False, stage="", done=0, total=None, detail="", ddone=0, dtotal=None, first="", past=[])


def active():
    return _s["active"]


def _eta(done, total, since):
    if not total:
        return None, None
    frac = min(1.0, done / total)
    if 0 < frac < 1 and since >= ETA_AFTER_S and frac >= ETA_AFTER_SHARE:
        return frac, since * (1 - frac) / frac
    return frac, None


def snapshot():
    """{token, active, label, stage, done, total, fraction (None if unknown), detail, detail_done, detail_total,
    detail_fraction, past (the stages before this one: name, seconds), elapsed_s, eta_s (None if unknown)}.  With no stage, the detail is reported as the stage."""
    now = time.monotonic()
    with _lock:
        s = dict(_s)
    st, done, total, ts = s["stage"], s["done"], s["total"], s["ts"]
    det, dd, dt, dts = s["detail"], s["ddone"], s["dtotal"], s["dts"]
    if not st and det:
        st, done, total, ts, det, dd, dt = det, dd, dt, dts, "", 0, None
    frac, eta = _eta(done, total, now - ts)
    dfrac, deta = _eta(dd, dt, now - dts)
    if eta is None and total is None and deta is not None:
        eta = deta                    # a stage of unknown length with one long read in it: that read's estimate
    return {"token": s["token"], "active": s["active"], "label": s["label"], "stage": st, "done": done,
            "total": total, "fraction": frac, "detail": det, "detail_done": dd, "detail_total": dt,
            "detail_fraction": dfrac, "past": [{"name": n, "seconds": t} for n, t in s["past"]], "elapsed_s": (now - s["t0"]) if s["active"] else 0.0, "eta_s": eta}


def clock(seconds):
    """'0:07', '4:10', '1:02:03'."""
    s = int(round(max(0.0, seconds)))
    h, r = divmod(s, 3600)
    m, s = divmod(r, 60)
    return f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"
