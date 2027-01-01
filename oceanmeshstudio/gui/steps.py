"""The steps of a generation for the progress panel: which are done and how long they took, which runs, and about how much is left.

A plan is made when the run begins, from what the steps took on this computer before (speed.py).  A step that ends early or late changes what is left, and the share done never goes back.

Author: Keith Roberts.
"""
from __future__ import annotations

import time

FEW = {"front": 16, "random": 60}                      # iterations a run usually needs, from rows and from random points; the setting is only the most


class Plan:
    """steps: (key, name, expected seconds) in order.  begin(key) ends the step that runs; part(x) is the share of the running one, where it is known."""

    def __init__(self, steps):
        self.rows = [{"key": k, "name": n, "expect": max(float(s), 0.05), "t0": None, "t1": None} for k, n, s in steps]
        self.now, self.known, self.most = None, None, 0.0

    def begin(self, key):
        r = next((r for r in self.rows if r["key"] == key), None)
        if r is None or r is self.now:
            return
        self.end()
        r["t0"], r["t1"], self.now, self.known = time.time(), None, r, None

    def part(self, x):
        self.known = min(1.0, max(0.0, float(x)))

    def longer(self, seconds):
        """The running step takes longer than was expected of it."""
        if self.now is not None:
            self.now["expect"] = max(self.now["expect"], float(seconds))

    def end(self):
        if self.now is not None:
            self.now["t1"] = time.time()
        self.now = None

    def view(self):
        """{"steps": [{key, name, state: done, now, next or skipped, seconds, weight, part}], "share", "left" (seconds, None when over)}."""
        out, done, all_, left, now = [], 0.0, 0.0, 0.0, self.now
        known = self.known
        last = max((i for i, r in enumerate(self.rows) if r["t0"] is not None), default=-1)
        for i, r in enumerate(self.rows):
            row = {"key": r["key"], "name": r["name"], "weight": r["expect"], "seconds": None, "part": 0.0}
            if r is now and r["t0"] is not None:
                took = time.time() - r["t0"]
                p = min(0.97, known if known is not None else 0.95 * took / max(took, r["expect"]))
                whole = took / p if p > 0.15 else max(r["expect"], took)
                row.update(state="now", seconds=took, part=p)
                done, left = done + p * r["expect"], left + max(0.0, whole - took)
            elif r["t0"] is not None:
                row.update(state="done", seconds=(r["t1"] or time.time()) - r["t0"], part=1.0)
                done += r["expect"]
            elif i < last:
                row.update(state="skipped", part=1.0)
                done += r["expect"]
            else:
                row["state"] = "next"
                left += r["expect"]
            all_ += r["expect"]
            out.append(row)
        self.most = max(self.most, done / max(all_, 1e-9))
        return {"steps": out, "share": self.most, "left": left if now is not None else None}
