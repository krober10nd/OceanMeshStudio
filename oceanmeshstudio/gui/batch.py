"""Many problem areas at once: "Fix the obvious ones".

A round takes the worst problem areas that do not touch (up to GROUP of them), improves each on a small mesh of its surroundings,
as "Improve here" does, and judges each change as the review card does.  The areas go to helper programs (crew.py), one for each
processor core.  Changes that likely need no review are put into the mesh together, as one undo step; the others are left out and
listed.  Rounds follow until every area has been tried.  Which areas a round takes does not depend on the number of cores, so
neither does the result.

Author: Keith Roberts.
"""
from __future__ import annotations

import types

import numpy as np

from .. import crew
from .. import progress as PROGRESS
from .. import workarea as A
from ..changes import edges_gone
from ..mesh import BoundaryString, Mesh
from ..patch import _gather

GROUP = 48                                   # areas in a round
RINGS = 5                                    # node rings round what is improved, as for one area (localedit._locally)


def stats(p):
    """What the review compares, from State.patch: number of elements, worst and mean quality, smallest angle, flagged ones."""
    q = p["q"]
    return {"n": len(q), "worst": min(q, default=None), "mean": sum(q) / len(q) if q else None,
            "angle": min(p.get("min_angle", []), default=None), "flagged": sum(p["flag"])}


def review_need(a, b, facts, kind="improve"):
    """How likely a change needs a person to look at it (0 to 1), with the reasons: the same rules as reviewNeed in the page.
    a, b: stats before and after; facts: State._change_facts."""
    R, s = [], 0.04
    ring = 0 if facts["on_boundary"] else facts["min_ring"]
    if kind == "delete":
        s += 0.5; R.append((1, "deletes elements"))
    if facts["bnd_changed"]:
        s += 0.45; R.append((1, "changes the mesh boundary (moves or replaces boundary edges)"))
    elif ring == 0:
        s += 0.18; R.append((1, "touches the boundary (its edges are unchanged)"))
    elif ring == 1:
        s += 0.06; R.append((1, "one node ring from the boundary"))
    else:
        R.append((0, "in the interior" if ring >= 9 else f"in the interior ({ring} rings from the boundary)"))
    if facts["fix_touched"]:
        s += 0.15; R.append((1, "involves fixed, constraint or weir nodes, or boundary strings it changes"))
    if facts["area_change"] > 1e-3:
        s += 0.30; R.append((1, f"the area covered changes by {100 * facts['area_change']:.{2 if facts['area_change'] < 0.01 else 1}f}%"))
    worse, less = [], lambda k, d: a[k] is not None and b[k] is not None and b[k] < a[k] - d
    if b["flagged"] > a["flagged"]:
        s += 0.35; worse.append(f"{b['flagged'] - a['flagged']} more flagged")
    if less("worst", 0.01):
        s += 0.25; worse.append("lower worst quality")
    if less("angle", 0.5):
        s += 0.15; worse.append("smaller smallest angle")
    if less("mean", 0.005):
        s += 0.10; worse.append("lower mean quality")
    if worse:
        R.append((1, ", ".join(worse)))
    else:
        s -= 0.02; R.append((0, "every measure as good or better"))
    if facts["added"] > 400:
        s += 0.08; R.append((1, f"a large change ({facts['added']:,} elements)"))
    p = max(0.01, min(0.99, s))
    return {"p": p, "level": "low" if p <= 0.12 else "medium" if p <= 0.3 else "high", "reasons": R}


def attempt(task):
    """Improve one area (in a helper, or here).  Returns the area's new mesh with how likely it needs review; `now` is None when
    nothing was gained, and `fits` False when the change reaches past the area."""
    from .server import State
    area, state = task["area"], object.__new__(State)
    state.__dict__.update(path=None, dem_order=None, layers={}, build={}, mesh=types.SimpleNamespace(**task["full"]), **task["state"])
    child = state._child(area)
    look = {"box": task["box"], "rings": task["rings"] + 1, "categories": task["required"]}
    before = stats(child.patch(look))
    r = child.run({**task["run"], "region": {"type": "elements", "index": task["index"]}, "rings": 0})
    if not r.get("changed"):
        return {"now": None}
    after = stats(child.patch(look))
    need = review_need(before, after, r["review"])
    now = child.mesh
    fits = area.lock(now) is None and not area.new_edge(now) and not state._loose_rim(area, now)
    return {"now": now, "fits": fits, "need": need, "stats": (before, after)}


def key(box):
    return ",".join(f"{v:.7f}" for v in box)


def together(mesh, areas, news, near):
    """Several areas that do not touch as one work area, and their new meshes as one mesh of it."""
    core = np.concatenate([a.elems[~a.mesh.frozen] for a in areas])
    whole = A.take(mesh, core, near)
    tag = {p: i for i, p in enumerate(whole.pieces)}
    at = np.r_[0, np.cumsum([m.n_nodes for m in news])]
    strings = []
    for a, m, o in zip(areas, news, at):
        for b in m.boundaries:
            strings.append(BoundaryString(b.kind, b.nodes + o, b.ibtype, b.extra, None if b.back is None else b.back + o, b.flow,
                                          tag=None if b.tag is None else tag[a.pieces[b.tag]]))
    join = lambda f: np.concatenate([f(m) for m in news])
    cs = [m.constraints + o for m, o in zip(news, at) if len(m.constraints)]
    m0 = news[0]
    now = Mesh(join(lambda m: m.xy), np.concatenate([m.tri + o for m, o in zip(news, at)]), {k: join(lambda m: m.node_attrs[k]) for k in m0.node_attrs},
               {k: join(lambda m: m.elem_attrs[k]) for k in m0.elem_attrs}, strings, join(lambda m: m.fixed), join(lambda m: m.frozen),
               mesh.geographic, mesh.projection, mesh.title, np.concatenate(cs) if cs else None)
    return whole, now


class Batch:
    """Mixed into server.State."""

    def _in_box(self, box):
        """The elements with their centre in a box of the map, through the drawing tiles."""
        x0, y0, x1, y1 = box
        out = [np.zeros(0, np.int64)]
        for c, b in enumerate(self.chunk_box):
            e = self.chunk_elems[c]
            if len(e) and not (b[0] > x1 or b[2] < x0 or b[1] > y1 or b[3] < y0):
                q = self._tri_merc(self.mesh.tri[e]).mean(axis=1)
                out.append(e[(q[:, 0] >= x0) & (q[:, 0] <= x1) & (q[:, 1] >= y0) & (q[:, 1] <= y1)])
        return np.sort(np.concatenate(out))

    def _apart_areas(self, boxes, rings):
        """Work areas for the boxes, in order, as long as they do not touch one taken before: [(number of the box, area, which of its
        elements to improve)], and the boxes that have to be done one by one."""
        m = self.mesh
        ptr, el = m.node_elems
        near = lambda nodes: np.unique(_gather(ptr, el, np.unique(np.asarray(nodes, np.int64).ravel())))

        def grown(E, k):
            for _ in range(k):
                E = near(m.tri[E])
            return E
        taken, got, alone, size = np.zeros(m.n_nodes, bool), [], [], 0
        for i, box in enumerate(boxes):
            if len(got) + len(alone) >= GROUP or size > A.MOST:
                break
            E = self._in_box(box)
            if not len(E):
                alone.append(i)
                continue
            if taken[m.tri[E]].any():
                continue
            E = grown(E, rings)
            wide = grown(E, RINGS)
            if len(wide) > A.MOST:
                alone.append(i)
                continue
            rim = m.tri[grown(wide, 3)]                              # its two locked rings and one more
            if taken[rim].any():
                continue
            area = A.take(m, wide, near)
            if area.turned is not None:
                alone.append(i)
                continue
            taken[area.nodes] = True
            size += len(area.elems)
            got.append((i, area, np.searchsorted(area.elems, E)))
        return got, alone, near

    def _one_area(self, box, run, look, keep):
        """An area by itself on the full mesh, as "Improve here": (what came of it, its review need, the page's tiles to redraw)."""
        before, old = stats(self.patch(look)), self.mesh
        r = self.run({**run, "region": {"type": "bbox", "coords": box}})
        if not r.get("changed"):
            return "none", None, []
        after = stats(self.patch(look))
        need = review_need(before, after, r["review"]) if r.get("review") else {"p": 0.99, "reasons": [(1, "a change of the whole mesh")]}
        if need["p"] <= keep:
            need["stats"], need["old"] = (before, after), old
            return "kept", need, r.get("dirty") or []
        u = self.undo_redo("undo")
        self.redo = []
        return "aside", need, u.get("dirty") or []

    def walk_batch(self, req):
        """One round of "Fix the obvious ones".  start: begin a run (else go on with it); keep: up to which likelihood of needing
        review a change is kept; skip: set the others aside and go on, instead of ending the run at the first; ops, max_rounds,
        strategy, rings: as for run; required, size_tol: as for issue_clusters; detail: also tell
        what was done to each area (`done_areas`: box, stats before and after, the edges that are gone, the issues there).  Call it until `done`."""
        with self.lock:
            if self.mesh is None:
                return {"ok": False, "message": "There is no mesh."}
            if req.get("start") or getattr(self, "_walk_tried", None) is None:
                self._walk_tried = set()
            tried, keep, rings = self._walk_tried, float(req.get("keep") or 0.12), max(2, int(req.get("rings") or 2))
            pick = {"required": req.get("required"), "size_tol": req.get("size_tol")}
            found = [c for c in self.issue_clusters(pick).get("clusters", []) if key(c["box"]) not in tried]
            boxes, self._walk_counts = [c["box"] for c in found], {key(c["box"]): c["counts"] for c in found}
            out = {"ok": True, "kept": 0, "none": 0, "aside": [], "changed": 0, "dirty": [], "changed_categories": [], "left": 0, "done": not boxes}
            if not boxes:
                return {**out, "message": "Every area has been tried."}
            run = {"mode": "climb", "ops": req.get("ops"), "max_rounds": int(req.get("max_rounds") or 4), "strategy": req.get("strategy") or "first",
                   "rings": rings}
            areas, alone, near = self._apart_areas(boxes, rings)
            keepers = ("utm", "f13_meta", "f13_default_set", "thresholds", "leaf", "view")
            base = {"rings": rings, "required": req.get("required"), "run": run, "state": {k: self.__dict__.get(k) for k in keepers},
                    "full": {"n_nodes": self.mesh.n_nodes, "n_elems": self.mesh.n_elems}}
            PROGRESS.stage(f"Improving {len(areas) + len(alone):,} of {len(boxes):,} problem areas", len(areas) + len(alone))
            res = crew.each("oceanmeshstudio.gui.batch:attempt", [{**base, "box": boxes[i], "area": a, "index": e} for i, a, e in areas],
                            PROGRESS.advance)
            return self._round_done(out, boxes, areas, alone, res, near, run, req, keep, rings)

    def _round_done(self, out, boxes, areas, alone, res, near, run, req, keep, rings):
        before, dirty, cats = self.report.counts(), set(), set()
        look = lambda box: {"box": box, "rings": rings + 1, "categories": req.get("required")}
        good, aside, first, told = [], [], None, [] if req.get("detail") else None
        tell = lambda i, st, gone: told.append({"box": boxes[i], "before": st[0], "after": st[1], "old": gone, "counts": self._walk_counts.get(key(boxes[i]), {})})

        def judged(i, need):
            nonlocal first
            aside.append((i, {"box": boxes[i], "p": need["p"], "why": "; ".join(w for bad, w in need["reasons"] if bad), "counts": self._walk_counts.get(key(boxes[i]), {})}))
            first = i if first is None else min(first, i)
        for (i, area, _), r in zip(areas, res):
            if r["now"] is None:
                out["none"] += 1
            elif not r["fits"]:
                alone.append(i)
                continue
            elif r["need"]["p"] <= keep:
                good.append((area, r["now"]))
                if told is not None:
                    tell(i, r["stats"], edges_gone(area.mesh, r["now"]))
            else:
                judged(i, r["need"])
            self._walk_tried.add(key(boxes[i]))
        if good:
            whole, now = together(self.mesh, *zip(*good), near)
            r = self._put(whole, now, {})
            dirty.update(r["dirty"]); cats.update(r["changed_categories"])
            out["kept"] += len(good)
        self.mesh._cache.pop("vtoe", None) if self._is_large() else None
        for i in sorted(alone):
            self._walk_tried.add(key(boxes[i]))
            what, need, d = self._one_area(boxes[i], run, look(boxes[i]), keep)
            dirty.update(d)
            if what == "aside":
                judged(i, need)
            else:
                out[what] += 1
                if what == "kept" and told is not None and "stats" in need:
                    tell(i, need["stats"], edges_gone(need["old"], self.mesh))
        after = self.report.counts()
        skip = bool(req.get("skip"))
        if told is not None:
            out["done_areas"] = told
        out["aside"] = [a for _, a in sorted(aside, key=lambda q: q[0])]
        diff = {k: [before.get(k, 0), after.get(k, 0)] for k in set(before) | set(after) if before.get(k, 0) != after.get(k, 0)}
        msg = (f"Fix the obvious ones: {out['kept']:,} kept, {out['none']:,} with nothing to gain, {len(aside):,} "
               + ("set aside" if skip else "to review"))
        self.log.append(msg)
        return {**out, "changed": out["kept"], "dirty": sorted(dirty), "changed_categories": sorted(cats | set(diff)), "issue_changes": diff,
                "left": len(boxes) - len(areas) - len([i for i in alone if i not in {j for j, *_ in areas}]), "message": msg,
                "review": None if skip or first is None else boxes[first], "done": first is not None and not skip}
