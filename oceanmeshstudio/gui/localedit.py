"""Edits of a large mesh that cost what the edit costs, not what the mesh costs.

On a mesh of more than `local_from` elements every edit (one node, one element, an operator or a hill climb on a selection,
each step of the walkthrough) is made on a small mesh of its surroundings (workarea.take) by the same code that edits a
small mesh.  Only the rows that differ are written into the full mesh, and the checks, colours, drawing tiles and node flags
are brought up to date from the elements round them.  Undo keeps those rows, not a copy of the mesh.  When an edit cannot be
kept inside its surroundings, a larger piece is tried once and then the whole mesh, so the result never depends on the size.
The one difference: deleting also removes elements left hanging by one edge near the deletion, not ones that hung elsewhere before.

Author: Keith Roberts.
"""
from __future__ import annotations

import threading
import time

import numpy as np

from .. import boundary as BC
from .. import channels as CH
from .. import meshops as MO
from .. import workarea as A
from ..issues import find_issues, replace_local
from ..mesh import WORK_ATTR

KEPT = ("valence", "bnodes", "used")                  # node flags carried along (mesh._cache)


class Turned:
    """The map transform for a piece of mesh across 180 degrees, whose longitudes run on past 180."""

    def __init__(self, view):
        self.view, self.geographic, self.georef, self.crs, self.utm = view, view.geographic, view.georef, view.crs, view.utm
        self.to_merc, self.lonlat = view.to_merc, view.lonlat

    def from_merc(self, m):
        ll = self.view.from_merc(m)
        ll[:, 0] += 360.0 * (ll[:, 0] < 0)
        return ll


class LocalEdits:
    """Mixed into server.State."""
    local_from = 150_000                              # elements; below this a whole-mesh pass takes no time
    undo_changes = 50                                 # edits kept for undo, besides `undo_depth` whole meshes

    def _is_large(self):
        """Whether edits are made on their surroundings only: a large mesh, or one across 180 degrees, where the surroundings
        can be laid out in longitudes that do not jump."""
        return self.mesh is not None and (self.mesh.n_elems > self.local_from or self.local_from != np.inf and self.mesh.crosses)

    # -- finding elements
    def _near(self, nodes):
        """Every element that has one of these nodes, through the drawing tiles (no index of the whole mesh)."""
        nodes = np.asarray(nodes, np.int64).ravel()
        nodes = nodes[nodes < self.mesh.n_nodes]
        if not len(nodes):
            return np.zeros(0, np.int64)
        mask = np.zeros(self.mesh.n_nodes, bool)
        mask[nodes] = True
        p = self.merc[nodes]
        lo, hi = p.min(axis=0), p.max(axis=0)
        out, tri = [], self.mesh.tri
        for c, b in enumerate(self.chunk_box):
            e = self.chunk_elems[c]
            if not len(e) or b[0] > hi[0] or b[2] < lo[0] or b[1] > hi[1] or b[3] < lo[1]:
                continue
            if len(p) < 200_000 and not ((p[:, 0] >= b[0]) & (p[:, 0] <= b[2]) & (p[:, 1] >= b[1]) & (p[:, 1] <= b[3])).any():
                continue
            t = tri[e]
            hit = mask[t[:, 0]] | mask[t[:, 1]] | mask[t[:, 2]]
            if hit.any():
                out.append(e[hit])
        return np.sort(np.concatenate(out)) if out else np.zeros(0, np.int64)

    def _hook(self):
        """Let the full mesh find elements through the tiles for as long as it is the one in view."""
        m = self.mesh
        if self._is_large():
            m._cache.pop("vtoe", None)
            m.near = lambda nodes: self._near(nodes) if self.mesh is m else m.ring_elements_all(nodes)

    # -- an edit
    def _locally(self, core, op, loose=(), rings=5):
        """op(child, area) on a small mesh round the elements `core`, where child is a State holding only that mesh; what
        it changed is put into the full mesh as one undo step.  Returns op's result, or None when it has to be done on the
        whole mesh."""
        core = np.asarray(core, np.int64)
        for grow in (rings, 4 * rings):
            wide = np.union1d(core, self.mesh.ring_elements(np.unique(self.mesh.tri[core]), grow)) if len(core) else core
            if not len(wide) or len(wide) > A.MOST:
                return None
            area = A.take(self.mesh, wide, self._near, loose)
            child = self._child(area)
            r = op(child, area)
            if not r.get("ok") or not r.get("changed"):
                return r
            now = child.mesh
            if area.lock(now) is None and not area.new_edge(now) and not self._loose_rim(area, now):
                return self._put(area, now, r)
        return None

    @staticmethod
    def _loose_rim(area, now):
        """Whether an element of the inner locked ring was left with fewer than two neighbours: the deletion of dangling
        elements has to go on beyond the area."""
        def hanging(m):
            inner = ~np.isin(m.node_attrs[WORK_ATTR], area.nodes[area.rim] + 1)[m.tri].any(axis=1) & m.frozen
            return int(((m.neighbors >= 0).sum(axis=1)[inner] <= 1).sum())
        return hanging(now) > hanging(area.mesh)

    def _child(self, area):
        c = object.__new__(type(self))
        c.__dict__.update({k: v for k, v in self.__dict__.items() if k in ("path", "utm", "f13_meta", "f13_default_set", "dem_order", "thresholds",
                                                                           "leaf", "layers", "build", "view")})
        c.lock = threading.RLock()
        c.local_from = np.inf
        c.undo, c.redo, c.undo_depth, c.version, c.log, c.fields = [], [], 1, 0, [], {}
        c.mesh, c.job = area.mesh, None
        if area.turned is not None:
            c.view = Turned(self.view)
        c.report = find_issues(c.mesh, c.thresholds)
        c.chunk_version = []
        c._full_prepare(first=True)
        c.node_name = lambda v: (int(c.mesh.node_attrs[WORK_ATTR][v]) or self.mesh.n_nodes + 1) if v < c.mesh.n_nodes else self.mesh.n_nodes + 1
        c.elem_name = lambda e: self.mesh.n_elems + 1
        return c

    def _put(self, area, now, r):
        before = self.report.counts()
        change = A.put_back(self.mesh, area, now, self._near)
        same, parts, _ = A.joined_as_before(area, now)
        groups = self._groups(area, now, change, parts) if same else None
        old_report = self.report
        back, dirty, E = self._write(change, groups=groups)
        self._remember((back, old_report))
        after = self.report.counts()
        r.update(dirty=dirty, changed_categories=self._touched_categories(before, E),
                 issue_changes={k: [before.get(k, 0), after.get(k, 0)] for k in set(before) | set(after) if before.get(k, 0) != after.get(k, 0)})
        r["_node_of"] = change.node_of
        self._last_E = E
        return r

    def _groups(self, area, now, change, parts):
        """The parts not joined to the main mesh, after an edit that left the area's edge joined as it was (None: not known)."""
        old = self.report.issues.get("disconnected")
        old = old.members if old is not None and old.members else []
        a, b = change.elem_moves
        o = np.argsort(a)
        held = np.unique(parts[now.frozen])
        out = []
        for g in old:
            here = np.isin(g, area.elems)
            rest = g[~here]
            if len(a) and len(rest):
                j = np.minimum(np.searchsorted(a[o], rest), len(a) - 1)
                rest = np.where(a[o][j] == rest, b[o][j], rest)
            if here.any():
                if not len(rest) and not area.mesh.frozen[np.searchsorted(area.elems, g[here])].any():
                    continue                                               # wholly inside: found again below
                f = np.flatnonzero(now.frozen)
                keys = A._keys(area.mesh.tri[np.searchsorted(area.elems, g[here])], area.mesh.n_nodes)
                w = now.node_attrs[WORK_ATTR][now.tri[f]] - 1
                mine = np.isin(A._keys(np.searchsorted(area.nodes, w), area.mesh.n_nodes), keys)
                rest = np.r_[rest, change.elem_of[np.isin(parts, np.unique(parts[f[mine]]))]]
            out.append(np.sort(rest))
        for k in np.setdiff1d(np.unique(parts), held):
            out.append(np.sort(change.elem_of[parts == k]))
        if any(2 * len(g) >= change.n_elems for g in out):
            return None                                                    # one of them may be the main part: look at the whole mesh
        return out

    # -- writing rows into the full mesh
    def _own(self):
        """The mesh in view as one whose tables may be written in place (copied the first time)."""
        if getattr(self, "_owned", None) is not self.mesh:
            old = self.mesh
            for name in KEPT:
                {"valence": lambda: old.valence, "bnodes": lambda: old.boundary_nodes, "used": lambda: old.used_nodes}[name]()
            new = A.own_copy(old)
            for name in KEPT:
                new._cache[name] = A.roomy(old._cache[name])
            for name in ("crs_text", "_f13_state"):
                if hasattr(old, name):
                    setattr(new, name, getattr(old, name))
            self.mesh = self._owned = new
            self.merc, self.chunk_of = A.roomy(self.merc), A.roomy(self.chunk_of)
            self.fields = {k: A.roomy(v) for k, v in self.fields.items()}
            self._hook()
        for name in KEPT:                                                     # dropped when kept only for undo
            if name not in self.mesh._cache:
                {"valence": lambda: self.mesh.valence, "bnodes": lambda: self.mesh.boundary_nodes, "used": lambda: self.mesh.used_nodes}[name]()
        return self.mesh

    def _write(self, change, report=None, groups=None):
        """Write a change and bring everything derived from the mesh up to date.  Returns (the change that takes it back,
        the drawing tiles to send again, the elements looked at)."""
        m = self._own()
        n0, n1, m1 = m.n_nodes, change.n_nodes, change.n_elems
        k = change.nodes < n0
        moved = change.nodes[k][(m.xy[change.nodes[k]] != change.xy[k]).any(axis=1)]
        around = self._near(moved)
        old_nodes = np.unique(m.tri[change.elems[change.elems < m.n_elems]])
        cut = np.arange(m1, m.n_elems)
        old_nodes = np.union1d(old_nodes, np.unique(m.tri[cut]))
        cache = {q: m._cache[q] for q in KEPT}
        m0 = m
        self.mesh, back = A.apply(m, change)
        m = self._owned = self.mesh
        for name in ("crs_text", "_f13_state"):
            if hasattr(m0, name):
                setattr(m, name, getattr(m0, name))
        # positions and drawing tiles
        self.merc = A.sized(self.merc, n1)
        if len(change.nodes):
            self.merc[change.nodes] = self.view.to_merc(change.xy)
        was = np.unique(self.chunk_of[back.elems])
        self.chunk_of = A.sized(self.chunk_of, m1)
        if len(change.elems):
            self.chunk_of[change.elems] = self.tree.assign(self._tri_merc(change.tri).mean(axis=1))
        now = self.chunk_of[change.elems]
        lists = np.union1d(was, np.unique(now))
        for c in lists:
            self._tparts.pop(int(c), None)
            e = self.chunk_elems[c]
            self.chunk_elems[c] = np.union1d(np.setdiff1d(e, back.elems, assume_unique=True), change.elems[now == c])
        for c in np.union1d(lists, np.unique(self.chunk_of[around[around < m1]])):
            self.chunk_box[c] = self._box(self.chunk_elems[c])
        self._hook()
        # what is near
        S = np.unique(np.concatenate([change.nodes, m.tri[change.elems].ravel(), old_nodes[old_nodes < n1], m.tri[around[around < m1]].ravel()]))
        E = self._near(S)
        sub, es, nidx = local = m.local_submesh(E)
        inN = np.isin(nidx, np.unique(m.tri[E]))
        loose = S[~np.isin(S, nidx)]
        for name, v in (("valence", sub.valence), ("bnodes", sub.boundary_nodes), ("used", sub.used_nodes)):
            a = A.sized(cache[name], n1)
            a[nidx[inN]] = v[inN]
            a[loose] = 0
            m._cache[name] = a
        old = self.report
        if groups is None and report is None:
            groups = self._apart()
        self.report = report if report is not None else replace_local(self.report, m, change, back, E, S, local, groups)
        inE = np.isin(es, E)
        for name in list(self.fields):
            v = self.fields[name] = A.sized(self.fields[name], m1)
            if name == "issues":
                E = np.union1d(E, self._marked_apart(old))
                v[E] = self.issue_codes(E)
            else:
                v[es[inE]] = self._field_values(sub, name)[inE]
        dirty = sorted(set(lists.tolist()) | set(self.chunk_of[E].tolist()))
        self._touch(dirty)
        self.version += 1
        self._summary_key = None
        self._bcc = None                                                      # boundary loops, known by the table's address
        return back, dirty, E

    def _marked_apart(self, old):
        """Elements whose colour by issue may have changed though the edit was elsewhere: those of cut-off parts, and those at
        the node that stands for an island or a hole."""
        out = [np.zeros(0, np.int64)]
        def both(k):
            return [r.issues[k] for r in (old, self.report) if k in r.issues]
        g = [tuple(sorted(map(int, q)) for q in i.members or []) for i in both("disconnected")]
        if len(g) == 2 and g[0] != g[1]:
            out += [np.asarray(q, np.int64) for i in both("disconnected") for q in i.members]
        for k in ("one_element_hole", "tiny_island"):
            i = both(k)
            if len(i) == 2:
                out.append(self._near(np.setxor1d(i[0].index, i[1].index)))
        e = np.unique(np.concatenate(out))
        return e[e < self.mesh.n_elems]

    # -- patches
    def _patch_nearby(self, corners, run):
        """run(mesh) -> OpResult (meshops.patch, labels=False) on the elements in and round a drawn area (its corners on the
        map).  Returns (the area taken, the result), or None when it has to be done on the whole mesh."""
        p = np.asarray(corners, float)
        lo, hi = p.min(axis=0), p.max(axis=0)
        E = np.zeros(0, np.int64)
        for more in (1.3, 0.3):                                            # sizes are read up to one width away
            a, b = lo - more * (hi - lo), hi + more * (hi - lo)
            E = []
            for e, q in zip(self.chunk_elems, self.chunk_box):
                if len(e) and q[0] <= b[0] and q[2] >= a[0] and q[1] <= b[1] and q[3] >= a[1]:
                    t = self._tri_merc(self.mesh.tri[e])
                    E.append(e[((t.max(axis=1) >= a) & (t.min(axis=1) <= b)).all(axis=1)])
            E = np.concatenate(E) if E else np.zeros(0, np.int64)
            if len(E) <= A.MOST // 2:
                break
        if not len(E):
            return None
        for grow in (5, 20):
            wide = np.union1d(E, self.mesh.ring_elements(np.unique(self.mesh.tri[E]), grow))
            if len(wide) > A.MOST:
                return None
            area = A.take(self.mesh, wide, self._near)
            r = run(area.mesh)
            if not r.changed or (area.lock(r.mesh) is None and not area.new_edge(r.mesh) and not self._loose_rim(area, r.mesh)):
                return area, r
        return None

    def _patch_put(self, area, now, msg, label=None, deep=None):
        """Accept a patch made by _patch_nearby, as one undo step.  label: make the boundary strings again (None: when the
        mesh's edge moved); deep: whether new nodes on the edge go by the depth rule (None: when the mesh is over 10 m deep)."""
        m = self.mesh
        label = bool(m.boundaries) and (not MO.same_edge(area.mesh, now) if label is None else label)
        if label:                                                          # before the tables are written over
            old = BC.labelled_nodes(m)
        r = self._put(area, now, {"ok": True, "changed": 1, "message": msg})
        if label:
            m = self.mesh
            if deep is None:
                deep = m.depth is not None and float(np.nanmax(m.depth)) > 10.0
            m.boundaries = BC.transfer_from_strip(m, self._near(np.flatnonzero(m.boundary_nodes)), old, deep)
            m._cache.pop("locked", None)
        return self._finish(r, time.time())

    # -- how the mesh hangs together
    def _tile_parts(self, without=None):
        """The edge-connected parts of the mesh, worked out tile by tile and kept for the tiles that do not change.  without:
        elements to leave out (not kept).  Returns (per tile: the part of each of its elements, -1 if left out; elements in
        each part)."""
        kept, tri = self._tparts, self.mesh.tri
        out = {}
        if without is not None and len(without):
            c = self.chunk_of[without]
            out = {int(k): without[c == k] for k in np.unique(c)}
        rows = []
        for c, e in enumerate(self.chunk_elems):
            skip = out.get(c)
            r = kept.get(c)
            if skip is None and r is not None and r[0] == self.chunk_version[c]:
                rows.append(r)
                continue
            live = np.ones(len(e), bool) if skip is None else ~np.isin(e, skip)
            t = tri[e[live]]
            he = np.concatenate([t[:, [1, 2]], t[:, [2, 0]], t[:, [0, 1]]])
            key = (np.minimum(he[:, 0], he[:, 1]) << 32) | np.maximum(he[:, 0], he[:, 1])
            o = np.argsort(key, kind="stable")
            k = key[o]
            two = np.r_[k[1:] == k[:-1], False] if len(k) else np.zeros(0, bool)
            i = np.flatnonzero(two)
            n, lab = CH.label(len(t), np.c_[o[i] % max(len(t), 1), o[i + 1] % max(len(t), 1)]) if len(t) else (0, np.zeros(0, np.int32))
            alone = ~two
            alone[1:] &= ~two[:-1]
            full = np.full(len(e), -1, np.int32)
            full[live] = lab
            r = (self.chunk_version[c], full, n, k[alone], lab[o[alone] % max(len(t), 1)] if len(t) else lab)
            if skip is None:
                kept[c] = r
            rows.append(r)
        at = np.r_[0, np.cumsum([r[2] for r in rows])]
        key = np.concatenate([r[3] for r in rows])
        own = np.concatenate([r[4] + at[c] for c, r in enumerate(rows)])
        o = np.argsort(key, kind="stable")
        i = np.flatnonzero(key[o][1:] == key[o][:-1])
        n, lab = CH.label(int(at[-1]), np.c_[own[o[i]], own[o[i + 1]]])
        parts = [np.where(r[1] >= 0, lab[np.maximum(r[1], 0) + at[c]], -1) if r[2] else np.full(len(r[1]), -1) for c, r in enumerate(rows)]
        size = sum((np.bincount(p[p >= 0], minlength=n) for p in parts), np.zeros(n, np.int64))
        return parts, size

    def _part_of(self, parts, elems):
        """The part of some elements, from _tile_parts."""
        out = np.empty(len(elems), np.int64)
        c = self.chunk_of[elems]
        for k in np.unique(c):
            s = c == k
            out[s] = parts[k][np.searchsorted(self.chunk_elems[k], elems[s])]
        return out

    def _in_parts(self, parts, which):
        """Every element of some parts."""
        got = [e[np.isin(p, which)] for e, p in zip(self.chunk_elems, parts)] if len(which) else []
        return np.sort(np.concatenate(got)) if got else np.zeros(0, np.int64)

    def _apart(self):
        """Every part but the largest, as sorted element lists."""
        parts, size = self._tile_parts()
        rest = np.setdiff1d(np.arange(len(size)), [int(np.argmax(size))]) if len(size) else np.zeros(0, int)
        if not len(rest):
            return []
        e = self._in_parts(parts, rest)
        p = self._part_of(parts, e)
        return [e[p == k] for k in rest]

    # -- channels one element wide
    def channels(self, req):
        """Elements with all three nodes on the mesh's edge, in a box on the map (`box`) or everywhere: what is suggested, or, with
        apply, that they are refined or deleted (method auto, refine or delete), as one undo step.  small: the largest piece
        that may be cut off and deleted along with a channel."""
        with self.lock:
            t0 = time.time()
            if self.mesh is None:
                return {"ok": False, "message": "There is no mesh."}
            m = self.mesh
            iss = self.report.issues.get("bridge")
            E = np.sort(iss.index) if iss is not None else np.zeros(0, np.int64)
            if req.get("box") and len(E):
                x0, y0, x1, y1 = (float(v) for v in req["box"])
                c = self._tri_merc(m.tri[E]).mean(axis=1)
                E = E[(c[:, 0] >= x0) & (c[:, 0] <= x1) & (c[:, 1] >= y0) & (c[:, 1] <= y1)]
            if not len(E):
                return {"ok": True, "changed": 0, "count": 0, "message": "There are no channels one element wide here."}
            small = max(0, int(CH.SMALL if req.get("small") in (None, "") else req["small"]))
            method = req.get("method") or "auto"
            if method not in ("auto", "refine", "delete"):
                return {"ok": False, "message": f"unknown method {method!r}"}
            more, parts = np.zeros(0, np.int64), None
            if method == "refine":
                R, D, left = E, E[:0], 0
            else:
                parts, size = self._tile_parts(E)
                R, D, gone, left = CH.choose(m, E, self._beyond(E, parts), size, method, small)
                more = self._in_parts(parts, gone)
            if not req.get("apply"):
                feats = lambda e: CH.label(len(e), CH.side_pairs(m.tri[e]))[0] if len(e) else 0
                return {"ok": True, "changed": 0, "count": len(E), "refine": len(R), "delete": len(D), "with_it": len(more), "left": left,
                        "channels": [feats(R), feats(D)], "small": small,
                        "message": f"{len(E):,} element{'s' if len(E) != 1 else ''} spanning a channel"}
            if not len(R) and not len(D):
                return {"ok": True, "changed": 0, "message": f"Nothing deleted: that would cut off more than {small:,} elements. Refine instead."}
            go = np.r_[D, more]
            core = np.r_[R, go]
            for grow in (6, 20):
                wide = np.union1d(core, m.ring_elements(np.unique(m.tri[core]), grow))
                if len(wide) > A.MOST:
                    break
                area = A.take(m, wide, self._near)
                at = lambda e: np.searchsorted(area.elems, e)
                now, info = CH.mend(area.mesh, at(R), at(go), self.thresholds)
                if area.lock(now) is None and not area.new_edge(now) and not self._loose_rim(area, now):
                    return self._patch_put(area, now, f"Narrow channels: {CH.words(info, left, len(more))}", label=bool(len(go)) and bool(m.boundaries), deep=False)
            now, info = CH.mend(m, R, go, self.thresholds)                       # too many for one piece
            if len(go) and m.boundaries:
                now, _ = BC.transfer_boundaries(now, [m], use_depth=False)
            return self._replace_mesh(now, f"Narrow channels: {CH.words(info, left, len(more))} ({time.time() - t0:.1f} s)")

    def _beyond(self, E, parts):
        """For each side of the elements E, the part of the mesh beyond it (-1: another of them, or nothing)."""
        m = self.mesh
        near = np.setdiff1d(self._near(np.unique(m.tri[E])), E, assume_unique=True)
        if not len(near):
            return np.full((len(E), 3), -1, np.int64)
        n = m.n_nodes
        key = lambda t: np.minimum(t[..., 0], t[..., 1]) * n + np.maximum(t[..., 0], t[..., 1])
        S = [[1, 2], [2, 0], [0, 1]]
        k = key(m.tri[near][:, S]).ravel()
        o = np.argsort(k)
        want = key(m.tri[E][:, S])
        i = np.minimum(np.searchsorted(k[o], want), len(k) - 1)
        hit = k[o][i] == want
        return np.where(hit, self._part_of(parts, near)[o[i] // 3], -1)

    # -- undo
    def _remember(self, entry):
        """Keep an undo step: (mesh, report) or (Change, report)."""
        self.undo.append(entry)
        self.redo = []
        self._trim(self.undo)

    def _trim(self, stack):
        whole = few = 0
        for k in range(len(stack) - 1, -1, -1):
            c = isinstance(stack[k][0], A.Change)
            whole, few = whole + (not c), few + c
            if whole > self.undo_depth or few > max(self.undo_changes, self.undo_depth):
                del stack[:k + 1]
                return

    def _step(self, src, dst, which):
        """Undo or redo the last step when it is a change of some rows."""
        change, report = src.pop()
        old = self.report
        back, dirty, E = self._write(change, report=report)
        dst.append((back, old))
        self.log.append(which)
        return {"ok": True, "message": which, "dirty": dirty, "changed_categories": list(set(self.report.issues) | set(old.issues))}

    # -- the edits
    def _local_ids(self, area, nodes):
        nodes = np.asarray(nodes, np.int64)
        k = np.minimum(np.searchsorted(area.nodes, nodes), len(area.nodes) - 1)
        return k.tolist() if (area.nodes[k] == nodes).all() else None

    def _local_region(self, elems):
        return lambda area: {"type": "elements", "index": np.searchsorted(area.elems, elems)}

    def _finish(self, r, t0, node=None):
        """The answer to the page: numbers of the full mesh in place of the area's."""
        if r is None:
            return None
        of = r.pop("_node_of", None)
        if r.get("changed") and node is not None and of is not None:
            v = node(r, of)
            r["node"] = v if isinstance(r.get("node"), int) else self.node_info(v)
        self.log.append(r["message"]) if r.get("changed") else None
        r["seconds"] = time.time() - t0
        return r
