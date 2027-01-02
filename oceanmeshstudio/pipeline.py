"""Hill-climbing sequences of improvement operators, on a whole mesh or on patches.

`hill_climb(mesh, ops)` applies operators one after another and keeps a result only if it improves the
objective; it repeats the sequence until a full round brings no improvement.  The objective is compared
lexicographically:

  1. number of 'error' issues (inverted, dangling, pinched boundary, holes, ...),
  2. weighted count of 'warning' issues (low quality, small angles, area change, valence, Courant, ...),
  3. minus the minimum element quality,
  4. minus the mean element quality,

so an operator that removes an error is accepted even if it costs some warnings, and one that adds an error
is never accepted.  Weights, thresholds and the operator list are all parameters.

`improve(mesh, ...)` runs the hill climb on patches: a polygon, a box, an element mask, or (the default for
large meshes) clusters of elements around detected issues, each grown by a few rings and grouped into batches;
the improved patches are put back into the mesh.

Author: Keith Roberts.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np

from . import crew as _crew
from . import operators as O
from .issues import CATEGORY_INFO, Thresholds, find_issues
from .mesh import Mesh
from .patch import clusters, extract_patch, reinsert, select_elements
from .cancel import check as _stop_check
from .cancel import finish_requested as _finish_requested
from . import progress as _progress

# OceanMesh2D msh.clean order, extended with the local topology operators and the two other smoothers
DEFAULT_SEQUENCE = (
    "untangle", "fill_holes", "delete_dangling", "make_traversable",
    "collapse_thin", "remove_low_valence", "split_high_valence",
    "flip_valence", "flip_quality",
    "direct_smooth", "hill_climb_smooth", "area_change_smooth",
)

DEFAULT_WEIGHTS = {
    "low_quality": 3.0, "small_angle": 1.0, "large_angle": 1.0, "area_change": 0.5,
    "high_valence": 2.0, "low_valence": 1.0, "courant": 2.0, "bridge": 1.0, "tiny_island": 1.0,
    "disconnected": 5.0, "steep_slope": 0.25, "unused_node": 0.0,
}

# categories the operators can act on (Courant number and depth slope need resolution or bathymetry changes)
FIXABLE = ("inverted", "nonmanifold_edge", "pinched_boundary", "dangling", "one_element_hole", "bridge",
           "disconnected", "low_quality", "small_angle", "large_angle", "area_change", "high_valence", "low_valence")

# checks used by the objective (duplicate checks are slow on big patches and no operator creates duplicates)
OBJECTIVE_CHECKS = tuple(k for k in CATEGORY_INFO if k not in ("duplicate_node", "duplicate_elem", "unused_node"))


@dataclass
class Objective:
    thresholds: Thresholds = field(default_factory=Thresholds)
    weights: dict = field(default_factory=lambda: dict(DEFAULT_WEIGHTS))
    checks: tuple = OBJECTIVE_CHECKS

    def __call__(self, mesh: Mesh):
        if mesh.n_elems == 0:
            return (np.inf, np.inf, 0.0, 0.0), None
        rep = find_issues(mesh, self.thresholds, checks=self.checks)
        err = sum(v.count for v in rep.issues.values() if v.severity == "error")
        warn = sum(self.weights.get(k, 1.0) * v.count for k, v in rep.issues.items() if v.severity == "warning")
        q = O._quality(mesh.xy if not mesh.geographic else mesh.P(), mesh.tri)
        live = ~mesh.frozen if mesh.frozen.any() else slice(None)
        qq = q[live] if np.size(q[live]) else q
        return (float(err), float(warn), -float(qq.min()), -float(qq.mean())), rep


def _better(a, b, rel=1e-9):
    """Lexicographic a < b with a small tolerance on the float parts."""
    for x, y in zip(a, b):
        if x < y - rel * max(1.0, abs(y)):
            return True
        if x > y + rel * max(1.0, abs(y)):
            return False
    return False


@dataclass
class Step:
    round: int
    op: str
    accepted: bool
    before: tuple
    after: tuple
    changes: int
    seconds: float
    note: str = ""


@dataclass
class ClimbResult:
    mesh: Mesh
    steps: list
    score: tuple
    report: object = None

    def table(self):
        rows = ["round  operator              kept  changes   errors   warnings  min quality  seconds"]
        for s in self.steps:
            rows.append(f"{s.round:>5}  {s.op:20s}  {'yes' if s.accepted else ' no'}  {s.changes:>7}  "
                        f"{s.after[0]:>7.0f}  {s.after[1]:>9.1f}  {-s.after[2]:>11.3f}  {s.seconds:>7.2f}"
                        + (f"  {s.note}" if s.note else ""))
        return "\n".join(rows)


def _op_spec(op):
    if isinstance(op, str):
        return op, {}
    name, params = op
    return name, dict(params)


def hill_climb(mesh: Mesh, ops=DEFAULT_SEQUENCE, objective: Objective | None = None, max_rounds: int = 4,
               strategy: str = "first", log=None) -> ClimbResult:
    """Apply operators in sequence, keeping only improvements, until a round brings none.

    ops: operator names from operators.OPERATORS, or (name, parameters) pairs.
    strategy='first': keep every improving operator as soon as it is found (a pass through the sequence);
             'best':  try every operator on the current mesh and keep only the best, then repeat.
    """
    objective = objective or Objective()
    geographic = mesh.geographic
    cur = mesh.planar() if geographic else mesh
    score, rep = objective(cur)
    steps = []
    for rnd in range(1, max_rounds + 1):
        _stop_check()
        improved = False
        _progress.stage(f"Improving the mesh: round {rnd} of at most {max_rounds}", len(ops))
        if strategy == "first":
            for op in ops:
                _stop_check()
                if _finish_requested():                     # keep what has been improved so far
                    improved = False
                    break
                name, params = _op_spec(op)
                _progress.note(f"Improving the mesh: round {rnd} of at most {max_rounds}, {name.replace('_', ' ')}")
                _progress.advance()
                t0 = time.time()
                try:
                    res = O.apply(cur, name, **params)
                except Exception as exc:                        # an operator failing is not fatal to the climb
                    steps.append(Step(rnd, name, False, score, score, 0, time.time() - t0, f"failed: {exc}"))
                    continue
                s, r = objective(res.mesh) if res.changed else (score, rep)
                ok = res.changed > 0 and _better(s, score)
                steps.append(Step(rnd, name, ok, score, s, res.changed, time.time() - t0))
                if log:
                    log(steps[-1])
                if ok:
                    cur, score, rep, improved = res.mesh, s, r, True
        else:
            best = None
            for op in ops:
                name, params = _op_spec(op)
                t0 = time.time()
                try:
                    res = O.apply(cur, name, **params)
                except Exception as exc:
                    steps.append(Step(rnd, name, False, score, score, 0, time.time() - t0, f"failed: {exc}"))
                    continue
                s, r = objective(res.mesh) if res.changed else (score, rep)
                steps.append(Step(rnd, name, False, score, s, res.changed, time.time() - t0))
                if res.changed and _better(s, score) and (best is None or _better(s, best[1])):
                    best = (res.mesh, s, r, len(steps) - 1)
            if best is not None:
                cur, score, rep = best[0], best[1], best[2]
                steps[best[3]].accepted = True
                improved = True
                if log:
                    log(steps[best[3]])
        if not improved:
            break
    out = cur.native(mesh) if geographic else cur
    return ClimbResult(out, steps, score, rep)


def _compose(maps, nm, em):
    """Compose index maps of successive reinsertions."""
    if maps is None:
        return nm, em
    n0, e0 = maps
    return np.where(n0 >= 0, nm[np.maximum(n0, 0)], -1), np.where(e0 >= 0, em[np.maximum(e0, 0)], -1)


def apply_on_region(mesh: Mesh, name: str, element_mask, params=None, halo: int = 1, max_patch_elems: int = 200000,
                    return_maps=False):
    """Apply one operator to the elements in element_mask only (as patches with a frozen halo).
    Returns (mesh, changes), or (mesh, changes, node_map, elem_map) with return_maps=True."""
    params = params or {}
    batches = clusters(mesh, element_mask, max_patch_elems)
    occupied = np.zeros(mesh.n_elems, bool)
    todo, results, changed = [], [], 0
    for b in batches:
        p = extract_patch(mesh, b, halo)
        if occupied[p.elem_index].any():
            continue
        occupied[p.elem_index] = True
        r = O.apply(p.sub, name, **params)
        if r.changed:
            todo.append(p); results.append(r.mesh); changed += r.changed
    if todo:
        mesh, nm, em = reinsert(mesh, todo, results, return_maps=True)
    else:
        nm, em = np.arange(mesh.n_nodes), np.arange(mesh.n_elems)
    return (mesh, changed, nm, em) if return_maps else (mesh, changed)


@dataclass
class ImproveResult:
    mesh: Mesh
    patches: int
    improved_patches: int
    climbs: list
    seconds: float
    before: object = None
    after: object = None
    node_map: object = None       # input node index -> output node index (-1: replaced)
    elem_map: object = None       # input element index -> output element index (-1: replaced)

    def summary(self):
        b, a = self.before.counts() if self.before else {}, self.after.counts() if self.after else {}
        lines = [f"{self.improved_patches} of {self.patches} patches improved in {self.seconds:.1f} s"]
        for k in sorted(set(b) | set(a)):
            if b.get(k, 0) or a.get(k, 0):
                lines.append(f"  {k:18s} {b.get(k, 0):>9,} -> {a.get(k, 0):>9,}")
        return "\n".join(lines)


def _climb(task):
    """hill_climb of one patch, for a helper program."""
    return hill_climb(*task)


def improve(mesh: Mesh, ops=DEFAULT_SEQUENCE, *, polygon=None, bbox=None, elements=None,
            issue_categories=None, rings: int = 2, halo: int = 1, max_patch_elems: int = 50000,
            thresholds: Thresholds | None = None, objective: Objective | None = None,
            max_rounds: int = 4, outer_rounds: int = 2, strategy: str = "first", log=None,
            final_check: bool = True) -> ImproveResult:
    """Improve a mesh by hill climbing on patches.

    Region: polygon or bbox (in the mesh's own coordinates), or an element mask/index list; if none is given,
    the patches are clusters around detected issues (all categories, or those in issue_categories).  The
    region is grown by `rings` node rings and a frozen halo of `halo` rings is added around each patch.
    By default issue-driven runs target the categories in FIXABLE (not the Courant or depth-slope checks,
    which operators that keep the resolution cannot fix).
    For issue-driven runs the detection is repeated `outer_rounds` times.
    """
    t0 = time.time()
    thresholds = thresholds or Thresholds()
    objective = objective or Objective(thresholds)
    explicit = polygon is not None or bbox is not None or elements is not None
    before = find_issues(mesh, thresholds) if (final_check or not explicit) else None
    climbs, n_patches, n_improved = [], 0, 0
    maps = None
    for outer in range(1 if explicit else outer_rounds):
        if explicit:
            region = select_elements(mesh, polygon=polygon, bbox=bbox, elements=elements, rings=rings)
        else:
            rep = before if outer == 0 else find_issues(mesh, thresholds)
            wanted = FIXABLE if issue_categories is None else issue_categories
            cats = [k for k, v in rep.issues.items() if v.count and k in wanted]
            if not cats:
                break
            region = select_elements(mesh, elements=rep.element_mask(mesh, cats), rings=rings)
        batches = clusters(mesh, region, max_patch_elems) if not explicit or region.sum() > max_patch_elems else [region]
        occupied = np.zeros(mesh.n_elems, bool)
        todo, results, patches = [], [], []
        for b in batches:
            if _finish_requested():
                break
            p = extract_patch(mesh, b, halo)
            if occupied[p.elem_index].any():
                continue                                  # touches another patch of this round: next round
            occupied[p.elem_index] = True
            patches.append(p)
        if len(patches) > 1 and _crew.helpers(len(patches)) > 1:       # several patches: on several cores
            _progress.stage(f"Improving the mesh: {len(patches)} parts of it", len(patches))
            done = _crew.each("oceanmeshstudio.pipeline:_climb", [(p.sub, ops, objective, max_rounds, strategy) for p in patches], _progress.advance)
        else:
            done = (None if k and _finish_requested() else hill_climb(p.sub, ops, objective, max_rounds, strategy) for k, p in enumerate(patches))
        for p, c in zip(patches, done):
            if c is None:
                break
            n_patches += 1
            climbs.append(c)
            if any(s.accepted for s in c.steps):
                todo.append(p); results.append(c.mesh); n_improved += 1
            if log:
                log(f"patch {n_patches}: {p.n_core} elements, {sum(s.accepted for s in c.steps)} operators kept")
        if not todo:
            break
        mesh, nm, em = reinsert(mesh, todo, results, return_maps=True)
        maps = _compose(maps, nm, em)
        if _finish_requested():
            break
    after = find_issues(mesh, thresholds) if final_check else None
    nm, em = maps if maps is not None else (None, None)
    return ImproveResult(mesh, n_patches, n_improved, climbs, time.time() - t0, before, after, nm, em)


LEAST_ANGLE = 30.0          # degrees: what generation tries to reach everywhere


OPEN_ANGLE, SQUARE = (25.0, 30.0), 75.0      # degrees: no angle of the two elements a corner is opened into is under the first (a corner of 75 or more) or the second (a sharper one)


def open_corners(mesh: Mesh) -> Mesh:
    """A single element in a corner of the domain is joined to the rest by one edge and carries no flow, so cleaning takes it away and cuts the corner
    off.  Flipping that edge gives the corner node an edge of its own and two sound elements instead.  Corners too sharp for that stay as they are."""
    from .quality import element_angles, signed_area
    t, nb = mesh.tri, mesh.neighbors
    e = np.flatnonzero(((nb >= 0).sum(axis=1) == 1) & ~mesh.frozen)
    if not len(e):
        return mesh
    k = np.argmax(nb[e] >= 0, axis=1)                                 # the corner c is opposite the one edge a-b that has a neighbour
    n = nb[e, k]
    c, a, b = t[e, k], t[e, (k + 1) % 3], t[e, (k + 2) % 3]
    j = np.argmax((t[n] != a[:, None]) & (t[n] != b[:, None]), axis=1)
    d = t[n, j]
    ok = ~mesh.frozen[n] & (nb[n] >= 0).all(axis=1) & (np.bincount(n, minlength=len(t))[n] == 1)       # (else one of the two would hang by one edge again)
    if mesh.constraints is not None and len(mesh.constraints):
        key = lambda x, y: np.minimum(x, y).astype(np.int64) * mesh.n_nodes + np.maximum(x, y)
        ok &= ~np.isin(key(a, b), key(mesh.constraints[:, 0], mesh.constraints[:, 1]))
    e, n, a, b, c, d = (x[ok] for x in (e, n, a, b, c, d))
    new = np.stack([np.c_[c, a, d], np.c_[c, d, b]])
    was = Mesh(mesh.xy, np.vstack([new[0], new[1]]), {}, {}, [], geographic=mesh.geographic)
    if not len(e):
        return mesh
    angle = element_angles(was)
    need = np.where(angle[:, 0].reshape(2, -1).sum(axis=0) >= SQUARE, *OPEN_ANGLE)
    good = ((angle.min(axis=1).reshape(2, -1) >= need) & (signed_area(was).reshape(2, -1) > 0)).all(axis=0)
    if not good.any():
        return mesh
    tri = t.copy()
    tri[e[good]], tri[n[good]] = new[0][good], new[1][good]
    return mesh.derive(mesh.xy, tri, np.arange(mesh.n_nodes), np.arange(mesh.n_elems))


def mend_worst(mesh: Mesh, least: float = LEAST_ANGLE) -> Mesh:
    """The last step of generation by front: the areas round elements with an angle under `least` degrees improved, each change kept only where its
    area comes out better.  What is left lies mostly where constraint lines meet at a sharp angle.  Corners held by one element are opened first."""
    return improve(open_corners(mesh), thresholds=Thresholds(min_angle=least), issue_categories=["small_angle"], final_check=False).mesh

