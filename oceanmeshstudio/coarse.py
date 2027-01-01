"""The time step the other way round: where a mesh is too coarse for a model with an Eulerian-Lagrangian scheme, and refining it there.

An explicit model such as ADCIRC (Advanced Circulation model) needs a Courant number below a limit: its elements may not be too small for the time step (timestep.py).  A model that
follows the water back along its path, as SCHISM (Semi-implicit Cross-scale Hydroscience Integrated System Model) does, needs one *above* a limit: every time step blurs the flow a
little, so its elements may not be too large for the time step.  SCHISM's manual asks for more than 0.4, and gives

    Courant number = time step * (speed of the water + sqrt(g h)) / size of the element

Here the speed of the water is left out, as in the manual's table of the largest elements, and water shallower than 0.1 m, and dry land, count as 0.1 m deep, as the manual advises.
It is taken for every side of an element, in the middle of the side; the longest side decides, so an element that passes does so in every direction.

    from oceanmeshstudio import coarse, read_mesh
    m = read_mesh("hgrid.gr3")
    S = coarse.sizes(m, cr=0.4)
    S.now                                     # seconds: the smallest time step the whole mesh is fine enough for
    S.places(100.0)                           # where it is too coarse for 100 s, coarsest first
    r = coarse.refine(m, 100.0)               # and refined there
    r.mesh, r.info["message"], r.info["left"]

Refining goes in rounds.  In each, elements that are too coarse are halved across their longest side, those beside them with them, and the mesh round them is evened out; then it is
measured again.  So a place that is a little too coarse gets few nodes, and one that is far too coarse gets finer step by step.  Nothing is moved off a shoreline or kept line.

Author: Keith Roberts.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .cancel import check as _stop_check
from .mesh import Mesh
from .quality import GRAVITY, SHALLOWEST, edge_lengths, element_area, side_courant

LIMIT = 0.4                                          # smallest Courant number, as SCHISM's manual asks
ROUNDS = 24                                          # each halves the longest sides at most once, so this is far more than any mesh needs
EVEN = 40                                            # rounds of evening out the connections
FIT = 0.7                                            # sizes asked for at building against the largest allowed: sides come out longer and shorter than asked
MOST = 10.0                                          # times as many nodes as there were: a mesh that would grow more is not refined unless asked


def largest_side(depth, dt, cr=LIMIT, velocity=0.0):
    """Metres a side may have for a time step in water of some depth (positive down)."""
    return dt * (np.sqrt(GRAVITY * np.maximum(depth, SHALLOWEST)) + _speed(velocity)) / cr


def _speed(velocity):
    return 0.0 if velocity == "om2d" else float(velocity)


@dataclass
class Sizes:
    mesh: Mesh
    cr: float
    side: np.ndarray                                  # the smallest time step each side is fine enough for, seconds
    elem: np.ndarray                                  # and each element: its worst side's
    velocity: float = 0.0

    @property
    def now(self):
        """The smallest time step the whole mesh is fine enough for."""
        return float(self.elem.max()) if len(self.elem) else float("nan")

    def bad(self, dt):
        return self.elem > dt * (1 + 1e-9)

    def groups(self, dt):
        """The elements of every place that is too coarse for dt, coarsest place first."""
        E = np.flatnonzero(self.bad(dt))
        if not len(E):
            return []
        v, k = np.unique(self.mesh.tri[E], return_inverse=True)       # joined: sharing a node
        n = len(E)
        lab = connected_components(coo_matrix((np.ones(3 * n, np.int8), (np.repeat(np.arange(n), 3), n + k.ravel())), (n + len(v),) * 2), directed=False)[1][:n]
        lab = np.unique(lab, return_inverse=True)[1]
        o = np.lexsort((-self.elem[E], lab))
        parts = np.split(E[o], np.cumsum(np.bincount(lab))[:-1])      # in each, its coarsest element first
        return sorted(parts, key=lambda p: -self.elem[p[0]])

    def nodes(self, dt, E=None):
        """About how many nodes refining for dt would add (in the elements E)."""
        E = np.flatnonzero(self.bad(dt)) if E is None else np.asarray(E)
        if not len(E):
            return 0
        A = element_area(self.mesh)[E]
        want = GROWN * largest_side(self.mesh.depth[self.mesh.tri[E]].mean(axis=1), dt, self.cr, self.velocity)
        return int(round(float(np.maximum(A * 2 / np.sqrt(3) / want ** 2 - 0.5, 0).sum())))

    def places(self, dt, most=200):
        """Where the mesh is too coarse for a time step dt: groups of joined elements, coarsest first.  Each is a dictionary: elem (its coarsest), xy, limit (the time step it is fine
        enough for, seconds), courant, side (metres, its longest there), most (metres: how long that side may be), depth, elems, adds (about how many nodes refining it adds).
        Returns (the first `most`, how many there are, how many elements)."""
        G = self.groups(dt)
        m, out = self.mesh, []
        L = edge_lengths(m) if G else None
        for g in G[:most]:
            i = int(g[0])
            s = m.elem_edge[i][self.side[m.elem_edge[i]].argmax()]
            t = float(self.elem[i])
            out.append({"elem": i, "xy": m.xy[m.tri[i]].mean(axis=0).tolist(), "limit": t, "courant": self.cr * dt / t, "side": float(L[s]), "most": float(L[s] * dt / t),
                        "depth": float(m.depth[m.edges[s]].mean()), "elems": int(len(g)), "adds": self.nodes(dt, g)})
        return out, len(G), int(sum(map(len, G)))


GROWN = 0.62                                         # sides after refining against the largest allowed, for the number of nodes (tried on made-up meshes)


def sizes(mesh: Mesh, cr=LIMIT, velocity=0.0):
    """The smallest time step every side and element is fine enough for, at a Courant number of at least cr.  The mesh needs depths."""
    if mesh.depth is None or not np.any(mesh.depth):
        raise ValueError("the time step depends on the depth: interpolate the depths first")
    if not cr > 0:
        raise ValueError("the smallest Courant number must be more than zero")
    with np.errstate(divide="ignore"):
        t = cr / side_courant(mesh, 1.0, velocity)
    return Sizes(mesh, float(cr), t, t[mesh.elem_edge].max(axis=1) if mesh.n_elems else np.zeros(0), _speed(velocity))


# ----------------------------------------------------------------------------- refining
def refine(mesh: Mesh, dt, *, cr=LIMIT, velocity=0.0, only=None, dems=None, place=None, thresholds=None, rounds=ROUNDS, most=MOST, say=None):
    """Refine every element that is too coarse for a time step dt, in rounds, until none is.  only: elements, or a mask of them, to stay with (and what they are split into);
    dems: elevation models new nodes take their depth from (without them it is halfway between the ends of the side they halve); place: longitude and latitude of positions, for a
    planar mesh with elevation models; most: times as many nodes as now above which nothing is done.  Returns an OpResult; info: before, after (seconds), added, rounds, places (as Sizes.places,
    before), left ([{at, limit, why}]), message."""
    from .channels import split_sides
    from .issues import Thresholds
    from .operators import OpResult
    from .pipeline import Objective, improve
    if not dt > 0:
        raise ValueError("the time step must be more than zero")
    S = was = sizes(mesh, cr, velocity)
    n0, need = mesh.n_nodes, was.nodes(dt)
    take = np.ones(mesh.n_elems, bool)
    if only is not None:
        take = np.zeros(mesh.n_elems, bool)
        take[np.asarray(only)] = True
        need = was.nodes(dt, np.flatnonzero(take & was.bad(dt)))
    empty = {"before": was.now, "after": was.now, "added": 0, "rounds": 0, "about": need, "left": [], "refused": False}
    if not (take & was.bad(dt)).any():
        return OpResult(mesh, "refine", 0, {**empty, "message": f"The mesh is fine enough for {dt:.3g} s: its smallest Courant number is {cr * dt / was.now:.2g}."})
    if n0 + need > most * n0:
        return OpResult(mesh, "refine", 0, {**empty, "refused": True, "message": f"Refining for {dt:.3g} s would add about {need:,} nodes to the {n0:,} there are: nothing was changed. "
                                            "Take a longer time step, or build the mesh with this limit in its sizes."})
    m = Mesh(mesh.xy, mesh.tri, dict(mesh.node_attrs), {**mesh.elem_attrs, "_in": take.astype(np.int8), "_held": mesh.frozen.astype(np.int8)}, mesh.boundaries, mesh.fixed, mesh.frozen,
             mesh.geographic, mesh.projection, mesh.title, mesh.constraints)
    th = thresholds or Thresholds()
    th = Thresholds(**{**th.__dict__, "dt": float(dt), "model": "schism", "min_courant": float(cr), "velocity": _speed(velocity)})
    ob = Objective(th)
    ob.weights["too_coarse"] = 20.0                   # evening out may not make what was refined coarse again
    m.elem_attrs["_go"] = np.zeros(m.n_elems, np.int8)
    k, evened, split_since = 0, 0, False
    while k < rounds:
        _stop_check()
        m.frozen = m.elem_attrs["_held"] > 0          # (evening out a part does not carry it on)
        E = np.flatnonzero(S.bad(dt) & (m.elem_attrs["_in"] > 0) & ~m.frozen)
        if len(E):
            ee = m.elem_edge[E]
            m, new, added = split_sides(m, np.unique(ee[np.arange(len(E)), S.side[ee].argmax(axis=1)]))
            if not added:
                break
            k, split_since = k + 1, True
            m.elem_attrs["_go"][new] = 1
            near = np.zeros(m.n_elems, bool)
            near[m.ring_elements(np.unique(m.tri[new]), 1)] = True
            near &= ~m.frozen
            m = improve(m, ("flip_quality", "flip_valence", "hill_climb_smooth", "area_change_smooth"), elements=near, rings=0, thresholds=th, objective=ob, max_rounds=2, final_check=False).mesh
        elif split_since and evened < 3:              # nodes in the middle of a side have four neighbours: even that out, and measure again
            evened, split_since = evened + 1, False
            m = _even(m, dt, cr, velocity)
        else:
            break
        if dems:
            m = _depths(m, mesh, dems, place)
        S = sizes(m, cr, velocity)
        if say:
            say(k, m.n_nodes - n0, int((S.bad(dt) & (m.elem_attrs["_in"] > 0)).sum()))
    P, places, elems = Sizes(m, cr, S.side, np.where(m.elem_attrs["_in"] > 0, S.elem, 0.0), S.velocity).places(dt)
    left = [{"at": p["xy"], "limit": p["limit"], "why": "it lies on a weir or in elements that are kept as they are"} for p in P]
    m = Mesh(m.xy, m.tri, m.node_attrs, {a: v for a, v in m.elem_attrs.items() if a not in ("_in", "_go", "_held")}, m.boundaries, m.fixed, m.elem_attrs["_held"] > 0, m.geographic,
             m.projection, m.title, m.constraints)
    added = m.n_nodes - n0
    msg = f"{added:,} nodes added in {k} round{'s' if k != 1 else ''}. "
    msg += (f"The mesh is fine enough for {dt:.3g} s now" if S.now <= dt * (1 + 1e-9) else f"The places asked for are fine enough for {dt:.3g} s now" if not places else
            f"{places:,} place{'s are' if places != 1 else ' is'} still too coarse for {dt:.3g} s") + f" (it was fine enough for {was.now:.3g} s or longer)."
    return OpResult(m, "refine", added, {"before": was.now, "after": S.now, "added": added, "rounds": k, "about": need, "left": left, "refused": False, "message": msg})


def _even(m, dt, cr, velocity):
    """The parts that were refined, with their connections evened out (regular.py).  What lies round them stays."""
    from . import workarea as WA
    from .operators import regularize
    touching = lambda v: m.ring_elements(v, 1)
    core = touching(np.unique(m.tri[m.elem_attrs["_go"] > 0]))
    core = core[~m.frozen[core]]
    A = WA.take(m, core, touching) if len(core) else None
    if A is None:
        return m
    r = regularize(A.mesh, rounds=EVEN)
    if not r.changed or A.lock(r.mesh):
        return m
    q, _ = WA.apply(WA.own_copy(m), WA.put_back(m, A, r.mesh))
    return Mesh(q.xy, q.tri, q.node_attrs, q.elem_attrs, q.boundaries, q.fixed, q.frozen, q.geographic, q.projection, q.title, q.constraints)


def _depths(m, was, dems, place):
    """Nodes that are not where one was before take their depth from the elevation models, where these have one."""
    from .transect import elevations
    row = lambda x: np.ascontiguousarray(x + 0.0).view([("", float)] * 2).ravel()
    k = np.flatnonzero(~np.isin(row(m.xy), row(was.xy)))
    z = elevations(dems, (place or (lambda p: p))(m.xy[k])) if len(k) else np.zeros(0)
    ok = np.isfinite(z)
    h = m.depth.copy()
    h[k[ok]] = -z[ok]
    return m.with_positions(m.xy, {**m.node_attrs, "depth": h})
