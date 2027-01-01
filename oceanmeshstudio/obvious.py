"""Fix the obvious ones, all kinds of them, without the viewer: element quality, then the time step, then what the channels carry.

    from oceanmeshstudio import obvious, read_mesh
    from oceanmeshstudio.geodata import load_layer
    mesh, done = obvious.fix(read_mesh("fort.14"), target=2.0, dems=[load_layer("dem.tif")])
    done.count("quality", "done"), done.count(state="left"); done.save("better.14")          # after writing the mesh there

The order is that of the harm they do each other: raising the quality moves nodes in and out of channels, and removing or moving nodes for the time step does too; matching the channels
comes last and keeps the time step.  What likely needs a person to look at it is left as it is and written down (changes.py): the viewer shows it on the map.

* Quality: as "Fix the obvious ones" in the viewer; changes more likely than `keep` to need review are left.
* Time step: nodes are moved, edges turned, nodes removed (stepfix.py), but the shoreline stays as it is and the bed is not made shallower.  Nothing is
  changed when more than a fifth of the mesh is in the way: that wants larger elements.
  For a model that needs a Courant number above a limit (model="schism") it is the other way round: elements too coarse for the time step are refined (coarse.py), and
  nodes a step like that put in take their depth from the elevation models, if there are any.
* Channels: depths are matched and nodes added where they are needed (carry.py), but not where the elevation model itself seems wrong.

Author: Keith Roberts.
"""
from __future__ import annotations

import time

import numpy as np

from .changes import Changes, add_channels, add_steps, against
from .issues import CATEGORY_INFO, Thresholds, find_issues
from .mesh import Mesh
from .timestep import LIMIT as COURANT

MUCH = 0.2                                           # share of the nodes in the way of a time step above which it is not a matter of small changes
KEEP = 0.12                                          # as in the viewer


def fix(mesh: Mesh, *, target=None, dems=None, cr=None, model="adcirc", level=0.0, limit=None, keep=KEEP, rounds=4, rings=2, thresholds=None, done=None, place=None, quality=True, files=(), say=print):
    """Returns (the mesh, Changes).  target: the time step the mesh should allow, seconds (without it that is not looked at); dems: elevation models to match the channels with (likewise);
    model: 'adcirc' (a Courant number below cr) or 'schism' (above it); cr: that limit (0.5, or 0.4 for schism); level: water level; limit: percent of its flow a channel may lose; keep, rounds, rings, thresholds: for the quality; done: Changes to go on from, with a run begun;
    place: longitude and latitude of positions, for a planar mesh; files: names of the elevation models, to write down."""
    from .carry import LIMIT
    limit = LIMIT if limit is None else limit
    if model not in ("adcirc", "schism"):
        raise ValueError(f"the model is adcirc or schism, not {model}")
    from .coarse import LIMIT as FINE
    cr = float(cr or (FINE if model == "schism" else COURANT))
    done = Changes().begin("fix") if done is None else done
    if target is not None or dems:                    # said before any work
        what = "the time step depends on the depth" if target is not None else "matching the channels changes the depths"
        if mesh.depth is None or not np.any(mesh.depth):
            raise ValueError(f"{what}: interpolate the depths first")
        if target is not None and not target > 0:
            raise ValueError("the time step must be more than zero")
        if dems and place is None and not mesh.geographic:
            raise ValueError("comparing with an elevation model needs the mesh in longitude and latitude: project it first")
    mesh = mesh.oriented()
    if quality:
        th = thresholds or Thresholds()
        if model == "schism":                         # (too coarse elements are for the next step)
            th = Thresholds(**{**th.__dict__, "dt": None})
        mesh = _quality(mesh, done, keep, rounds, rings, th, say)
    if target is not None and model == "schism":
        mesh = _coarse(mesh, done, float(target), cr, list(dems or []), place, say)
    elif target is not None:
        mesh = _time_step(mesh, done, float(target), cr, say)
    if dems:
        mesh = _channels(mesh, done, list(dems), level, limit, place, files, say, 0.0 if model == "schism" else None)
        if model == "schism" and target is not None:  # a bed made shallower asks for shorter sides: the depths that were matched stay
            from .coarse import refine
            r = refine(mesh, float(target), cr=cr)
            if r.changed:
                done.runs[-1]["steps"].append({"kind": "timestep", "message": "After the channels: " + r.info["message"], "target": float(target), "cr": cr, "model": "schism"})
                say("Time step, after the channels: " + r.info["message"])
            mesh = r.mesh
    return mesh, done


def _quality(mesh, done, keep, rounds, rings, thresholds, say):
    from .gui.server import State
    t = time.time()
    s = State(mesh, None, thresholds=thresholds)
    before = sum(s.report.counts().values())
    kept = none = 0
    aside, told, start = [], [], True
    while True:
        r = s.walk_batch({"start": start, "keep": keep, "skip": True, "max_rounds": rounds, "rings": rings, "detail": True})
        start, kept, none = False, kept + r["kept"], none + r["none"]
        aside += r["aside"]
        told += r.get("done_areas", [])
        if r["done"]:
            break
        if time.time() - t > 5:
            t = time.time()
            say(f"  {kept:,} kept, {none:,} with nothing to gain, {len(aside):,} set aside, {r['left']:,} to go")
    after = sum(s.report.counts().values())
    n = lambda k, one: f"{k:,} {one if k == 1 else one + 's'}"
    msg = f"{n(kept, 'place')} improved, {len(aside):,} left for review, {none:,} with nothing to gain; {n(before, 'issue')} before, {after:,} after"
    done.step("quality", msg, before=before, after=after, unchanged=none)
    words = lambda counts: ", ".join(f"{CATEGORY_INFO.get(k, ('', k))[1].lower()} ({v})" for k, v in sorted(counts.items(), key=lambda q: -q[1]))

    def where(box):
        q = s.view.from_merc(np.array([[(box[0] + box[2]) / 2, (box[1] + box[3]) / 2], [box[0], box[1]], [box[2], box[3]]]))
        return {"at": q[0], "box": [*q[1:].min(axis=0), *q[1:].max(axis=0)]}
    for q in told:
        a, b = q["before"], q["after"]
        done.add("quality", "done", **where(q["box"]), what="elements improved", why=words(q["counts"]), old=q["old"],
                 before={"Worst quality": a["worst"], "Smallest angle": a["angle"], "Flagged elements": a["flagged"]}, after={"Worst quality": b["worst"], "Smallest angle": b["angle"], "Flagged elements": b["flagged"]})
    for q in aside:
        done.add("quality", "left", **where(q["box"]), what=words(q["counts"]), why="the change on offer needs a look: " + q["why"], review=round(q["p"], 2))
    say("Quality: " + msg + ".")
    return s.mesh


def _time_step(mesh, done, target, cr, say):
    from .stepfix import MANY, fix_all
    from .timestep import steps
    S = steps(mesh, cr)
    P, n, nodes = S.places(target)
    if nodes > MUCH * mesh.n_nodes:                   # that is another mesh, not a mended one
        msg = f"The mesh allows {S.now:.3g} s, and {100 * nodes / mesh.n_nodes:.0f}% of its nodes are in the way of {target:.3g} s: nothing was changed. Aim for less, or build it with larger elements there."
        done.step("timestep", msg, target=target, cr=cr, before=S.now, after=S.now)
        for q in P:
            done.add("timestep", "left", q["xy"], f"allows {q['limit']:.3g} s, not {target:.3g} s", MANY if q["nodes"] > 40 else "part of a mesh that is too fine for this time step", target=target, cr=cr)
        say("Time step: " + msg)
        return mesh
    r = fix_all(mesh, target, cr=cr, coast=False)
    add_steps(done, r, target, cr)
    say("Time step: " + r.info["message"])
    return r.mesh


def _coarse(mesh, done, target, cr, dems, place, say):
    from .changes import add_refined
    from .coarse import refine, sizes
    S = sizes(mesh, cr)
    P, G = S.places(target, len(mesh.tri))[0], S.groups(target)
    r = refine(mesh, target, cr=cr, dems=dems, place=place)
    add_refined(done, r, mesh, list(zip(G, P)), target, cr)
    say("Time step: " + r.info["message"])
    return r.mesh


def _channels(mesh, done, dems, level, limit, place, files, say, step=None):
    from . import carry as CA
    from . import conveyance as CV
    where = place or (lambda xy: np.asarray(xy, float))
    C = CV.check(mesh, dems, level=level, lonlat=where(mesh.xy))
    clear = [r for r in CA.regions(C, dems, limit, CA.REACH, level) if len(r.rows) and not r.doubts]
    if clear:
        r = CA.carry(mesh, dems, C, level=level, limit=limit, place=place, only=clear, step=step)
    else:
        from .operators import OpResult
        r = OpResult(mesh, "carry", 0, {"message": "No channel to match." if not len(CA.flagged(C, limit)) else "Nothing could be matched.", "fits": [], "after": C, "left": []})
    now = r.info["after"]
    why = {tuple(np.round(q["at"], 9)): q["why"] for q in r.info["left"]}
    left = []
    for g in CA.regions(now, dems, limit, CA.REACH, level):          # as the viewer lists them
        if g.doubts:
            d = now.doubts[g.doubts[0]]
            left.append((d.at, "the elevation model seems wrong here" + (f"; the mesh {against(g.worst)}" if len(g.rows) else ""), f"it has {d.words()}"))
        elif len(g.rows):
            i = g.rows[np.argmax(np.abs(now.change[g.rows]))]
            at = (now.a[i] + now.b[i]) / 2
            left.append((at, f"the mesh {against(now.change[i])}", why.get(tuple(np.round(at, 9)), "too small a channel for these elements")))
    add_channels(done, r, dems, limit, left, files)
    say("Channels: " + r.info["message"])
    return r.mesh


def tell(done, most=20, everything=False, say=print):
    """What was done, and what is left for a person, in lines: of the run that is going on."""
    run = len(done.runs) - 1
    names = {"quality": "quality", "timestep": "time step", "channel": "channel"}
    for state, title in ([("done", "changed")] if everything else []) + [("left", "left for you")]:
        P = [q for q in done.places if q["state"] == state and q["run"] == run]
        if not P:
            continue
        say(f"{title}: {len(P):,} place{'s' if len(P) != 1 else ''}")
        for k in names:
            Q = [q for q in P if q["kind"] == k]
            for q in Q[:most]:
                say(f"  {names[k]:9}  {q['at'][0]:.5f}, {q['at'][1]:.5f}: {q['what']}" + (f" ({q['why']})" if q["why"] else ""))
            if len(Q) > most:
                say(f"  {names[k]:9}  and {len(Q) - most:,} more")


def issues(mesh, thresholds=None):
    c = {k: v for k, v in find_issues(mesh, thresholds or Thresholds()).counts().items() if v}
    return ", ".join(f"{v:,} {CATEGORY_INFO.get(k, ('', k))[1].lower()}" for k, v in c.items()) or "no issues"
