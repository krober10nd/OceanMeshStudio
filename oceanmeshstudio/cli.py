"""Command line.

  python -m oceanmeshstudio check   mesh.14 [--dt 2] [--csv issues.csv]
  python -m oceanmeshstudio apply   mesh.14 out.14 direct_smooth [--param q_floor=0.7] [--polygon poly.csv | --bbox x0 y0 x1 y1 | --issues]
  python -m oceanmeshstudio improve mesh.14 out.14 [--ops a,b,c] [--polygon poly.csv | --bbox ... ] [--rounds 4]
  python -m oceanmeshstudio gui     [mesh.14] [--port 8765] [--utm 18N] [--dt 2] [--layer shoreline.shp] [--layer dem.tif@EPSG:26918]
  python -m oceanmeshstudio interp  mesh.14 dem.tif out.14 [--method ca|linear] [--N 1] [--offset 0] [--utm 18N]
  python -m oceanmeshstudio renumber mesh.14 out.14
  python -m oceanmeshstudio merge   parent.14 nest1.14 [nest2.14 ...] out.14 [--zone 3 | --zone-m 2000] [--lock 2 | --lock-m 5000] [--grade 0.15] [--smooth 6]
  python -m oceanmeshstudio patch   mesh.14 out.14 --polygon poly.csv [--mode fill|remesh|both] [--size 200] [--allow-large]
  python -m oceanmeshstudio list
  python -m oceanmeshstudio cores
  python -m oceanmeshstudio --cores 8 improve mesh.14 out.14      (any command)

Polygons are CSV or whitespace files of x y (or lon lat) rows in the mesh's own coordinates.

Author: Keith Roberts.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time

import numpy as np


def _poly(path):
    txt = open(path).read().replace(",", " ")
    vals = [list(map(float, ln.split()[:2])) for ln in txt.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    return np.array(vals)


def _params(items):
    out = {}
    for it in items or []:
        k, v = it.split("=", 1)
        try:
            out[k] = float(v) if "." in v or "e" in v.lower() else int(v)
        except ValueError:
            out[k] = {"true": True, "false": False}.get(v.lower(), v)
    return out


def _minutes(s):
    m = max(1, round(s / 60))
    return f"{m} minute{'s' if m != 1 else ''}"


def main(argv=None):
    """Run a command; an error is recorded in the session log (for `oceanmeshstudio report`) and raised again."""
    try:
        return _main(argv)
    except (KeyboardInterrupt, SystemExit):
        raise
    except FileExistsError as exc:
        import sys
        print(f"{str(exc).rsplit(' exists', 1)[0]} is there already: give another name, or --overwrite", file=sys.stderr)
        return 1
    except Exception as exc:
        from . import debuglog
        import sys
        debuglog.error("command line: " + " ".join(sys.argv[1:] if argv is None else list(argv)), exc)
        log = debuglog.session_log()
        print(f"\nSomething went wrong: {type(exc).__name__}: {exc}\n"
              f"`oceanmeshstudio report` packs a debug report to send with a description of what you were doing"
              + (f" (session log: {log})" if log else "") + ".", file=sys.stderr)
        raise


def _thresholds(a):
    from .issues import Thresholds
    more = {}
    if getattr(a, "model", "adcirc") == "schism":     # checked against the time step it is refined for
        more = {"model": "schism", "min_courant": a.cr or 0.4}
    return Thresholds(min_quality=a.min_quality, max_valence=a.max_valence, max_area_change=a.max_area_change,
                    dt=a.dt or (a.target if more else None), max_slope=a.max_slope, **more)


def _record(done, out):
    p = done.save(out)
    if p:
        print(f"wrote {p.name}: open the mesh in the viewer to see on the map what was done and what is left")


def _too_coarse(a, argv):
    """timestep --model schism: where the mesh is too coarse for the time step, and refining it there."""
    from . import changes as CH
    from .coarse import LIMIT, refine, sizes
    from .geodata import load_layer
    from .io import read_mesh, write_mesh
    cr = LIMIT if a.cr is None else a.cr
    try:
        if a.mend:
            raise ValueError("--mend removes nodes, which is for models that need a small time step: use --fix")
        mesh = read_mesh(a.mesh).oriented()
        S = sizes(mesh, cr)
        print(f"the mesh is fine enough for a time step of {S.now:.3g} s or longer, at a Courant number of at least {cr:g}")
        if not a.target:
            if a.fix:
                raise ValueError("--fix needs the time step: --target")
            return 0
        G = S.groups(a.target)
        P, n, elems = S.places(a.target, len(G))
        print(f"{n:,} places ({elems:,} elements) are too coarse for {a.target:.3g} s" + (f"; refining them adds about {S.nodes(a.target):,} nodes:" if n else ""))
        for p in P[:a.most]:
            print(f"  {p['xy'][0]:.5f}, {p['xy'][1]:.5f}: Courant number {p['courant']:.2g}, depth {p['depth']:.1f} m, longest side {p['side']:,.0f} m (at most {p['most']:,.0f} m)"
                  + (f", {p['elems']:,} elements" if p["elems"] > 1 else ""))
        if not a.fix:
            return 0
        r = refine(mesh, a.target, cr=cr, dems=[load_layer(d) for d in a.dem], say=lambda k, new, left: print(f"  round {k}: {new:,} nodes added, {left:,} elements too coarse", flush=True))
    except ValueError as e:
        print(f"not changed: {e}", file=sys.stderr)
        return 1
    print(r.info["message"])
    if not r.changed:
        return 1 if r.info["refused"] else 0
    done = CH.before(a.mesh).begin("oceanmeshstudio " + " ".join(argv), a.mesh)
    CH.add_refined(done, r, mesh, list(zip(G, P)), a.target, cr)
    write_mesh(a.fix, r.mesh, overwrite=a.overwrite, constraints=True)
    print(f"wrote {a.fix}")
    _record(done, a.fix)
    return 0


def _main(argv=None):
    from . import operators as O
    from .io import read_mesh, write_mesh
    from .issues import find_issues
    from .pipeline import DEFAULT_SEQUENCE, apply_on_region, improve

    import sys
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:                                          # plain "oceanmeshstudio": open the viewer
        argv = ["gui"]
    ap = argparse.ArgumentParser(prog="oceanmeshstudio", description="Build, check and improve coastal ocean meshes (with no command: open the viewer)")
    from . import version_text
    ap.add_argument("--version", action="version", version=f"OceanMeshStudio {version_text()}")
    ap.add_argument("--cores", type=int, metavar="N", help="processor cores to use, before the command (default: the number kept in the viewer, else all). "
                    "The answers are the same for any number")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("cores", help="time a small meshing job with 1, 2, 4, ... cores on this computer, and show how many are used")
    p.add_argument("--larger", action="store_true", help="a larger mesh, as large as suits this computer's cores and memory (4 cores or more)")

    def common(p):
        p.add_argument("--dt", type=float, help="time step (s) for the Courant check")
        p.add_argument("--max-slope", type=float, help="depth gradient limit for the slope check")
        p.add_argument("--min-quality", type=float, default=0.3)
        p.add_argument("--max-valence", type=int, default=8)
        p.add_argument("--max-area-change", type=float, default=0.5)

    def region(p):
        p.add_argument("--polygon", help="file of polygon vertices")
        p.add_argument("--bbox", nargs=4, type=float, metavar=("X0", "Y0", "X1", "Y1"))
        p.add_argument("--issues", action="store_true", help="work on clusters around detected issues")
        p.add_argument("--rings", type=int, default=2)
        p.add_argument("--overwrite", action="store_true")

    p = sub.add_parser("check", help="report issues"); p.add_argument("mesh"); common(p)
    p.add_argument("--csv", help="write every issue (category, value, location) to this CSV file")
    p = sub.add_parser("apply", help="apply one operator"); p.add_argument("mesh"); p.add_argument("out"); p.add_argument("op")
    p.add_argument("--param", action="append", help="name=value"); common(p); region(p)
    p = sub.add_parser("improve", help="hill-climbing sequence of operators"); p.add_argument("mesh"); p.add_argument("out")
    p.add_argument("--ops", help="comma separated operator names (default: the standard sequence)")
    p.add_argument("--rounds", type=int, default=4); p.add_argument("--strategy", default="first", choices=["first", "best"])
    p.add_argument("--max-patch-elems", type=int, default=50000); common(p); region(p)
    p = sub.add_parser("fix", help="Fix the obvious ones before opening the viewer: element quality, with --target the time step, with --dem what the channels carry; what needs a look is listed and left")
    p.add_argument("mesh"); p.add_argument("out", nargs="?"); common(p)
    p.add_argument("--target", type=float, help="the time step the mesh should allow, seconds: places in its way are changed, without touching the shoreline or the depths")
    p.add_argument("--model", choices=["adcirc", "schism"], default="adcirc", help="what the mesh is for: adcirc (or another explicit model) needs a Courant number below --cr; schism (or another "
                   "Eulerian-Lagrangian model) needs one above it: with --target, its time step, elements that are too coarse for it are refined")
    p.add_argument("--cr", type=float, help="with --target: largest Courant number (0.5), or with --model schism the smallest (0.4)")
    p.add_argument("--dem", action="append", default=[], help="elevation model (more than one: later ones win): channels that carry too little are matched to it, but not where it seems wrong itself")
    p.add_argument("--level", type=float, default=0.0, help="water level, metres, with --dem")
    p.add_argument("--dry-run", action="store_true", help="only list what would be done and what would be left")
    p.add_argument("--keep", type=float, default=12.0, metavar="PERCENT", help="keep a change when it is at most so likely to need review (default 12; 30: also routine ones)")
    p.add_argument("--rounds", type=int, default=4); p.add_argument("--rings", type=int, default=2); p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("gui", help="open the viewer (with no mesh: start in the Build stage)"); p.add_argument("mesh", nargs="?"); common(p)
    p.add_argument("--port", type=int, default=8765); p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--utm", "--crs", dest="utm", help="coordinate system of a planar mesh, for basemaps: utm 18N, EPSG:5070, cpp -75 38 or a .prj file"); p.add_argument("--no-browser", action="store_true")
    p.add_argument("--layer", action="append", help="line or grid file to show (append @CRS if the file has none)")
    p = sub.add_parser("app", help="open the viewer as an app does: one at a time, and it ends by itself ten minutes after its last page is closed"); p.add_argument("file", nargs="?", help="a mesh or a project to open")
    p = sub.add_parser("interp", help="depth from an elevation model"); p.add_argument("mesh"); p.add_argument("dem"); p.add_argument("out")
    p.add_argument("--method", default="linear", choices=["linear", "ca"], help="linear: bilinear (default); ca: cell averaging (OceanMesh2D GridData)"); p.add_argument("--N", type=float, default=1.0)
    p.add_argument("--offset", type=float, default=0.0, help="added to the grid values (m), e.g. a vertical datum shift")
    p.add_argument("--depths", action="store_true", help="the grid holds depths (positive down) instead of elevations")
    p.add_argument("--min-depth", type=float, default=-np.inf); p.add_argument("--max-depth", type=float, default=np.inf)
    p.add_argument("--ignore-overland", action="store_true"); p.add_argument("--fill", action="store_true")
    p.add_argument("--dem-crs", help="coordinate system of the grid if the file has none"); p.add_argument("--utm", "--crs", dest="utm", help="coordinate system of a planar mesh (utm 18N, EPSG code, cpp lon0 lat0, .prj)")
    p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("renumber", help="reverse Cuthill-McKee renumbering"); p.add_argument("mesh"); p.add_argument("out")
    p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("bc", help="make open, mainland and island boundaries (ocean where deeper than --depth)")
    p.add_argument("mesh"); p.add_argument("out"); p.add_argument("--depth", type=float, default=10.0); p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("bc-delete", help="delete boundary labels (--type, --index or --all); with none of them, list the boundaries")
    p.add_argument("mesh"); p.add_argument("out", nargs="?")
    p.add_argument("--type", choices=("open", "mainland", "island", "river", "weir", "node string"))
    p.add_argument("--index", type=int, nargs="+", help="numbers from the list"); p.add_argument("--all", action="store_true")
    p.add_argument("--weirs", action="store_true", help="with --all: the weir pairs too"); p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("rivers", help="list the river boundaries, or write fort.20 from their discharge (--flow with --start and --end)")
    p.add_argument("mesh"); p.add_argument("out", nargs="?", default="fort.20")
    p.add_argument("--flow", help="table of discharge in m3/s, positive into the mesh: year,month,day,hour,minute,second,flow... or date,flow... "
                                  "(columns in the order of the rivers unless --columns); or one number per river, separated by commas")
    p.add_argument("--columns", help="the column for each river, e.g. 2,1"); p.add_argument("--start"); p.add_argument("--end")
    p.add_argument("--step", type=float, help="time step in seconds (default: the series' own)"); p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("merge", help="merge nest meshes into a parent in order, each on top (OceanMesh2D plus, with blend zones)")
    p.add_argument("mesh", help="the parent mesh"); p.add_argument("files", nargs="+", help="nest meshes, then the output file")
    p.add_argument("--zone", "--gap", dest="zone", type=float, default=3.0, help="blend zone width in parent elements (default 3)")
    p.add_argument("--zone-m", type=float, help="blend zone width in metres (instead of --zone)")
    p.add_argument("--lock", type=float, default=2.0, help="lock distance as a multiple of the nest's largest boundary edge (default 2)")
    p.add_argument("--lock-m", type=float, help="lock distance in metres (instead of --lock)")
    p.add_argument("--grade", type=float, default=0.15, help="size gradation across the gap (default 0.15)")
    p.add_argument("--smooth", type=int, default=6, help="smoothing passes in the lock distance (default 6; 0: none)")
    p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("patch", help="fill empty space and/or remesh the elements in a polygon (Edit by hand, Patch); "
                                     "sizes from --size or the neighbouring elements")
    p.add_argument("mesh"); p.add_argument("out"); p.add_argument("--polygon", required=True, help="x y (or lon lat) rows")
    p.add_argument("--mode", choices=("fill", "remesh", "both"), default="both")
    p.add_argument("--size", type=float, help="element size in metres (default: like the neighbouring elements)")
    p.add_argument("--allow-large", action="store_true", help="allow a patch of more than 20,000 elements")
    p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("channels", help="mend channels one element wide (elements with all three nodes on the boundary): refine or delete them")
    p.add_argument("mesh"); p.add_argument("out")
    p.add_argument("--method", choices=("auto", "refine", "delete"), default="auto",
                   help="auto: refine those that join a large part of the mesh to the rest, delete the others")
    p.add_argument("--small", type=int, default=50, help="the largest piece (elements) that may go with a deleted channel")
    p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("courant", help="remove nodes until the Courant number is at most --cr for time step --dt")
    p.add_argument("mesh"); p.add_argument("out"); p.add_argument("--dt", type=float, required=True); p.add_argument("--cr", type=float, default=0.5)
    p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("project", help="convert a mesh to another coordinate system (EPSG code, utm 18N, cpp lon0 lat0, "
                                       ".prj file, geographic)")
    p.add_argument("mesh"); p.add_argument("out"); p.add_argument("--to", required=True, help="target coordinate system")
    p.add_argument("--from", dest="src", help="the mesh's coordinate system (default: geographic when it looks like it)")
    p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("fastcopy", help="make a fast copy of a slow GeoTIFF elevation model in the cache (Deflate tiles "
                                        "with overviews), used from then on whenever the file is read")
    p.add_argument("raster")
    p = sub.add_parser("report", help="pack a debug report from the recent session logs (for when something went wrong, "
                                      "also when the viewer will not start), to send with a note of what you were doing")
    p.add_argument("--out", help="where to write the zip (default: the cache folder's reports/)")
    p.add_argument("--sessions", type=int, default=3, help="how many recent sessions to include")
    p.add_argument("--note", default="", help="what you were doing when it went wrong")
    p = sub.add_parser("build", help="make the mesh of a saved project (.om2c) without the viewer: domain, sizes, mesh, depths and boundaries")
    p.add_argument("project"); p.add_argument("out", nargs="?", help="mesh file (default: the mesh's name, beside the project)")
    p.add_argument("--set", action="append", default=[], metavar="NEST.KEY=VALUE", dest="settings",
                   help="change a setting for this run: harbor.h0=30, 2.max_el=500, all.g=0.15; for the generation itmax=60, quality=0.9, clean=no, even=no, start=random, lines=apart, lost=0.7")
    p.add_argument("--scale", type=float, help="multiply every element size (0.5: twice as fine)")
    p.add_argument("--estimate", action="store_true", help="only say about how many nodes it will have")
    p.add_argument("--fix", action="store_true", help="then fix the obvious ones, as the fix command does: quality, the channels against the project's elevation models, and with --target the time step")
    p.add_argument("--target", type=float, help="with --fix: the time step the mesh should allow, seconds")
    p.add_argument("--model", choices=["adcirc", "schism"], default="adcirc", help="with --fix and --target: schism refines what is too coarse for the time step, as the fix command does")
    p.add_argument("--no-depths", action="store_true"); p.add_argument("--no-boundaries", action="store_true"); p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("transect", help="a section along a line: elevation model against mesh, element sizes and flow area, as a table")
    p.add_argument("mesh"); p.add_argument("out", help="table to write (.csv)")
    p.add_argument("--line", required=True, help='the points of the line in the mesh\'s coordinates, in quotes: "-60.02,35.01 -59.98,35.01"')
    p.add_argument("--dem", action="append", default=[], help="elevation model (more than one: later ones win)")
    p.add_argument("--level", type=float, default=0.0, help="water level for the flow area, metres"); p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("heights", help="give weir crests, or nodes along a ridge, the heights of surveyed points (an xyz file)")
    p.add_argument("mesh"); p.add_argument("points", help="x, y and height on every line (.xyz, .txt, .csv)"); p.add_argument("out", help="mesh file to write")
    p.add_argument("--to", choices=["weirs", "lines", "nodes"], default="weirs", help="weir crests (default), nodes on kept lines, or every node near the points")
    p.add_argument("--within", type=float, default=30.0, help="farthest from the line of the points, metres"); p.add_argument("--take", choices=["at", "mean", "highest", "lowest"], default="at", help="the height at each node, or of its stretch")
    p.add_argument("--crs", help="the points' coordinate system, e.g. EPSG:26915 (default longitude and latitude)"); p.add_argument("--units", choices=["m", "ft", "usft"], default="m", help="metres, feet, US survey feet")
    p.add_argument("--down", action="store_true", help="the values are depths"); p.add_argument("--add", type=float, default=0.0, help="metres to add, such as a change of datum")
    p.add_argument("--clear", type=float, help="hold crests at least this far above the ground, metres"); p.add_argument("--gap", type=float, help="do not join points farther apart than this, metres")
    p.add_argument("--dry", action="store_true", help="only say what it would do"); p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("conveyance", help="cross-sections of the channels: how much of their flow the mesh keeps, against an elevation model")
    p.add_argument("mesh"); p.add_argument("out", nargs="?", help="table (.csv) or lines (.geojson, .shp) to write")
    p.add_argument("--dem", action="append", required=True, help="elevation model (more than one: later ones win)")
    p.add_argument("--lines", help="lines that follow the channels: sections go square across them (without it the channels are found)")
    p.add_argument("--box", type=float, nargs=4, metavar=("W", "S", "E", "N"), help="stay in this box"); p.add_argument("--level", type=float, default=0.0, help="water level, metres")
    p.add_argument("--widest", type=float, default=2000.0, help="banks farther apart than this make no channel, metres"); p.add_argument("--limit", type=float, default=20.0, help="list losses above this, percent")
    p.add_argument("--fix", metavar="OUT", help="make the mesh carry the flagged channels, by depths and, where they are not enough, added nodes, and write it here")
    p.add_argument("--open", action="store_true", help="lay an open channel over the elevation model where it seems wrong (dry ground, or almost, across a channel) before anything else")
    p.add_argument("--deepest", type=float, default=1.25, help="with --fix: no node deeper than this many times the channel's deepest point"); p.add_argument("--flow", type=float, default=0.7, help="with --fix: 0 follows the elevation model's bed as closely as the elements can, 1 matches the flow (default 0.7)"); p.add_argument("--depths-only", action="store_true", help="with --fix: add no nodes")
    p.add_argument("--step", type=float, help="with --fix: the time step (s) that new nodes must allow (default: what the mesh allows now; 0: any)")
    p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("timestep", help="the largest time step the mesh allows, and the places that hold it down")
    p.add_argument("mesh"); p.add_argument("--cr", type=float, help="largest Courant number (0.5), or with --model schism the smallest (0.4)"); p.add_argument("--target", type=float, help="the time step wanted, seconds")
    p.add_argument("--model", choices=["adcirc", "schism"], default="adcirc", help="schism (or another Eulerian-Lagrangian model): list the places too coarse for the time step --target, and with --fix refine them")
    p.add_argument("--dem", action="append", default=[], help="with --model schism --fix: elevation model that new nodes take their depth from (more than one: later ones win)")
    p.add_argument("--most", type=int, default=10, help="places to list")
    p.add_argument("--fix", metavar="OUT", help="change every place in the way of the target as little as possible, and nothing else, and write the mesh here")
    p.add_argument("--by", type=lambda v: v.split(","), default=["move", "flip", "remove"], help="with --fix: what may be done, of move,flip,remove,bed; the bed only for what the others leave (default move,flip,remove)")
    p.add_argument("--shallower", type=float, default=20.0, help="with --fix: percent of its depth that a node may be made shallower"); p.add_argument("--quality", type=float, default=0.3, help="with --fix: no element is made worse than this")
    p.add_argument("--keep-shoreline", action="store_true", help="with --fix: remove no nodes on a shoreline")
    p.add_argument("--mend", metavar="OUT", help="remove a node on every short edge to reach the target, and write the mesh here"); p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("quality", help="write a quality report of a mesh: one page with its numbers, pictures, checks and channels")
    p.add_argument("mesh"); p.add_argument("out", help="page to write (.html)"); p.add_argument("--dem", action="append", default=[], help="elevation model, to compare the channels with")
    p.add_argument("--title"); p.add_argument("--by", default="", help="who prepared it"); p.add_argument("--note", default=""); p.add_argument("--draft", action="store_true", help="mark it as a draft")
    p.add_argument("--cr", type=float, default=0.5, help="largest Courant number, for the time step"); p.add_argument("--dt", type=float, help="time step (s) for the Courant check"); p.add_argument("--overwrite", action="store_true")
    p.add_argument("--model", choices=["adcirc", "schism"], default="adcirc", help="schism: a Courant number of at least 0.4 is asked for, instead of at most --cr")
    p = sub.add_parser("recover", help="list the copies of unsaved work, or write the mesh of one to a file (for when the viewer will not start)")
    p.add_argument("number", nargs="?", type=int, help="which one, as listed (1: the newest)"); p.add_argument("out", nargs="?", help="mesh file to write")
    p.add_argument("--overwrite", action="store_true")
    p = sub.add_parser("sample", help="write the sample harbor's files: shoreline, waterline, levee, elevation model and project (a small made-up place) to a folder")
    p.add_argument("folder", nargs="?", help="where (default: 'OceanMeshStudio sample' in your home folder); a changed file there is never replaced")
    sub.add_parser("list", help="list operators and issue categories")
    a = ap.parse_args(argv)
    from . import parallel
    if a.cores is not None:
        if a.cores < 0:
            ap.error("--cores must be 1 or more (0: all)")
        parallel.set_cores(a.cores)
    if a.cmd == "app":
        from .app import start
        return start(a.file)
    if a.cmd == "build":
        from .headless import ProjectError, build_project
        bad = [s for s in a.settings if "=" not in s]
        if bad:
            ap.error(f"--set {bad[0]}: write it as harbor.h0=30")
        if a.target is not None and not a.fix:
            ap.error("build: --target goes with --fix")
        if a.model != "adcirc" and a.target is None:
            ap.error("build: --model goes with --fix and --target, the model's time step")
        try:
            build_project(a.project, a.out, dict(s.split("=", 1) for s in a.settings), scale=a.scale, depths=not a.no_depths, boundaries=not a.no_boundaries,
                          overwrite=a.overwrite, estimate=a.estimate, fix=a.fix, target=a.target, model=a.model, command="oceanmeshstudio " + " ".join(argv), say=lambda m: print(m, flush=True))
        except (ProjectError, OSError, ValueError) as e:
            print(f"not built: {e}", file=sys.stderr)
            return 1
        return 0
    if a.cmd == "transect":
        from .geodata import load_layer
        from .transect import transect
        try:
            line = [[float(v) for v in q.split(",")] for q in a.line.split()]
            if len(line) < 2 or any(len(q) != 2 for q in line):
                raise ValueError
        except ValueError:
            ap.error('--line: give two or more points in quotes, as in "-60.02,35.01 -59.98,35.01"')
        T = transect(read_mesh(a.mesh).oriented(), line, [load_layer(d) for d in a.dem], a.level)
        T.write(a.out, overwrite=a.overwrite)
        print(f"{T.corners[-1]:,.0f} m, {len(T.element):,} elements crossed, {T.h.min() if len(T.h) else 0:,.0f} to {T.h.max() if len(T.h) else 0:,.0f} m")
        print(f"flow area below {a.level:g} m: mesh {T.area_mesh:,.0f} m2" + (f", elevation model {T.area_model:,.0f} m2" if a.dem else "")
              + (f" ({T.change:+.1f}%)" if T.change is not None and a.dem else "") + (f"; {T.area_outside:,.0f} m2 of the model's lie outside the mesh" if T.area_outside else ""))
        print(f"wrote {a.out}")
        return 0
    if a.cmd == "heights":
        from .heights import read_xyz, set_heights
        try:
            r = set_heights(read_mesh(a.mesh).oriented(), read_xyz(a.points), a.to, crs=a.crs, within=a.within, take=a.take, gap=a.gap, units=a.units, down=a.down, add=a.add, clear=a.clear, dry=a.dry)
            print(r.info["message"])
            if not a.dry:
                write_mesh(a.out, r.mesh, overwrite=a.overwrite, constraints=True)
                print(f"wrote {a.out}")
        except (OSError, ValueError) as e:
            print(f"not set: {e}", file=sys.stderr)
            return 1
        return 0
    if a.cmd == "conveyance":
        from . import conveyance as CV
        from .geodata import load_layer
        try:
            mesh, dems = read_mesh(a.mesh).oriented(), [load_layer(d) for d in a.dem]
            how = dict(box=a.box, lines=load_layer(a.lines).parts if a.lines else None, level=a.level, widest=a.widest)
            C = CV.check(mesh, dems, **how)
            if a.open and C.doubts:
                print(f"opened the channel in the elevation model at {len(C.doubts)} place{'s' if len(C.doubts) != 1 else ''}:")
                for d in C.doubts:
                    print(f"  at {d.at[0]:.5f}, {d.at[1]:.5f}: {d.words()}; now {d.width:,.0f} m wide and {d.depth:.1f} m deep")
                cuts = [d.cut() for d in C.doubts]
                dems = CV.corrected(dems, cuts)
                if mesh.depth is not None and np.any(mesh.depth):
                    mesh, _ = CV.lay(mesh, cuts)
                C = CV.check(mesh, dems, **how)
        except ValueError as e:
            print(f"not checked: {e}", file=sys.stderr)
            return 1
        print(CV.summary(C, a.limit))
        for k in C.worst(a.limit)[:20]:
            x, y = (C.a[k] + C.b[k]) / 2
            print(f"  {C.change[k]:+4.0f}%  at {x:.5f}, {y:.5f}: {C.width[k]:,.0f} m wide, {C.across[k]:.1f} elements across, deepest {C.deep_model[k]:.1f} m, in the mesh {C.deep_mesh[k]:.1f} m")
        for d in C.doubts:
            print(f"  the elevation model seems wrong at {d.at[0]:.5f}, {d.at[1]:.5f}: {d.words()}")
        if a.out:
            print(f"wrote {C.write(a.out, overwrite=a.overwrite)}")
        if a.fix:
            from . import changes as CH
            from .carry import carry
            try:
                r = carry(mesh, dems, C, limit=a.limit, flow=a.flow, deepest=a.deepest, add=not a.depths_only, step=a.step, **how)
            except ValueError as e:
                print(f"not matched: {e}", file=sys.stderr)
                return 1
            print(r.info["message"])
            for q in r.info["left"][:20]:
                print(f"  {q['change']:+4.0f}%  left at {q['at'][0]:.5f}, {q['at'][1]:.5f}: {q['why']}")
            done = CH.before(a.mesh).begin("oceanmeshstudio " + " ".join(argv), a.mesh)
            CH.add_channels(done, r, dems, a.limit, [(q["at"], f"the mesh {CH.against(q['change'])}", q["why"]) for q in r.info["left"]], a.dem)
            write_mesh(a.fix, r.mesh, overwrite=a.overwrite, constraints=True)
            print(f"wrote {a.fix}")
            _record(done, a.fix)
        return 0
    if a.cmd == "timestep":
        from .timestep import steps
        if a.model == "schism":
            return _too_coarse(a, argv)
        a.cr = 0.5 if a.cr is None else a.cr
        try:
            mesh = read_mesh(a.mesh).oriented()
            S = steps(mesh, a.cr)
        except ValueError as e:
            print(f"not known: {e}", file=sys.stderr)
            return 1
        t = a.target or S.suggest()
        P, n, nodes = S.places(t, a.most)
        print(f"the mesh allows {S.now:.3g} s at a Courant number of {a.cr:g}")
        print("nodes to fix for a larger time step: " + ", ".join(f"{t:.3g} s: {n:,}" for t, n in S.table(a.target)[1:]))
        print(f"{n:,} places ({nodes:,} nodes) stand in the way of {t:.3g} s" + (":" if P else ""))
        for p in P:
            print(f"  node {p['node'] + 1:,}: {p['limit']:.3g} s, depth {p['depth']:.1f} m, shortest edge {p['edge']:.1f} m (needs {p['needs']:.1f} m)" + (f", {p['nodes']} nodes" if p["nodes"] > 1 else ""))
        if a.fix:
            from . import changes as CH
            from .stepfix import fix_all
            by = set(a.by)
            try:
                r = fix_all(mesh, t, cr=a.cr, move="move" in by, flip="flip" in by, remove="remove" in by, bed="bed" in by, quality=a.quality, coast=not a.keep_shoreline, most=a.shallower)
            except ValueError as e:
                print(f"not changed: {e}", file=sys.stderr)
                return 1
            done = CH.before(a.mesh).begin("oceanmeshstudio " + " ".join(argv), a.mesh)
            CH.add_steps(done, r, t, a.cr)
            print(r.info["message"])
            for q in r.info["left"][:20]:
                print(f"  {q['limit']:.3g} s  left at {q['at'][0]:.5f}, {q['at'][1]:.5f}: {q['why']}")
            if not r.changed:
                return 1
            write_mesh(a.fix, r.mesh, overwrite=a.overwrite, constraints=True)
            print(f"wrote {a.fix}")
            _record(done, a.fix)
            return 0
        if a.mend:
            from .timestep import mend
            r = mend(mesh, t, a.cr)
            print(r.info["message"])
            if not r.changed:
                return 1
            write_mesh(a.mend, r.mesh, overwrite=a.overwrite, constraints=True)
            print(f"wrote {a.mend}")
        return 0
    if a.cmd == "quality":
        from .geodata import load_layer
        from .issues import Thresholds
        from .quality_report import write
        try:
            out = write(read_mesh(a.mesh).oriented(), a.out, overwrite=a.overwrite, title=a.title, by=a.by, note=a.note, draft=a.draft, dems=[load_layer(d) for d in a.dem], cr=a.cr,
                        thresholds=Thresholds(dt=a.dt, model=a.model) if a.dt or a.model != "adcirc" else None, file=a.mesh)
        except (FileExistsError, ValueError) as e:
            print(f"not written: {e}", file=sys.stderr)
            return 1
        print(f"wrote {out}")
        return 0
    if a.cmd == "recover":
        from pathlib import Path
        from . import recovery as RC
        work = RC.ended()
        if a.number is None:
            for k, r in enumerate(work, 1):
                print(f"{k}  {RC.describe(r)}")
            print("Start the viewer to restore one, or write its mesh:  oceanmeshstudio recover 1 mesh.14" if work else "There is no unsaved work.")
            return 0
        if not 1 <= a.number <= len(work):
            ap.error(f"there is no copy {a.number}: {len(work)} listed")
        if not a.out:
            ap.error("give the mesh file to write, for example mesh.14")
        d = Path(work[a.number - 1]["path"])
        m = json.loads(d.read_text(encoding="utf-8")).get("mesh")
        if not m:
            print("That copy holds no mesh, only nests and layers: restore it in the viewer.")
            return 1
        mesh = RC.read_mesh_copy(d.parent / m["file"])
        write_mesh(a.out, mesh, overwrite=a.overwrite, constraints=True)
        print(f"wrote {a.out} ({mesh.n_nodes:,} nodes); the copy is kept")
        return 0
    if a.cmd == "sample":
        from .sample import plan, write
        r = write(a.folder, project=True)
        print(f"Sample harbor (a made-up place) in {r['folder']}:\n  {r['shoreline']}\n  {r['waterline']}  (the shoreline as a line, to keep as element edges)\n  {r['levee']}\n  {r['elevation']}\n  {r['project']}  (the project: open it in the viewer, or build it here)")
        print("Nests: " + "; ".join(f"{n['name']}, h0 {n['h0']:g} m, largest {n['max_el']:g} m, land up to {n['floodplain']:g} m" for n in plan()))
        return 0
    if a.cmd == "cores":
        from .speed import compare, larger
        print(f"{parallel.cores()} of {parallel.available()} cores are used (--cores N, the viewer's Settings and help menu or OCEANMESHSTUDIO_CORES change it)")
        big = larger() if a.larger else None
        if big:
            print(f"The larger test: about {big['expect']:,} nodes, for {big['cores']} cores and {big['memory'] / 1e9:.0f} GB of memory. It takes about {_minutes(big['seconds'])}.", flush=True)
            runs = compare(nodes=big["nodes"], progress=lambda t: print(f"  trying {t}", file=sys.stderr, flush=True))
        else:
            if a.larger:
                print("The larger test needs 4 cores and 4 GB of memory, or more. This is the standard one.", flush=True)
            runs = compare()
        print("cores   seconds   times as fast   same mesh")
        for r in runs:
            print(f"{r['cores']:5d}{r['seconds']:10.2f}{runs[0]['seconds'] / r['seconds']:16.2f}   {'yes' if r['same'] else 'NO'}")
        more = None if a.larger else larger(runs)
        if more:
            print(f"This computer can do a larger test, which shows better what its {more['cores']} cores bring: about {more['expect']:,} nodes, about {_minutes(more['seconds'])}.\n"
                  "  oceanmeshstudio cores --larger")
        return 0 if all(r["same"] for r in runs) else 1

    if a.cmd == "report":
        from . import debuglog
        out = debuglog.report_from_logs(a.out, a.sessions, a.note)
        print(f"Debug report written to {out}\n(it holds the session logs: actions, settings, layer names, file paths, messages "
              "and errors; no data files and no mesh)")
        return 0

    if a.cmd == "fastcopy":
        from . import geodata as G
        from . import progress
        t0 = time.time()
        L = G.load_layer(a.raster)
        if getattr(L, "_fast", None):
            print(f"{a.raster} already has a fast copy: {L._fast}"); return 0
        if getattr(L, "_tiff", None) is None:
            print("a fast copy can be made of a GeoTIFF read by the built-in reader only"); return 1
        need, free = G.fast_copy_estimate(L)
        print(f"{L.width:,} x {L.height:,} cells; the copy needs about {need / 1e9:.1f} GB"
              + (f" ({free / 1e9:.1f} GB free)" if free is not None else ""))
        if free is not None and free < need * 1.1:
            print("not enough disk space in the cache folder (set OCEANMESHSTUDIO_CACHE to use another)"); return 1
        import threading
        stop = threading.Event()

        def report():
            while not stop.wait(5.0):
                s = progress.snapshot()
                eta = f", about {progress.clock(s['eta_s'])} left" if s["eta_s"] is not None else ""
                print(f"  {s['stage']}: {s['done']:,} of {s['total'] or 0:,} ({progress.clock(time.time() - t0)} elapsed{eta})",
                      flush=True)
        th = threading.Thread(target=report, daemon=True)
        token = progress.start("fastcopy")
        th.start()
        try:
            dest = G.fast_copy(L)
        finally:
            stop.set()
            progress.finish(token)
        import os
        print(f"wrote {dest} ({os.path.getsize(dest) / 1e9:.2f} GB) in {progress.clock(time.time() - t0)}")
        return 0

    if a.cmd == "list":
        from .issues import CATEGORY_INFO
        print("Operators:")
        for k, (fn, label, d) in O.OPERATORS.items():
            print(f"  {k:22s} {label}  {d if d else ''}")
        print("Issue categories:")
        for k, (sev, label) in CATEGORY_INFO.items():
            print(f"  {k:22s} {sev:8s} {label}")
        return 0

    if a.cmd == "project":
        from .crs import CRS
        from .meshops import reproject
        t0 = time.time()
        mesh = read_mesh(a.mesh)
        src = CRS.parse(a.src) if a.src else (CRS.geographic() if mesh.geographic else None)
        if src is None:
            print("the mesh is planar: give its coordinate system with --from"); return 1
        dst = CRS.parse(a.to)
        out = reproject(mesh, src, dst).oriented()
        write_mesh(a.out, out, overwrite=a.overwrite, constraints=True)
        print(f"{mesh.n_nodes:,} nodes from {src.label} to {dst.label}; wrote {a.out} ({time.time() - t0:.1f} s)")
        return 0

    if a.cmd == "fix":
        if a.model == "schism" and not a.target:
            ap.error("fix: --model schism needs --target, the model's time step in seconds")
        from . import changes as CH
        from . import obvious as OB
        from .geodata import load_layer
        if a.out is None and not a.dry_run:
            ap.error("fix: say where to write the mesh, or use --dry-run")
        t0 = time.time()
        th = _thresholds(a)
        try:
            mesh = read_mesh(a.mesh).oriented()
            done = CH.before(a.mesh).begin("oceanmeshstudio " + " ".join(argv), a.mesh)
            print(f"{a.mesh}: {mesh.n_nodes:,} nodes, {mesh.n_elems:,} elements, {OB.issues(mesh, th)}", flush=True)
            mesh, done = OB.fix(mesh, target=a.target, dems=[load_layer(d) for d in a.dem], cr=a.cr, model=a.model, level=a.level, keep=max(a.keep, 0.1) / 100, rounds=a.rounds, rings=a.rings, thresholds=th,
                                done=done, files=a.dem, say=lambda m: print(m, flush=True))
        except ValueError as e:
            print(f"not fixed: {e}", file=sys.stderr)
            return 1
        OB.tell(done, 50 if a.dry_run else 20, a.dry_run)
        print(f"now: {mesh.n_nodes:,} nodes, {mesh.n_elems:,} elements, {OB.issues(mesh, th)}")
        if a.dry_run:
            print(f"nothing written: this was a dry run ({time.time() - t0:.1f} s)")
            return 0
        write_mesh(a.out, mesh, overwrite=a.overwrite, constraints=True)
        print(f"wrote {a.out} ({time.time() - t0:.1f} s)")
        _record(done, a.out)
        return 0

    if a.cmd == "channels":
        from .channels import fix_mesh
        out, info = fix_mesh(read_mesh(a.mesh).oriented(), a.method, a.small)
        print(info["message"])
        if not (info["refined"] or info["deleted"]):
            return 1
        write_mesh(a.out, out, overwrite=a.overwrite, constraints=True)
        print(f"wrote {a.out}")
        return 0

    if a.cmd == "patch":
        from .meshops import patch
        t0 = time.time()
        mesh = read_mesh(a.mesh).oriented()
        r = patch(mesh, _poly(a.polygon), mode=a.mode, size=a.size, allow_large=a.allow_large)
        if r.info.get("large"):
            print(f"this patch is large (about {r.info['large']:,} elements): add --allow-large, or use generation or a nest"); return 1
        if not r.changed:
            print(r.info.get("message") or "nothing changed"); return 1
        write_mesh(a.out, r.mesh, overwrite=a.overwrite, constraints=True)
        print(f"{r.info.get('message')}; wrote {a.out} ({time.time() - t0:.1f} s)")
        return 0

    if a.cmd == "bc-delete":
        from .boundary import delete_strings, list_strings
        mesh = read_mesh(a.mesh)
        if not (a.type or a.index or a.all):
            for r in list_strings(mesh):
                print(f"{r['index']:>6}  {r['type']:<12} {r['nodes']:>8,} nodes  {r['length'] / 1000:,.2f} km")
            return 0
        if not a.out:
            print("give the output file"); return 2
        out, gone = delete_strings(mesh, "all" if a.all else a.type or a.index, weirs=a.weirs)
        write_mesh(a.out, out, overwrite=a.overwrite, constraints=True)
        print("deleted " + (", ".join(f"{n} {t}" for t, n in gone.items()) or "nothing") + f"; wrote {a.out}")
        return 0

    if a.cmd == "rivers":
        from pathlib import Path
        from . import rivers as RV
        from .boundary import list_strings
        mesh = read_mesh(a.mesh)
        idx = RV.river_boundaries(mesh)
        if not a.flow:
            rows = list_strings(mesh)
            for k, i in enumerate(idx):
                print(f"river {k + 1}: {rows[i]['nodes']:,} nodes, {rows[i]['length'] / 1000:,.2f} km, type {rows[i]['ibtype']}")
            print(f"{len(idx)} rivers" if idx else "no river boundaries (types 2, 12, 22, 32, 52)")
            return 0
        if not (a.start and a.end):
            print("give --start and --end of the run"); return 2
        try:
            if Path(a.flow).expanduser().exists():
                r = RV.read_series(Path(a.flow).expanduser())
                cols = [int(c) - 1 for c in a.columns.split(",")] if a.columns else list(range(r["q"].shape[1]))
                if len(cols) != len(idx) or min(cols) < 0 or max(cols) >= r["q"].shape[1]:
                    print(f"the mesh has {len(idx)} rivers and the table {r['q'].shape[1]} columns: match them with --columns"); return 2
                flows = [RV.make_flow(r["q"][:, c], r["times"], r["names"][c] if not r["names"][c].startswith("column ") else "") for c in cols]
            else:
                q = [float(v) for v in a.flow.split(",")]
                if len(q) != len(idx):
                    print(f"the mesh has {len(idx)} rivers: give {len(idx)} numbers"); return 2
                flows = [RV.make_flow(v) for v in q]
            T = RV.flux_table(RV.set_flow(mesh, dict(zip(idx, flows))), a.start, a.end, a.step)
            RV.write_fort20(a.out, T, overwrite=a.overwrite)
        except (ValueError, OSError) as e:
            print(e); return 2
        print(f"wrote {a.out}: {len(T['times']):,} times every {RV.duration(T['step'])}; " + "; ".join(T["notes"]) + "; fort.15 needs NFFR 0")
        return 0

    if a.cmd in ("bc", "merge", "courant"):
        t0 = time.time()
        mesh = read_mesh(a.mesh).oriented()
        if a.cmd == "bc":
            from .boundary import make_bc
            out, cnt = make_bc(mesh, depth=a.depth)
            print(", ".join(f"{v} {k}" for k, v in cnt.items()))
        elif a.cmd == "merge":
            from .meshops import merge_all
            if len(a.files) < 2:
                print("give at least one nest mesh and the output file"); return 2
            a.out = a.files[-1]
            opts = {"gap": a.zone, "width_m": a.zone_m, "lock": a.lock, "lock_m": a.lock_m, "grade": a.grade, "smooth": a.smooth}
            out, steps = merge_all(mesh, [(read_mesh(f).oriented(), opts) for f in a.files[:-1]])
            for f, s in zip(a.files[:-1], steps):
                print(f"{f}: {s.get('message')}")
        else:
            from .meshops import bound_courant
            r = bound_courant(mesh, a.dt, a.cr)
            print(f"{r.changed:,} edges collapsed: {mesh.n_nodes:,} -> {r.mesh.n_nodes:,} nodes"); out = r.mesh
        write_mesh(a.out, out, overwrite=a.overwrite, constraints=True)
        print(f"wrote {a.out} ({time.time() - t0:.1f} s)")
        return 0

    if a.cmd in ("interp", "renumber"):
        t0 = time.time()
        mesh = read_mesh(a.mesh).oriented()
        if a.cmd == "renumber":
            out, _, _, info = O.renumber(mesh)
            print(f"bandwidth {info['bandwidth_before']:,} -> {info['bandwidth_after']:,}")
        else:
            from .crs import CRS
            from .geodata import interp_depth, load_layer
            dem = load_layer(a.dem, a.dem_crs)
            print("; ".join(dem.notes))
            mc = CRS.geographic() if mesh.geographic else (CRS.parse(a.utm) if a.utm else None)
            if mc is None:
                print("the mesh is planar: give its UTM zone with --utm"); return 1
            out, info = interp_depth(mesh, dem, mc, None, a.method, a.N, not a.depths, a.offset, a.min_depth, a.max_depth,
                                     a.ignore_overland, "inside" if a.fill else "ignore")
            print(info)
        write_mesh(a.out, out, overwrite=a.overwrite, constraints=True)
        print(f"wrote {a.out} ({time.time() - t0:.1f} s)")
        return 0

    th = _thresholds(a)
    if a.cmd == "gui":
        from .gui.server import serve
        serve(a.mesh, a.port, a.host, a.utm, a.dt, not a.no_browser, th, layers=a.layer or ())
        return 0

    t0 = time.time()
    mesh = read_mesh(a.mesh).oriented()
    print(f"{a.mesh}: {mesh.n_nodes:,} nodes, {mesh.n_elems:,} elements ({time.time() - t0:.1f} s)")
    if a.cmd == "check":
        rep = find_issues(mesh, th)
        print(rep)
        if a.csv:
            with open(a.csv, "w", newline="") as fh:
                w = csv.DictWriter(fh, ["category", "severity", "kind", "index", "value", "x", "y"])
                w.writeheader()
                for r in rep.to_records(mesh):
                    r["index"] += 1                    # one-based like the file
                    w.writerow(r)
            print(f"wrote {a.csv}")
        return 0

    poly = _poly(a.polygon) if a.polygon else None
    if a.cmd == "apply":
        params = {**O.OPERATORS[a.op][2], **_params(a.param)}
        if poly is None and a.bbox is None and not a.issues:
            r = O.apply(mesh, a.op, **params)
            out, changed = r.mesh, r.changed
        else:
            from .patch import select_elements
            if a.issues:
                rep = find_issues(mesh, th)
                mask = select_elements(mesh, elements=rep.element_mask(mesh), rings=a.rings)
            else:
                mask = select_elements(mesh, polygon=poly, bbox=a.bbox, rings=a.rings)
            out, changed = apply_on_region(mesh, a.op, mask, params)
        print(f"{a.op}: {changed:,} changes")
    else:
        ops = a.ops.split(",") if a.ops else list(DEFAULT_SEQUENCE)
        kw = dict(polygon=poly, bbox=a.bbox) if (poly is not None or a.bbox is not None) else {}
        res = improve(mesh, ops, rings=a.rings, thresholds=th, max_rounds=a.rounds, strategy=a.strategy,
                      max_patch_elems=a.max_patch_elems, log=print, **kw)
        print(res.summary())
        out = res.mesh
    write_mesh(a.out, out, overwrite=a.overwrite, constraints=True)
    print(f"wrote {a.out} ({time.time() - t0:.1f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
