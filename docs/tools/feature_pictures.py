"""Retakes the pictures of the ocean-to-harbor mesh, the whole globe and nest smoothness for the front page and the guide.

    python docs/tools/feature_pictures.py GSHHS_f_L1.shp etopo2.tif [ocean] [nests] [panel] [--also GSHHS_f_L6.shp]

    python docs/tools/feature_pictures.py sample                 (the floodplain and the channels of the sample harbor: no data needed)
    python docs/tools/feature_pictures.py constraints            (the constraint step, with lines that share nodes: no data needed)
    python docs/tools/feature_pictures.py shoreline              (New York's shoreline checked for meshing: no data needed)

The shoreline is GSHHS at full resolution (Wessel and Smith; levels 1 and 5 or 6, so that Antarctica is there), the depths are ETOPO2 (NOAA,
public domain) or any elevation model of the whole globe.  Needs Pillow, node, Playwright and Chrome (PLAYWRIGHT and CHROME name
them where they are not in the usual place).  Every panel is a mesh made by the tool, with nothing touched up, and drawn by its viewer.

Author: Keith Roberts.
"""
import json
import os
import subprocess
import sys
import tempfile
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from oceanmeshstudio import geodata as G                                    # noqa: E402
from oceanmeshstudio import channels as CH                                  # noqa: E402
from oceanmeshstudio import globe as GL                                     # noqa: E402
from oceanmeshstudio import operators as O                                  # noqa: E402
from oceanmeshstudio import quality as Q                                    # noqa: E402
from oceanmeshstudio import regular as RG                                   # noqa: E402
from oceanmeshstudio.crs import CRS                                         # noqa: E402
from oceanmeshstudio.domain import Nest                                     # noqa: E402
from oceanmeshstudio.edgefx import SizeOptions, build_size                  # noqa: E402
from oceanmeshstudio.gui.server import State, make_handler                  # noqa: E402
from oceanmeshstudio.issues import find_issues                              # noqa: E402
from oceanmeshstudio.meshgen import generate                                # noqa: E402
from oceanmeshstudio.pipeline import improve, mend_worst                                # noqa: E402

DOCS = HERE.parent


def mesh_of(nests, itmax=100, rounds=200, start="front"):
    """Generated, channels one element wide refined or taken out, connections evened out, the worst elements mended, cleaned."""
    D = GL.make_domain(nests, need_dem=any(n.size.needs_dem() for n in nests))
    S = build_size(D)
    m = generate(D, S, itmax=itmax, init=start, qual_tol=0.99, max_nodes=10 ** 9)
    m = improve(CH.fix_mesh(m)[0]).mesh
    m = RG.finish(m, D, S, rounds, short=RG.SHORT if start == "front" else 0.0)[0]
    if start == "front":
        m = mend_worst(m)
    for _ in range(2):
        m = improve(O.apply(m, "delete_poor_boundary", min_quality=0.35).mesh).mesh
    q = Q.element_quality(m)
    inner = ~m.boundary_nodes
    facts = {"nodes": m.n_nodes, "elements": m.n_elems, "mean": float(q.mean()), "low": float(q.mean() - 3 * q.std()), "worst": float(q.min()),
             "six": float((m.valence[inner] == 6).mean()), "issues": {k: v for k, v in find_issues(m).counts().items() if v}}
    print(facts, flush=True)
    return m, facts


def shoot(mesh, views, size, outline=None, density=1.5, finer=5 / 3):
    """Pictures of a mesh: views are {projection, box (longitude/latitude, or None: all), range (metres)}.  They are
    drawn `finer` times as large as wanted and scaled down, which shows smaller elements and smooths the lines."""
    s = State(mesh, None)
    s._hook() if hasattr(s, "_hook") else None
    if outline is not None:
        s._register_layer(G.LineLayer("nest", "", G.CRS.geographic(), [np.vstack([outline, outline[:1]])], [True]), role="domain")
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(s))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    out = []
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([os.environ.get("NODE", "node"), str(HERE / "feature_pictures.js"), f"http://127.0.0.1:{httpd.server_address[1]}/", tmp,
                        json.dumps({"views": views, "size": size, "density": density * finer})], check=True)
        for i in range(len(views)):
            p = Image.open(Path(tmp) / f"{i}.png").convert("RGB")
            out.append(p.resize((round(size[0] * density), round(size[1] * density)), Image.LANCZOS))
    httpd.shutdown()
    return out


def font(size, bold=False):
    for f in ("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf", "Arial.ttf"):
        try:
            return ImageFont.truetype(f, size)
        except OSError:
            pass
    return ImageFont.load_default()


def panels(rows, path, gap=20, top=66):
    """Rows of (picture, title, note)."""
    w = max(sum(p.width for p, _, _ in r) + gap * (len(r) + 1) for r in rows)
    h = sum(r[0][0].height + top + gap for r in rows)
    im = Image.new("RGB", (w, h), "white")
    d, y = ImageDraw.Draw(im), 0
    for r in rows:
        x = gap
        for p, a, b in r:
            d.text((x, y + 8), a, "#17324a", font(25, True))
            d.text((x, y + 38), b, "#4a5866", font(18))
            im.paste(p, (x, y + top))
            d.rectangle((x, y + top, x + p.width - 1, y + top + p.height - 1), outline="#9aa7b3")
            x += p.width + gap
        y += r[0][0].height + top + gap
    im.save(path, optimize=True)
    print(path, im.size, f"{Path(path).stat().st_size / 1e6:.1f} MB")


BOX = lambda w, e, s, n: np.array([[w, s], [e, s], [e, n], [w, n]], float)


def ocean_nests(land, dem):
    """The world ocean with finer nests down to New York Harbor."""
    z = lambda **a: SizeOptions(**a)
    N = [Nest("world ocean", globe=True, shorelines=[land], h0=45e3, narrow=1.5, dems=[dem], size=z(dis=0.22, slp=10, max_el=330e3, g=0.18)),
         Nest("north-west Atlantic", outline=[np.array([[-82.5, 24.5], [-60, 24.5], [-57, 44], [-62, 47.5], [-72, 47.5], [-82.5, 33.0]])], shorelines=[land],
              h0=10e3, narrow=1.5, dems=[dem], size=z(dis=0.18, slp=12, max_el=60e3, g=0.15), transition={"rate": 0.15}),
         Nest("Mid-Atlantic Bight", outline=[np.array([[-75.7, 38.5], [-73.2, 37.7], [-69.4, 39.4], [-69.4, 42.3], [-74.6, 42.3]])], shorelines=[land],
              h0=1.5e3, narrow=1.5, dems=[dem], size=z(dis=0.15, max_el=10e3, g=0.15), transition={"rate": 0.15}),
         Nest("New York Harbor", outline=[BOX(-74.32, -73.65, 40.38, 40.98)], shorelines=[land], h0=100.0, narrow=0.6, min_area=3e5,
              size=z(dis=0.12, fs=3, max_el=1.2e3, g=0.12), transition={"rate": 0.12})]
    for name, b, h in (("Strait of Gibraltar", (-6.4, -4.6, 35.3, 36.6), 3.5e3), ("Danish straits", (9.6, 13.2, 54.0, 57.6), 4e3)):
        N.append(Nest(name, outline=[BOX(*b)], shorelines=[land], h0=h, narrow=1.0, size=z(dis=0.25, max_el=5 * h, g=0.3), transition={"rate": 0.3}))
    return N


def ocean(land, dem):
    """One mesh from the ocean basins to New York Harbor."""
    m, f = mesh_of(ocean_nests(land, dem))
    _, elevation = G.grid_data(m, dem, CRS.geographic(), method="linear")
    m.node_attrs["depth"] = np.maximum(-elevation, 2.0)
    deep = {"field": "elevation", "range": [-6000, 10], "alpha": 1}
    a = shoot(m, [{"projection": "sphere", "box": None, "at": [-48, 33], **deep},
                  {"projection": "web", "box": [-82, 30, -58, 46], **deep, "range": [-5500, 10]},
                  {"projection": "web", "box": [-75.6, 39.2, -70.4, 41.9], **deep, "range": [-2500, 10]},
                  {"projection": "web", "box": [-74.09, 40.62, -73.98, 40.712], **deep, "range": [-25, 10]}], [640, 640])
    size = f"{f['nodes']:,} nodes"
    panels([[(a[0], "The world ocean", f"one mesh, {size}, elements up to 330 km"), (a[1], "The north-west Atlantic", "10 km at the coast, finer on the shelf break")],
            [(a[2], "Long Island and New Jersey", "1.5 km at the coast"), (a[3], "New York Harbor", "100 m at the shore, in the same mesh")]], DOCS / "sphere_view.png")
    wide = shoot(m, [{"projection": "robinson", "box": None, **deep}], [1306, 690])[0]
    b = shoot(m, [{"projection": "sphere", "box": None, "at": at, **deep} for at in ([178, 8], [-150, 80])], [640, 640])
    panels([[(wide, "The same mesh on a Robinson map", "it goes on past 180\u00b0: no seam at the edges of the map")],
            [(b[0], "The Pacific, across 180\u00b0", "ridges, trenches and seamounts drawn from the mesh's own depths"), (b[1], "The Arctic", "no hole at the pole")]],
           DOCS / "global_mesh.png")
    return m


def nests(land, dem):
    outer, inner = BOX(-77.0, -65.5, 36.0, 43.2), BOX(-74.6, -71.6, 40.15, 41.5)
    row = []
    for r, words in ((0.05, "wide and gentle"), (0.12, "in between"), (0.35, "short and steep")):
        m, f = mesh_of([Nest("outer", outline=[outer], shorelines=[land], h0=6e3, narrow=1.5, size=SizeOptions(dis=0.35, max_el=35e3, g=0.35)),
                        Nest("inner", outline=[inner], shorelines=[land], h0=2e3, narrow=1.5, size=SizeOptions(dis=0.2, max_el=3e3, g=0.2), transition={"rate": r})])
        p = shoot(m, [{"projection": "auto", "box": [-75.6, 37.6, -67.6, 42.3], "range": [2e3, 35e3], "alpha": 0.8}], [560, 462], inner, 1.45)[0]
        row.append((p, f"Growth away from the nest: {100 * r:.0f}%", f"{m.n_nodes:,} nodes \u00b7 {words}"))
    panels([row], DOCS / "nest_smoothness.png")


def panel(land, dem):
    """The step where nests are set up, with the plot of sizes between nests and an estimate of the nodes."""
    s = State(None, None)
    s._register_layer(land, role="shoreline")
    for name, r in (("outer", [[-77.0, 36.0], [-65.5, 36], [-65.5, 43.2], [-77, 43.2]]), ("inner", [[-74.6, 40.15], [-71.6, 40.15], [-71.6, 41.5], [-74.6, 41.5]])):
        s._register_layer(G.LineLayer(name, "", G.CRS.geographic(), [np.array(r + r[:1])], [True]), role="domain")
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(s))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([os.environ.get("NODE", "node"), str(HERE / "feature_pictures.js"), f"http://127.0.0.1:{httpd.server_address[1]}/", tmp,
                        json.dumps({"panel": True, "size": [1500, 900]})], check=True)
        im = Image.open(Path(tmp) / "panel.png").convert("RGB")
        im.crop((262, 42, 1500, 878)).save(DOCS / "between_nests.png")
        w = Image.open(Path(tmp) / "estimate.png").convert("RGB")
        w.save(DOCS / "estimate_nodes.png")
        print(w.size)
    httpd.shutdown()


def sample():
    """The sample harbor as its tour builds it: the floodplain by elevation, and what its channels carry, one of them opened, and a place that holds the time step down."""
    s, size, sharp = State(None, None), [1500, 900], 1.6
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(s))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    box = [-60.075, 35.002, -59.925, 35.094]
    views = [{"projection": "", "box": box, "field": "elevation", "range": [-15, 15], "alpha": 0.8, "grid": False}]
    with tempfile.TemporaryDirectory() as tmp:
        r = subprocess.run([os.environ.get("NODE", "node"), str(HERE / "feature_pictures.js"), f"http://127.0.0.1:{httpd.server_address[1]}/", tmp,
                            json.dumps({"sample": True, "views": views, "size": size, "density": sharp})], check=True, stdout=subprocess.PIPE, text=True).stdout
        facts = json.loads(r.strip().splitlines()[-1])
        print(facts)
        Image.open(Path(tmp) / "0.png").convert("RGB").resize((2250, 1350), Image.LANCZOS).save(DOCS / "floodplain.png")
        w = Image.open(Path(tmp) / "viewer.png").convert("RGB")
        w.crop([round(facts["map"]["left"] * sharp), round(facts["map"]["top"] * sharp), w.width, round(facts["map"]["bottom"] * sharp)]).save(DOCS / "channels_checked.png")
        w = Image.open(Path(tmp) / "channel.png").convert("RGB")
        w.crop([round(facts["map"][k] * sharp) for k in ("left", "top", "right", "bottom")]).save(DOCS / "channel_view.png")
        w = Image.open(Path(tmp) / "step.png").convert("RGB")
        w.crop([round(facts["map"][k] * sharp) for k in ("left", "top", "right", "bottom")]).save(DOCS / "step_view.png")
        httpd.shutdown()
        done(s, tmp, size, sharp)


def shoreline():
    """New York's shoreline, as it comes with the scaling test, checked for elements of 35 m: the layer's panel, and the problems on the map."""
    from parallel_scaling import shorelines
    s, size, sharp, L = State(None, None), [1500, 760], 1.6, shorelines()["new_york"]
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(s))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "new_york.shp"
        G.write_features(f, [([p], {}) for p in L.parts])
        r = subprocess.run([os.environ.get("NODE", "node"), str(HERE / "feature_pictures.js"), f"http://127.0.0.1:{httpd.server_address[1]}/", tmp,
                            json.dumps({"shoreline": str(f), "size": size, "density": sharp})], check=True, capture_output=True, text=True).stdout
        facts = json.loads(r.strip().splitlines()[-1])
        print(facts)
        w = Image.open(Path(tmp) / "shoreline.png").convert("RGB")
        w.crop([0, round(facts["map"]["top"] * sharp), round(facts["map"]["right"] * sharp), round(facts["map"]["bottom"] * sharp)]).save(DOCS / "shoreline_checked.png")
    httpd.shutdown()


def constraints():
    """Step 4 with three lines that meet: a river, a tributary and a levee, whose sets share nodes where they do."""
    s, t = State(None, None), np.linspace(0, 1, 120)
    put = lambda name, parts, closed, role: s._register_layer(G.LineLayer(name, "", CRS.geographic(), [np.asarray(p, float) for p in parts], [closed] * len(parts)), role=role)
    put("outline", [[(-70.12, 39.95), (-69.88, 39.95), (-69.88, 40.05), (-70.12, 40.05)]], True, "domain")
    w = 2 * np.pi * t[:-1]
    put("island", [np.c_[-69.915 + 0.014 * np.cos(w), 40.03 + (0.008 + 0.002 * np.sin(3 * w)) * np.sin(w)]], True, "shoreline")
    put("river", [np.c_[-70.105 + 0.20 * t, 39.995 + 0.012 * np.sin(5 * t)]], False, "constraint")
    put("tributary", [np.c_[-70.07 + 0.052 * t, 40.035 - 0.0285 * t ** 0.8]], False, "constraint")
    put("levee", [np.c_[-69.985 + 0.05 * t, 39.962 + 0.066 * t]], False, "constraint")
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(s))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([os.environ.get("NODE", "node"), str(HERE / "feature_pictures.js"), f"http://127.0.0.1:{httpd.server_address[1]}/", tmp,
                        json.dumps({"constraints": True, "size": [1500, 900], "density": 1.0})], check=True)
        Image.open(Path(tmp) / "constraints.png").convert("RGB").save(DOCS / "build_constraints.png", optimize=True)
    httpd.shutdown()


def done(s, tmp, size, sharp):
    """The harbor's mesh after `oceanmeshstudio fix`, opened."""
    from oceanmeshstudio import read_mesh, timestep, write_mesh
    from oceanmeshstudio.cli import main
    dem = next(L for L in s.layers.values() if L.info["kind"] == "raster")
    a, b = Path(tmp) / "a.14", Path(tmp) / "harbor.14"
    write_mesh(a, s.mesh)
    main(["fix", str(a), str(b), "--target", f"{timestep.steps(s.mesh).now * 1.25:.3g}", "--dem", str(dem.info["path"])])
    t = State(read_mesh(b), b)
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(t))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    r = subprocess.run([os.environ.get("NODE", "node"), str(HERE / "feature_pictures.js"), f"http://127.0.0.1:{httpd.server_address[1]}/", str(tmp),
                        json.dumps({"done": True, "size": size, "density": sharp})], check=True, capture_output=True, text=True).stdout
    m = json.loads(r.strip().splitlines()[-1])
    Image.open(Path(tmp) / "done.png").convert("RGB").crop([round(m[k] * sharp) for k in ("left", "top", "right", "bottom")]).save(DOCS / "done_view.png")
    httpd.shutdown()


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["sample"]:
        sample()
        raise SystemExit
    if args == ["constraints"]:
        constraints()
        raise SystemExit
    if args == ["shoreline"]:
        shoreline()
        raise SystemExit
    more = args[args.index("--also") + 1:] if "--also" in args else []
    args = args[:args.index("--also")] if more else args
    L, Z = G.load_layer(args[0]), G.load_layer(args[1])
    for f in more:
        M = G.load_layer(f)
        L = G.LineLayer(L.name, L.path, L.crs, L.parts + M.parts, L.closed + M.closed, L.notes)
    for what in args[2:] or ("ocean", "nests", "panel"):
        {"ocean": ocean, "nests": nests, "panel": panel}[what](L, Z)
