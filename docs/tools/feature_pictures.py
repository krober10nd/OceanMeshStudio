"""Retakes the pictures of whole-globe meshes and of nest smoothness for the front page and the guide.

    python docs/tools/feature_pictures.py ne_10m_land.geojson [globe] [nests] [panel]

The shoreline is Natural Earth's 1:10 million land (public domain, naturalearthdata.com).  Needs Pillow, node, Playwright and
Chrome (PLAYWRIGHT and CHROME name them where they are not in the usual place).  Every panel is a mesh made by the tool and drawn by
its viewer.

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
from oceanmeshstudio import globe as GL                                     # noqa: E402
from oceanmeshstudio.domain import Nest                                     # noqa: E402
from oceanmeshstudio.edgefx import SizeOptions, build_size                  # noqa: E402
from oceanmeshstudio.gui.server import State, make_handler                  # noqa: E402
from oceanmeshstudio.meshgen import generate                                # noqa: E402
from oceanmeshstudio.pipeline import improve                                # noqa: E402

DOCS = HERE.parent


def mesh_of(nests, itmax=60):
    D = GL.make_domain(nests)
    m = improve(generate(D, build_size(D), itmax=itmax, init="lattice")).mesh
    print(m, flush=True)
    return m


def shoot(mesh, views, size, outline=None):
    """Pictures of a mesh: views are {projection, box (longitude/latitude, or None: all), range (metres)}."""
    s = State(mesh, None)
    s._hook() if hasattr(s, "_hook") else None
    if outline is not None:
        s._register_layer(G.LineLayer("nest", "", G.CRS.geographic(), [np.vstack([outline, outline[:1]])], [True]), role="domain")
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(s))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    out = []
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([os.environ.get("NODE", "node"), str(HERE / "feature_pictures.js"), f"http://127.0.0.1:{httpd.server_address[1]}/", tmp,
                        json.dumps({"views": views, "size": size})], check=True)
        for i in range(len(views)):
            out.append(Image.open(Path(tmp) / f"{i}.png").convert("RGB").copy())
    httpd.shutdown()
    return out


def font(size, bold=False):
    for f in ("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf", "Arial.ttf"):
        try:
            return ImageFont.truetype(f, size)
        except OSError:
            pass
    return ImageFont.load_default()


def panels(pictures, titles, notes, path, gap=16, top=74):
    w = sum(p.width for p in pictures) + gap * (len(pictures) + 1)
    im = Image.new("RGB", (w, pictures[0].height + top + gap), "white")
    d, x = ImageDraw.Draw(im), gap
    for p, a, b in zip(pictures, titles, notes):
        d.text((x, 12), a, "#17324a", font(23, True))
        d.text((x, 43), b, "#4a5866", font(17))
        im.paste(p, (x, top))
        d.rectangle((x, top, x + p.width - 1, top + p.height - 1), outline="#9aa7b3")
        x += p.width + gap
    im.save(path)
    print(path, im.size)


def globe(land):
    ring = np.array([[-83.0, 23.0], [-60, 23], [-60, 46], [-83, 46.0]])
    m = mesh_of([Nest("world ocean", globe=True, shorelines=[land], h0=90e3, size=SizeOptions(dis=0.25, max_el=450e3, g=0.25)),
                 Nest("western Atlantic", outline=[ring], shorelines=[land], h0=30e3, size=SizeOptions(dis=0.2, max_el=70e3, g=0.2))])
    rng = [30e3, 450e3]
    a = shoot(m, [{"projection": "robinson", "box": None, "range": rng, "wire": 0.75}], [1180, 620])[0]
    b = shoot(m, [{"projection": "north", "box": [-180, 22, 180, 90], "range": rng}], [620, 620])[0]
    panels([a, b], ["One mesh of the world ocean", "No seam: the same mesh over the North Pole"],
           [f"{m.n_nodes:,} nodes; 90 km at the coast, 450 km offshore, a 30 km nest in the western Atlantic",
            "joined across 180\u00b0 and at the pole itself"], DOCS / "global_mesh.png")
    c = shoot(m, [{"projection": "sphere", "box": None, "at": at, "range": rng} for at in ([-45, 25], [180, 5], [-150, 72])], [590, 560])
    panels(c, ["On the sphere: the Atlantic", "The Pacific, across 180\u00b0", "The Arctic"], ["the finer nest off North America", "no seam", "no hole at the pole"], DOCS / "sphere_view.png")


def nests(land):
    outer = np.array([[-77.0, 36.0], [-65.5, 36], [-65.5, 43.2], [-77, 43.2]])
    inner = np.array([[-74.6, 40.15], [-71.6, 40.15], [-71.6, 41.5], [-74.6, 41.5]])
    pics, notes = [], []
    rates = (0.05, 0.12, 0.35)
    for r in rates:
        m = mesh_of([Nest("outer", outline=[outer], shorelines=[land], h0=8e3, size=SizeOptions(dis=0.35, max_el=45e3, g=0.35)),
                     Nest("inner", outline=[inner], shorelines=[land], h0=2.5e3, size=SizeOptions(dis=0.2, max_el=3.5e3, g=0.2), transition={"rate": r})])
        pics += shoot(m, [{"projection": "auto", "box": [-76.2, 37.2, -67.2, 42.4], "range": [2.5e3, 45e3]}], [590, 480], inner)
        notes.append(f"each element at most {100 * r:.0f} % of the distance larger; {m.n_nodes:,} nodes")
    notes = [f"{n}" for n in notes]
    panels(pics, [f"Growth away from the nest: {100 * r:.0f} %" for r in rates],
           [f"{a.split('; ')[1]} \u00b7 {b}" for a, b in zip(notes, ("wide and gentle", "in between", "short and steep"))], DOCS / "nest_smoothness.png")


def panel(land):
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


if __name__ == "__main__":
    L = G.read_geojson(sys.argv[1])
    L = L[0] if isinstance(L, list) else L
    for what in sys.argv[2:] or ("globe", "nests", "panel"):
        {"globe": globe, "nests": nests, "panel": panel}[what](L)
