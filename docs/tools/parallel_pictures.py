"""Makes the pictures of docs/PARALLEL.md.

    python docs/tools/parallel_pictures.py new_york.shp coast.shp EastCoast.nc [hero] [ways] [tiles] [halo] [time] [--keep work.npz]

The two shorelines are made by parallel_shoreline.py; the elevation model is that of New York in the public repository
CHLNDDEV/oceanmesh (datasets/), used for the relief only (too coarse for
the smaller rivers: many depths there are copied from the nearest water it resolves, so they are not for modelling).  Needs matplotlib, Pillow and the Montserrat font (see fonts).  The mesh is made by
the tool, with nothing touched up, and the tiles, their halo and the patches are those of the program's own functions with its own
numbers.  --keep: a file for the mesh, read when it is there.

Author: Keith Roberts.
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import matplotlib                                                           # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                             # noqa: E402
from matplotlib import font_manager                                         # noqa: E402
from matplotlib.collections import PolyCollection                           # noqa: E402
from matplotlib.patches import Circle, ConnectionPatch, FancyBboxPatch, Rectangle      # noqa: E402

from oceanmeshstudio import channels as CH                                  # noqa: E402
from oceanmeshstudio import crew                                            # noqa: E402
from oceanmeshstudio import geodata as G                                    # noqa: E402
from oceanmeshstudio import globe as GL                                     # noqa: E402
from oceanmeshstudio import meshgen as MG                                   # noqa: E402
from oceanmeshstudio import operators as O                                  # noqa: E402
from oceanmeshstudio import parallel as par                                 # noqa: E402
from oceanmeshstudio import regular as RG                                   # noqa: E402
from oceanmeshstudio import tiles                                           # noqa: E402
from oceanmeshstudio.domain import Nest                                     # noqa: E402
from oceanmeshstudio.edgefx import SizeOptions, build_size                  # noqa: E402
from oceanmeshstudio.issues import find_issues                              # noqa: E402
from oceanmeshstudio.pipeline import improve, mend_worst                                # noqa: E402

DOCS = HERE.parent
INK, SOFT, EDGE = "#17324a", "#5b6b79", "#14222e"
OCEAN = ["#a9d3e6", "#eca64b", "#8dbb8a", "#b78bab", "#2f6db5", "#e3c98f", "#3fa3d9", "#df8168", "#74bcb4", "#7f93c9", "#c7d98b", "#86a8b8"]


def fonts():
    """Montserrat, as in the logo, in the two weights used (matplotlib reads one weight from a variable font); without it, DejaVu Sans."""
    import tempfile
    from fontTools.ttLib import TTFont
    from fontTools.varLib import instancer
    f = os.environ.get("MONTSERRAT") or next((f for f in font_manager.findSystemFonts() if Path(f).name == "Montserrat[wght].ttf"), None)
    if f is None:
        return
    folder = Path(tempfile.mkdtemp())
    for name, weight in (("Regular", 500), ("Bold", 700)):
        t = instancer.instantiateVariableFont(TTFont(f), {"wght": weight})
        for i in (1, 16):
            t["name"].setName("OMS Montserrat", i, 3, 1, 0x409)
        for i in (2, 17):
            t["name"].setName(name, i, 3, 1, 0x409)
        t["name"].setName("OMS Montserrat " + name, 4, 3, 1, 0x409)
        t["OS/2"].usWeightClass = 400 if weight == 500 else 700
        t.save(folder / f"{name}.ttf")
        font_manager.fontManager.addfont(folder / f"{name}.ttf")


fonts()
plt.rcParams.update({"font.family": ["OMS Montserrat", "DejaVu Sans"], "text.color": INK, "axes.edgecolor": "#9aa7b3", "axes.labelcolor": INK,
                     "xtick.color": SOFT, "ytick.color": SOFT})
rgb = lambda c: np.array(matplotlib.colors.to_rgb(c))


# ----------------------------------------------------------------------------- the mesh
def smooth(dem):
    """The elevation model averaged over about 60 m: it is in whole metres on coarser squares, whose steps would show."""
    import copy
    from scipy.ndimage import gaussian_filter
    z = gaussian_filter(np.nan_to_num(np.asarray(dem.reader(0, dem.height, 0, dem.width, 1), np.float32)), 2.5)
    out = copy.copy(dem)
    out.reader = lambda r0, r1, c0, c1, step=1: z[r0:r1:step, c0:c1:step].copy()
    return out


BLOCK = -74.255, -73.715, 40.485, 40.895                                        # what the pictures show close up: west, east, south, north
BOX = lambda w, e, s, n: np.array([[w, s], [e, s], [e, n], [w, n]], float)


def nests(harbor, land):
    """The US East Coast and Gulf of Mexico, New York's waters at 100 m and its harbor and rivers at 35 m."""
    outer = np.array([[-98.6, 25], [-97.2, 20.6], [-88, 20.8], [-82.5, 22.6], [-76.5, 20.6], [-66, 18.6], [-60, 24], [-60, 44.2], [-66, 46], [-72, 42.8],
                      [-80, 36], [-98.6, 31]], float)
    return [Nest("East Coast and Gulf", outline=[outer], shorelines=[land], h0=2200., narrow=1.5, size=SizeOptions(dis=0.15, max_el=60e3, g=0.15)),
            Nest("New York", outline=[BOX(-74.36, -73.44, 40.24, 41.16)], shorelines=[harbor], h0=100., narrow=1.0, min_area=2e4,
                 size=SizeOptions(dis=0.12, max_el=1500., g=0.12), transition={"rate": 0.15}),
            Nest("Harbor and rivers", outline=[BOX(-74.28, -73.60, 40.47, 40.93)], shorelines=[harbor], h0=35., narrow=1.0, min_area=5e3,
                 size=SizeOptions(dis=0.15, max_el=600., g=0.15), transition={"rate": 0.12})]


def make(harbor, land, dem):
    """The mesh, made on 2 cores, and what each helper program did when."""
    N = nests(harbor, land)
    work, plain = [], crew._Helper.do

    def timed(self, name, x):
        t = time.perf_counter()
        r = plain(self, name, x)
        work.append((self.p.pid, name.split(":")[0].split(".")[-1], t, time.perf_counter()))
        return r
    crew._Helper.do = timed
    at = [time.perf_counter()]
    with par.using(2):
        D = GL.make_domain(N)
        at.append(time.perf_counter())
        S = build_size(D)
        at.append(time.perf_counter())
        m = MG.generate(D, S, itmax=60, qual_tol=0.99)
        at.append(time.perf_counter())
        m = RG.finish(m, D, S, 60, short=RG.SHORT)[0]
        at.append(time.perf_counter())
    crew._Helper.do = plain
    m = improve(mend_worst(CH.fix_mesh(m)[0])).mesh
    for _ in range(2):
        m = improve(O.apply(m, "delete_poor_boundary", min_quality=0.35).mesh).mesh
    bad = {k: len(v.index) for k, v in find_issues(m).issues.items() if v.count and v.severity == "error"}
    if bad:
        raise SystemExit(f"no pictures of a mesh with errors: {bad}")
    P = D.from_lonlat(m.xy)
    z = G.grid_data(m, dem, G.CRS.geographic(), method="linear")[1]
    trace = {"at": [t - at[0] for t in at], "work": [(p, k, a - at[0], b - at[0]) for p, k, a, b in work]}
    return {"xy": m.xy, "T": m.tri, "P": P, "h": S(P), "z": z, "shore": m.boundary_nodes, "corner": D.from_lonlat(BOX(*BLOCK)),
            "trace": np.array(json.dumps(trace))}


def cut(M, turn, per=MG.TILE):
    """Tile of each node and element (-1: nodes of several tiles), as generation cuts them on this turn; and the tiles."""
    P, T = M["P"], M["T"]
    parts = tiles.cuts(P, per, turn, MG.HALO * M["h"])
    of = np.empty(len(P), int)
    for k, (i, _, mine) in enumerate(parts):
        of[i[mine]] = k
    t = of[T]
    return of, np.where((t[:, 0] == t[:, 1]) & (t[:, 1] == t[:, 2]), t[:, 0], -1), parts


def colours(M, of, n):
    """A colour for each element from its tile, the largest tile first; elements between tiles are nearly white."""
    size = np.bincount(of[of >= 0], np.abs(RG._area(M["P"], M["T"]))[of >= 0], n)
    C = np.empty((n + 1, 3))
    C[np.argsort(-size, kind="stable")] = [rgb(OCEAN[k % len(OCEAN)]) for k in range(n)]
    C[-1] = rgb("#f4f6f7")
    return C[of]


def frame(ax, box):
    ax.set_xlim(box[0], box[1])
    ax.set_ylim(box[2], box[3])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.8)


def seen(P, T, box, pad=0.0):
    a = P[T]
    return np.flatnonzero((a[..., 0].max(1) > box[0] - pad) & (a[..., 0].min(1) < box[1] + pad) & (a[..., 1].max(1) > box[2] - pad) & (a[..., 1].min(1) < box[3] + pad))


def label(fig, x, y, head, words, size=15):
    fig.text(x, y, head, fontsize=size, fontweight="bold", va="top")
    fig.text(x, y - 0.33 * size / 15 / fig.get_figheight(), words, fontsize=size * 0.72, color=SOFT, va="top", linespacing=1.5)


def save(fig, name, dpi=200):
    fig.savefig(DOCS / name, dpi=dpi, facecolor="white")
    plt.close(fig)
    from PIL import Image
    im = Image.open(DOCS / name).convert("RGB").quantize(256, kmeans=2, dither=Image.Dither.NONE)          # (a third of the size, no difference to see)
    im.save(DOCS / name)
    print(name, im.size, f"{(DOCS / name).stat().st_size / 1e6:.2f} MB", flush=True)


# ----------------------------------------------------------------------------- the lead picture
class Camera:
    """Perspective from a place (metres; z up) toward another."""

    def __init__(self, eye, to, lens=2.2):
        f = np.subtract(to, eye) / np.linalg.norm(np.subtract(to, eye))
        r = np.cross(f, [0, 0, 1.0])
        r /= np.linalg.norm(r)
        self.eye, self.R, self.lens = np.asarray(eye, float), np.stack([r, np.cross(r, f), f]), lens

    def __call__(self, X):
        q = (X - self.eye) @ self.R.T
        return self.lens * q[..., :2] / q[..., 2:], q[..., 2]


def lit(X, base, light=(-0.55, -0.35, 0.76), ambient=0.52, power=0.62):
    """Colours of flat facets (n, 3, 3) under one light."""
    n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    n *= np.where(n[:, 2:] < 0, -1, 1)
    s = ambient + power * np.clip(n @ (np.array(light) / np.linalg.norm(light)), 0, 1)
    c = base * np.minimum(s, 1)[:, None]
    return np.clip(c + np.maximum(s - 1, 0)[:, None] * 1.6, 0, 1)


def clipped(X, box):
    """Triangles (n, 3, 3) cut off at the sides of a box: (n, 7, 3), with the last corner repeated, and which triangle each came from."""
    x0, y0, x1, y1 = box
    out = (X[..., 0] < x0) | (X[..., 0] > x1) | (X[..., 1] < y0) | (X[..., 1] > y1)
    whole, some = np.flatnonzero(~out.any(1)), np.flatnonzero(out.any(1))
    got, who = [np.concatenate([X[whole], np.repeat(X[whole][:, 2:], 4, axis=1)], axis=1)], [whole]
    for i in some:
        q = [*X[i]]
        for c, v, sign in ((0, x0, 1), (0, x1, -1), (1, y0, 1), (1, y1, -1)):
            r = []
            for a, b in zip(q, q[1:] + q[:1]):
                da, db = sign * (a[c] - v), sign * (b[c] - v)
                if da >= 0:
                    r.append(a)
                if (da >= 0) != (db >= 0):
                    m = a + (b - a) * da / (da - db)
                    m[c] = v
                    r.append(m)
            q = r
            if not q:
                break
        if len(q) >= 3:
            got.append(np.array(q + [q[-1]] * (7 - len(q)))[None])
            who.append([i])
    return np.concatenate(got), np.concatenate(who).astype(int)


def land_points(M, dem, box, sea):
    """Places on land, closer together toward the shoreline, for the relief around the mesh."""
    from scipy.spatial import Delaunay, cKDTree
    x0, y0, x1, y1 = box
    shore = sea[M["shore"][sea]]
    tree, rng, out = cKDTree(M["P"][shore]), np.random.default_rng(1), []
    for s in 640 / 2.0 ** np.arange(5):
        gx, gy = np.meshgrid(np.arange(x0 - 2000, x1 + 2000, s), np.arange(y0 - 2000, y1 + 2000, s * 0.866))
        q = np.c_[(gx + 0.5 * s * (np.arange(len(gx)) % 2)[:, None]).ravel(), gy.ravel()] + rng.uniform(-0.15, 0.15, (gx.size, 2)) * s
        want = np.minimum(640, 38 + 0.30 * tree.query(q)[0])
        out.append(q[(want >= s * 0.75) & (want < s * 1.5) & (tree.query(q)[0] > 0.8 * s)])
    q = np.vstack(out)
    from matplotlib.tri import Triangulation
    find = Triangulation(M["P"][:, 0], M["P"][:, 1], M["T"]).get_trifinder()
    q = q[find(*q.T) < 0]
    for _ in range(12):                                                    # evened out
        Q = np.vstack([M["P"][shore], q])
        t = Delaunay(Q).simplices
        a, b = np.r_[t[:, 0], t[:, 1], t[:, 2]], np.r_[t[:, 1], t[:, 2], t[:, 0]]
        n = len(Q)
        w = np.bincount(np.r_[a, b], minlength=n)
        m = np.stack([np.bincount(np.r_[a, b], Q[np.r_[b, a], c], n) for c in (0, 1)], axis=1) / w[:, None]
        inside = (q[:, 0] > x0) & (q[:, 0] < x1) & (q[:, 1] > y0) & (q[:, 1] < y1)
        q = np.where(inside[:, None], q + 0.6 * (m[len(shore):] - q), q)
        q = q[find(*q.T) < 0]
    return q, find


def hero(M, dem):
    from scipy.spatial import Delaunay
    P, T = M["P"], M["T"]
    z = _depths(M, dem)
    box = (*M["corner"].min(0), *M["corner"].max(0))
    x0, y0, x1, y1 = box
    deep, high = 34.0, 9.0                                                 # how many times heights are drawn larger, under water and on land
    of, tile, parts = cut(M, 1)
    c = P[T]
    e = np.flatnonzero((c[..., 0].max(1) > x0) & (c[..., 0].min(1) < x1) & (c[..., 1].max(1) > y0) & (c[..., 1].min(1) < y1))
    X = np.concatenate([P, (np.where(M["shore"], 0, np.minimum(z, 0)) * deep)[:, None]], axis=1)[T[e]]
    A, i = clipped(X, box)
    Cs = lit(X, colours(M, tile, len(parts))[e], ambient=0.60, power=0.54)[i]
    # land: facets between the mesh's own shoreline and places on land
    sea = np.unique(T[e])
    q, find = land_points(M, dem, box, sea)
    rim = sea[M["shore"][sea]]
    Q = np.vstack([P[rim], q])
    zq = np.r_[np.zeros(len(rim)), np.maximum(_heights(dem, q, M), 0)]
    t = Delaunay(Q).simplices
    t = t[find(*Q[t].mean(axis=1).T) < 0]
    Y = np.c_[Q, zq * high][t]
    B, j = clipped(Y, box)
    tall = np.clip(zq[t].mean(1) / 160, 0, 1)[:, None]
    Cl = lit(Y, rgb("#eceee3") * (1 - tall) + rgb("#a3ba90") * tall, ambient=0.50, power=0.60)[j]
    # the block below, down to a base
    both = np.concatenate([A, B])
    base = both[..., 2].min() - 1300
    walls, wc = [], []
    for ax_, v, dark in ((1, y0, 1.0), (0, x1, 0.82)):
        a, b = both, np.roll(both, -1, axis=1)
        k, m = np.nonzero((a[..., ax_] == v) & (b[..., ax_] == v) & (np.abs(a - b).sum(-1) > 0))
        a, b = a[k, m], b[k, m]
        lo_a, lo_b = a.copy(), b.copy()
        lo_a[:, 2] = lo_b[:, 2] = base
        walls.append(np.stack([a, b, lo_b, lo_a], axis=1))
        wc.append(np.tile(rgb("#d9bf90") * dark, (len(a), 1)))
    walls, wc = np.concatenate(walls), np.concatenate(wc)
    mid, W = np.array([(x0 + x1) / 2, (y0 + y1) / 2]), max(x1 - x0, y1 - y0)
    cam = Camera([mid[0] + 0.50 * W, mid[1] - 1.30 * W, 1.38 * W], [mid[0], mid[1], -1500.0])
    p3, d3 = cam(both)
    order = np.argsort(-d3[:, :3].mean(axis=1), kind="stable")
    poly, face = p3[order], np.concatenate([Cs, Cl])[order]
    wet = (np.arange(len(both)) < len(A))[order]
    wall = cam(walls)[0]
    every = np.concatenate([poly.reshape(-1, 2), wall.reshape(-1, 2)])
    lo, size = every.min(0), np.ptp(every, axis=0)

    fig = plt.figure(figsize=(12.6, 7.1))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    width = size[0] * 1.46
    ax.set_xlim(lo[0] - 0.02 * size[0], lo[0] - 0.02 * size[0] + width)
    tall = width * 7.1 / 12.6
    ax.set_ylim(lo[1] - 0.045 * size[1], lo[1] - 0.045 * size[1] + tall)
    # lines as wide as an element allows, so that small elements keep their colour
    u, v = poly[:, 1] - poly[:, 0], poly[:, 2] - poly[:, 0]
    side = np.sqrt(np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])) * 12.6 * 72 / width             # in points
    lw = np.where(wet, np.clip(0.075 * side, 0.015, 0.30), np.clip(0.03 * side, 0.01, 0.10))
    line = np.where(wet[:, None], np.r_[rgb(EDGE), 0.85], np.r_[rgb("#66755c"), 0.6])
    ax.add_collection(PolyCollection(poly, facecolors=face, edgecolors=face, linewidths=0.12))                   # (no seams between facets)
    ax.add_collection(PolyCollection(poly, facecolors=face, edgecolors=line, linewidths=lw))
    ax.add_collection(PolyCollection(wall, facecolors=wc, edgecolors=wc, linewidths=0.3))
    # a glass over the place where tiles meet
    g = cam(np.array([[*M["bridge"], 0.0]]))[0][0]
    r, big = 0.0205 * width, 0.158 * width
    centre = np.array([ax.get_xlim()[0] + 0.830 * width, ax.get_ylim()[0] + 0.475 * tall])
    k = big / r
    near = np.flatnonzero((np.abs(poly - g).min(axis=1) < 1.2 * r).all(axis=1))
    disc = Circle(centre, big, facecolor="white", edgecolor="none", zorder=5)
    ax.add_patch(disc)
    pc = PolyCollection((poly[near] - g) * k + centre, facecolors=face[near], edgecolors=line[near], linewidths=np.where(wet[near], 0.5, 0.25), zorder=6)
    ax.add_collection(pc)
    pc.set_clip_path(disc)
    d = (centre - g) / np.linalg.norm(centre - g)
    ax.plot(*np.array([g + d * r, centre - d * big]).T, color=EDGE, lw=1.1, zorder=7)
    for where, q, col, w in ((centre, big, EDGE, 1.6), (g, r, "white", 3.0), (g, r, EDGE, 1.4)):
        ax.add_patch(Circle(where, q, facecolor="none", edgecolor=col, lw=w, zorder=8))
    fig.text(0.972, 0.955, "Mesh generation in tiles", fontsize=25, fontweight="bold", va="top", ha="right")
    fig.text(0.972, 0.878, "New York Harbor and its rivers.\nEach colour is one tile.", fontsize=11, color=SOFT, va="top", ha="right", linespacing=1.5)
    fig.text(0.832, 0.180, "Boundary between two tiles", fontsize=12.5, fontweight="bold", ha="center", va="top")
    fig.text(0.832, 0.143, "East River at the Williamsburg Bridge. White: elements\nwith nodes in more than one tile.", fontsize=10, color=SOFT, ha="center", va="top", linespacing=1.45)
    save(fig, "parallel_hero.png")


def _place(M, lon, lat):
    """Where a longitude and latitude lies in the plane: at the nearest node."""
    return M["P"][np.argmin(np.hypot((M["xy"][:, 0] - lon) * np.cos(np.radians(lat)), M["xy"][:, 1] - lat))]


def _depths(M, dem):
    """Elevation at the nodes; where the elevation model has land in a river it does not resolve, that of the nearest water it does."""
    from scipy.spatial import cKDTree
    P, shore = M["P"], M["shore"]
    z = np.where(np.isfinite(M["z"]), M["z"], _heights(dem, P, M))
    near = ((P > M["corner"].min(0) - 5e3) & (P < M["corner"].max(0) + 5e3)).all(1)
    good, fill = np.flatnonzero(near & ~shore & (z < -1.5)), np.flatnonzero(near & ~shore & (z >= -1.5))
    d, i = cKDTree(P[good]).query(P[fill], k=12)
    z[fill] = np.average(z[good][i], axis=1, weights=1 / (d + 50))
    print(f"depths: {len(fill) / (len(good) + len(fill)):.0%} of the nodes near New York from the nearest water")
    return z


def _heights(dem, Q, M):
    """Elevation at places of the plane, by the mesh's own longitudes and latitudes there (a smooth fit is exact to a few metres)."""
    P, L = M["P"], M["xy"]
    if "_fit" not in M:
        c = M["corner"]
        i = np.flatnonzero((P > c.min(0)).all(1) & (P < c.max(0)).all(1))
        o, s = P[i].mean(0), 5e4
        f = lambda p: np.stack([((p - o) / s)[:, 0] ** a * ((p - o) / s)[:, 1] ** b for a in range(4) for b in range(4 - a)], axis=1)
        M["_fit"] = f, np.linalg.lstsq(f(P[i]), L[i], rcond=None)[0]
        M["_grid"] = np.nan_to_num(np.asarray(dem.reader(0, dem.height, 0, dem.width, 3), float))
    f, k = M["_fit"]
    ll, g = f(Q) @ k, M["_grid"]
    from scipy.ndimage import map_coordinates
    return map_coordinates(g, [(ll[:, 1] - dem.y0) / dem.dy / 3, (ll[:, 0] - dem.x0) / dem.dx / 3], order=1, mode="nearest")


# ----------------------------------------------------------------------------- the two ways
def ways():
    fig = plt.figure(figsize=(12.6, 5.3))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 126)
    ax.set_ylim(0, 53)
    ax.set_axis_off()
    say = lambda x, y, s, size=10, c=INK, **k: ax.text(x, y, s, fontsize=size, color=c, **{"va": "center", **k})

    def box(x, y, w, h, c, edge=EDGE, lw=0.9, **k):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.9", facecolor=c, edgecolor=edge, linewidth=lw, **k)
        ax.add_patch(p)
        return p

    def go(a, b, c=EDGE, both=False, rad=0.0):
        ax.annotate("", b, a, arrowprops=dict(arrowstyle="<|-|>" if both else "-|>", color=c, lw=1.1, mutation_scale=9, shrinkA=0, shrinkB=0,
                                              connectionstyle=f"arc3,rad={rad}"))
    ax.plot([63, 63], [4, 49], color="#d5dbe0", lw=1)
    say(4, 47.6, "Threads", 17, fontweight="bold")
    say(4, 43.6, "long numpy operations on large arrays", 10.5, SOFT)
    say(67, 47.6, "Worker processes", 17, fontweight="bold")
    say(67, 43.6, "many short Python operations, on tiles or areas", 10.5, SOFT)
    # ---- threads
    four = [OCEAN[q] for q in (0, 1, 4, 2)]
    use = [0, 1, 2, 3, 1, 0, 3, 2, 0, 2, 1]
    x, w = 4, 4.75
    for row, (y, name) in enumerate(((31.5, "input"), (12.0, "answer"))):
        for i, u in enumerate(use):
            ax.add_patch(Rectangle((x + i * w, y), w, 4.6, facecolor=rgb(four[u]) if row else rgb(four[u]) * 0.45 + 0.55, edgecolor=EDGE, lw=0.8))
    say(4, 38.0, "input array, in pieces of 32,768 rows", 9.5, SOFT)
    say(4, 9.6, "output array; each piece writes only its own rows", 9.5, SOFT)
    tx = [7.0, 20.6, 34.2, 47.8]
    for k in range(4):
        box(tx[k], 21.7, 8.6, 4.4, four[k])
        say(tx[k] + 4.3, 23.9, f"core {k + 1}", 9.5, "white" if k == 2 else INK, ha="center", fontweight="bold")
    for i, u in enumerate(use):
        c = x + (i + 0.5) * w
        ax.plot([c, tx[u] + 4.3 + (c - tx[u] - 4.3) * 0.06], [31.5, 26.1], color=rgb(four[u]) * 0.8, lw=1.1)
        ax.plot([tx[u] + 4.3 + (c - tx[u] - 4.3) * 0.06, c], [21.7, 16.6], color=rgb(four[u]) * 0.8, lw=1.1)
    say(4, 5.3, "parallel.py", 10, "#2f6db5", family="DejaVu Sans Mono")
    say(18, 5.3, "memory is shared; no sums across pieces", 9.5, SOFT)
    # ---- helpers
    box(67, 19.0, 17.5, 18.6, "#eef4f8")
    say(75.75, 33.6, "OceanMeshStudio", 9.8, ha="center", fontweight="bold")
    say(75.75, 26.6, "splits the mesh,\nsends tiles,\njoins results", 9.2, SOFT, ha="center", linespacing=1.5)
    use_colour = (0, 1, 4)
    for k in range(3):
        y = 35.0 - 6.75 * k
        box(103, y - 2.6, 18.5, 5.2, OCEAN[use_colour[k]])
        c = "white" if k == 2 else INK
        say(105, y + 0.95, f"worker {k + 1}", 9.8, c, fontweight="bold")
        say(105, y - 1.35, "one tile at a time", 8.4, c)
        go((84.7, 28.3 + (1 - k) * 4.6), (102.8, y), both=True)
    say(93.6, 37.6, "tile sent,", 8.8, SOFT, ha="center")
    say(93.6, 35.7, "result returned", 8.8, SOFT, ha="center")
    box(67, 10.4, 54.5, 4.4, "#f3ead6", edge="#a58a57")
    say(94.25, 12.6, "memory-mapped file: domain and size function", 9.4, ha="center")
    say(67, 5.3, "crew.py  tiles.py", 10, "#2f6db5", family="DejaVu Sans Mono")
    say(87, 5.3, "all workers read the same file", 9.5, SOFT)
    save(fig, "parallel_ways.png")


# ----------------------------------------------------------------------------- the tiles
def three_turns(M):
    P, T = M["P"], M["T"]
    lo, hi = P.min(0), P.max(0)
    pad = 0.02 * (hi - lo)
    wide = [lo[0] - pad[0], hi[0] + pad[0], lo[1] - pad[1], hi[1] + pad[1]]
    c = M["corner"]
    near = [c[:, 0].min(), c[:, 0].max(), c[:, 1].min(), c[:, 1].max()]
    W, gap = 12.6, 0.18
    w = (W - 4 * gap) / 3
    h1, h2 = w * (wide[3] - wide[2]) / (wide[1] - wide[0]), w * 0.92
    near[2:] = [np.mean(near[2:]) - 0.46 * (near[1] - near[0]), np.mean(near[2:]) + 0.46 * (near[1] - near[0])]
    top = 0.82
    H = top + h1 + 0.34 + h2 + gap
    fig = plt.figure(figsize=(W, H))
    lw = lambda s, scale, k: np.clip(k * s * scale, 0.02, 0.34)
    side = np.sqrt(np.abs(RG._area(P, T)))
    for k, turn in enumerate((1, 2, 3)):
        of, tile, parts = cut(M, turn)
        F = colours(M, tile, len(parts))
        x = gap + k * (w + gap)
        a = fig.add_axes([x / W, (gap + h2 + 0.34) / H, w / W, h1 / H])
        b = fig.add_axes([x / W, gap / H, w / W, h2 / H])
        for ax, bx, e in ((a, wide, np.arange(len(T))), (b, near, seen(P, T, near))):
            inch = w / (bx[1] - bx[0])
            ax.add_collection(PolyCollection(P[T[e]], facecolors=F[e], edgecolors=np.r_[rgb(EDGE), 0.75], linewidths=lw(side[e], 72 * inch, 0.055)))
            frame(ax, bx)
        a.axis("off")
        a.add_patch(Rectangle((near[0], near[2]), near[1] - near[0], near[3] - near[2], facecolor="none", edgecolor=EDGE, lw=1.3))
        for q in (0, 1):
            fig.add_artist(ConnectionPatch((near[q], near[2]), (q, 1), "data", "axes fraction", axesA=a, axesB=b, color=EDGE, lw=0.8))
        n = [int(m.sum()) for _, _, m in parts]
        fig.text(x / W, 1 - 0.14 / H, ("Iterations 1 to 10", "Iterations 11 to 20", "Iterations 21 to 30")[k], fontsize=14, fontweight="bold", va="top")
        fig.text(x / W, 1 - 0.44 / H, f"{len(parts)} tiles of {min(n):,} to {max(n):,} nodes", fontsize=9.8, color=SOFT, va="top")
        print("turn", turn, len(parts), n)
    save(fig, "parallel_tiles.png")


# ----------------------------------------------------------------------------- a tile's halo, and patches
def _corner(M, parts):
    """The corner of a tile with the most water round it, near New York."""
    from scipy.spatial import cKDTree
    P, h, tree, best = M["P"], M["h"], cKDTree(M["P"]), (0.0, (0.0, 0.0))
    for _, b, _ in parts:
        for g in ((x, y) for x in (b[0], b[2]) for y in (b[1], b[3]) if np.isfinite(x + y)):
            s = h[tree.query(g)[1]]
            if s < 3000:
                i = tree.query_ball_point(g, 19 * s)
                best = max(best, (float((h[i] ** 2).sum() / s ** 2), g))
    return list(best[1])


def halo(M):
    P, T, h = M["P"], M["T"], M["h"]
    parts = tiles.cuts(P, MG.TILE, 1, MG.HALO * h)
    g = np.array(M["glass"])
    size = float(h[np.argmin(np.hypot(*(P - g).T))])
    g = g + 3.5 * size
    k = next(k for k, (i, box, _) in enumerate(parts) if box[0] <= g[0] < box[2] and box[1] <= g[1] < box[3])
    i, box, mine = parts[k]
    far = tiles.away(P.take(i, axis=0), box) > (MG.HALO - 1.5) * h.take(i)
    kind = np.full(len(P), 3)                                               # 0: its own, 1: halo that moves, 2: halo that stays, 3: not there
    kind[i] = np.where(mine, 0, np.where(far, 2, 1))
    C = np.array([rgb("#8cc4e0"), rgb("#eca64b"), rgb("#b9bfc4"), rgb("#f6f7f8")])
    W, H, R = 12.6, 6.55, 5.35
    fig = plt.figure(figsize=(W, H))
    r = 19 * size
    lab, val = _patches(M)
    spot, wide = _full_of_patches(M, lab)
    for n, (x, c) in enumerate(((0.42, g), (6.83, spot))):
        ax = fig.add_axes([x / W, 0.16 / H, R / W, R / H])
        rr = r if n == 0 else wide
        bx = [c[0] - rr, c[0] + rr, c[1] - rr, c[1] + rr]
        e = seen(P, T, bx, 0.2 * rr)
        if n == 0:
            f = C[kind[T[e]].max(axis=1)]
            line = np.where((kind[T[e]] == 3).any(axis=1)[:, None], np.r_[rgb("#b9c3cb"), 1], np.r_[rgb(EDGE), 1])
        else:
            t = lab[T[e]]
            own = np.where((t[:, 0] == t[:, 1]) & (t[:, 1] == t[:, 2]), t[:, 0], -1)
            f = np.where(own[:, None] >= 0, np.array([rgb(q) for q in OCEAN])[np.unique(own, return_inverse=True)[1].reshape(own.shape) % len(OCEAN)], rgb("#f1f4f6"))
            line = np.tile(np.r_[rgb(EDGE), 1], (len(e), 1))
        clip = Circle(c, rr * 0.995, transform=ax.transData)
        pc = PolyCollection(P[T[e]], facecolors=f, edgecolors=line, linewidths=0.55)
        ax.add_collection(pc)
        frame(ax, bx)
        ax.axis("off")
        pc.set_clip_path(clip)
        if n == 0:
            for v, col in ((2, "#59636b"), (1, "#a8630f"), (0, "#1d5587")):
                s = np.flatnonzero((kind == v) & (h > rr / 45) & (np.hypot(*(P - c).T) < 0.985 * rr))
                ax.plot(*P[s].T, "o", ms=2.6, mew=0, color=col, zorder=4)
            for a, b in (((box[0], box[1]), (box[0], box[3])), ((box[0], box[3]), (box[2], box[3])), ((box[2], box[3]), (box[2], box[1])), ((box[2], box[1]), (box[0], box[1]))):
                q = np.clip(np.array([a, b]), [bx[0] - rr, bx[2] - rr], [bx[1] + rr, bx[3] + rr])
                ln, = ax.plot(*q.T, color="#c0392b", lw=1.8, zorder=5)
                ln.set_clip_path(clip)
        else:
            d = np.hypot(*(P - c).T) < 0.975 * rr
            for v, col in ((5, "#ffffff"), (7, EDGE)):
                s = np.flatnonzero(d & ~M["shore"] & ((val <= 5) if v == 5 else (val >= 7)))
                ax.plot(*P[s].T, "o", ms=4.2, mew=0.9, mec=EDGE, mfc=col, zorder=4)
        ax.add_patch(Circle(c, rr * 0.995, facecolor="none", edgecolor=EDGE, lw=1.7, zorder=6, clip_on=False))
    label(fig, 0.42 / W, 1 - 0.14 / H, "One tile and its halo", "Blue: the tile's own nodes. Orange: halo nodes that move.\nGrey: halo nodes held fixed. Red line: tile boundary.", 15)
    label(fig, 6.83 / W, 1 - 0.14 / H, "Patches changed at the same time", "Coloured patches have no elements in common.\nWhite dots: five neighbours or fewer. Dark dots: seven or more.", 15)
    save(fig, "parallel_halo.png")


def _patches(M):
    """Patches of one round of evening out, as regular._rounds chooses them: the patch of each node (-1: none), and its neighbours."""
    T, n = M["T"], len(M["P"])
    val = RG._valence(T, n)
    odd = (val != 6) & ~M["shore"]
    a, b = T.ravel(), np.roll(T, -1, axis=1).ravel()
    s1, s2 = np.r_[a, b], np.r_[b, a]
    top = rank = np.where(odd, np.random.default_rng([0, 0]).random(n), -1.0)
    for _ in range(2 * RG.RING + 1):
        top = RG._spread(top, s1, s2)
    seeds = np.flatnonzero(odd & (rank == top))
    lab = np.full(n, -1)
    lab[seeds] = np.arange(len(seeds))
    for _ in range(RG.RING):
        nw = RG._spread(lab, s1, s2)
        lab = np.where((lab < 0) & (nw >= 0), nw, lab)
    return lab, val


def _full_of_patches(M, lab, rows=21):
    """A place in open water where the most patches lie within so many rows of nodes, and how wide that is."""
    P, h = M["P"], M["h"]
    from scipy.spatial import cKDTree
    tree, coast = cKDTree(P), cKDTree(P[M["shore"]])
    best = (0, None, None)
    for k in np.flatnonzero(coast.query(P)[0] > rows * h):
        r = rows * h[k]
        near = np.array(tree.query_ball_point(P[k], 0.95 * r))
        inside = np.unique(lab[near][lab[near] >= 0], return_counts=True)[1]
        score = (inside > 40).sum() - 6 * np.ptp(np.log(h[near]))
        if best[1] is None or score > best[0]:
            best = score, P[k], r
    return best[1], best[2]                                                 # (metres)


# ----------------------------------------------------------------------------- where the time goes
BEFORE_AFTER = [("Linux, 4 cores", 258, 116), ("Windows, 4 cores", 262, 108), ("macOS, 3 cores", 273, 115)]      # docs/GUIDE.md, section 7: 507,000 nodes


def times(M):
    tr = json.loads(str(M["trace"]))
    at, work = tr["at"], tr["work"]
    fig = plt.figure(figsize=(12.6, 4.3))
    ax = fig.add_axes([0.082, 0.175, 0.545, 0.545])
    who = {p: k for k, p in enumerate(dict.fromkeys(p for p, *_ in work))}
    for j, (p, kind, a, b) in enumerate(sorted(work, key=lambda q: q[2])):
        y = who[p] % 2
        ax.add_patch(Rectangle((a, y - 0.36), b - a, 0.72, facecolor={"meshgen": OCEAN[0], "front": OCEAN[2]}.get(kind, OCEAN[1]), edgecolor=EDGE, lw=0.15 if kind == "front" else 0.6))
    ax.set_ylim(1.62, -0.62)
    ax.set_xlim(0, at[-1] * 1.005)
    ax.set_yticks([0, 1], ["worker 1", "worker 2"], fontsize=10.5, color=INK)
    ax.set_xlabel("seconds since the start", fontsize=10)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0, labelsize=10)
    ax.tick_params(axis="x", length=3, labelsize=9.5)
    for a, b, words in zip(at[:-1], at[1:], ("domain", "sizes", "rows, then iterations", "connectivity")):
        ax.plot([a + 0.25, b - 0.25], [-0.62, -0.62], color=EDGE, lw=1.4, clip_on=False)
        ax.text((a + b) / 2, -0.70, words, ha="center", va="bottom", fontsize=9.6)
    ax.add_patch(Rectangle((0, -0.36), at[2], 1.72, facecolor="#eef2f4", edgecolor="#b9c3cb", lw=0.6))
    ax.text(at[2] / 2, 0.5, "threads", fontsize=9.6, color=SOFT, ha="center", va="center", linespacing=1.5)
    label(fig, 0.033, 0.955, "When each tile was processed", "Each box is one tile. A worker that finishes a tile takes the next one.", 15)
    bx = fig.add_axes([0.735, 0.175, 0.245, 0.545])
    for k, (name, old, new) in enumerate(BEFORE_AFTER):
        bx.barh(k - 0.19, old, 0.34, color="#cfd6db", edgecolor=EDGE, lw=0.6)
        bx.barh(k + 0.19, new, 0.34, color="#2f6db5", edgecolor=EDGE, lw=0.6)
        bx.text(old + 6, k - 0.19, f"{old} s", va="center", fontsize=9.6, color=SOFT)
        bx.text(new + 6, k + 0.19, f"{new} s", va="center", fontsize=9.6, fontweight="bold")
    bx.set_yticks(range(3), [b[0].replace(", ", "\n") for b in BEFORE_AFTER], fontsize=9.8, color=INK)
    bx.set_ylim(2.55, -0.55)
    bx.set_xlim(0, 325)
    bx.set_xticks([])
    for s in ("top", "right", "bottom"):
        bx.spines[s].set_visible(False)
    bx.tick_params(length=0)
    label(fig, 0.675, 0.955, "Time to generate a mesh", "507,000 nodes. Grey: version 1.7. Blue: 1.8 (tiles).", 15)
    save(fig, "parallel_time.png")


if __name__ == "__main__":
    args = sys.argv[1:]
    keep = None
    if "--keep" in args:
        keep = Path(args.pop(args.index("--keep") + 1))
        args.remove("--keep")
    if len(args) < 3:
        raise SystemExit(__doc__)
    Z = smooth(G.load_layer(args[2]))
    if keep is not None and keep.exists():
        M = dict(np.load(keep))
    else:
        M = make(G.load_layer(args[0]), G.load_layer(args[1]), Z)
        if keep is not None:
            np.savez(keep, **M)
    print(f"{len(M['P']):,} nodes, {len(M['T']):,} elements")
    # where to look closely: the corner of the first cut with the most water round it, and the East River where two tiles meet
    M["glass"] = _corner(M, cut(M, 1)[2])
    M["bridge"] = _place(M, -73.9721, 40.7131)
    for what in args[3:] or ("hero", "ways", "tiles", "halo", "time"):
        {"hero": lambda: hero(M, Z), "ways": ways, "tiles": lambda: three_turns(M), "halo": lambda: halo(M), "time": lambda: times(M)}[what]()
    crew.close()
