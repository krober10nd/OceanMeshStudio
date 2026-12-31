"""Makes the pictures of docs/MESHING.md.

    python docs/tools/meshing_pictures.py [hero] [distance] [rows] [lines] [steps] [workflow] [--numbers compare.json]

Everything shown is made by the program's own functions on made-up places (the sample harbor, a small bay): the signed distance, the rows as they are laid, the lines
and the meshes; nothing is touched up.  steps: from the numbers of docs/tools/compare_starts.py --json.  Needs matplotlib, Pillow and the Montserrat font (see
parallel_pictures.py).

Author: Keith Roberts.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1])]
from parallel_pictures import INK, SOFT, frame, plt, save                   # noqa: E402  (the same look)
from matplotlib.collections import LineCollection, PolyCollection           # noqa: E402
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap         # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch                       # noqa: E402

import compare_starts as CS                                                 # noqa: E402
from oceanmeshstudio import front as FR                                     # noqa: E402
from oceanmeshstudio import meshgen as MG                                   # noqa: E402
from oceanmeshstudio import regular as RG                                   # noqa: E402
from oceanmeshstudio.constraints import build_constraints                   # noqa: E402
from oceanmeshstudio.domain import Domain, Nest                             # noqa: E402
from oceanmeshstudio.edgefx import SizeOptions, build_size                  # noqa: E402

FRONT, CHANCE, WATER, LAND, GRID = "#1f6fb2", "#d9782f", "#dcebf5", "#ece7d8", "#2c4a63"


def head(fig, x, y, title, words="", size=13):
    fig.text(x, y, title, fontsize=size, fontweight="bold", va="top")
    if words:
        fig.text(x, y - 0.0215 * size / fig.get_figheight(), words, fontsize=size * 0.76, color=SOFT, va="top", linespacing=1.45)


def drawn(ax, P, t, colour=WATER, lw=0.5, z=1):
    ax.add_collection(PolyCollection(P[t], facecolors=colour, edgecolors=GRID, linewidths=lw, zorder=z))


def shore(ax, D, lw=1.6):
    ax.add_collection(LineCollection(np.stack([D.A, D.B], axis=1), colors=INK, linewidths=lw, zorder=4, capstyle="round"))


def finished(D, S, start):
    return CS.chain(D, S, start)[-1][1]


# ----------------------------------------------------------------------------- the lead picture
def hero():
    D = CS.island()
    S = build_size(D)
    fig = plt.figure(figsize=(12.6, 6.5))
    c = D.from_lonlat(np.array([[-69.862, 40.012]]))[0]
    box = (c[0] - 2300, c[0] + 2300, c[1] - 1950, c[1] + 1950)
    for k, (start, title) in enumerate((("random", "Points at random, moved by forces"), ("front", "Points laid in rows, then forces"))):
        m = finished(D, S, start)
        P, v, inner = D.from_lonlat(m.xy), m.valence, ~m.boundary_nodes
        ax = fig.add_axes([0.01 + 0.495 * k, 0.015, 0.485, 0.80])
        ax.set_facecolor(LAND)
        frame(ax, box)
        drawn(ax, P, m.tri, lw=0.45)
        shore(ax, D)
        for ok, colour in ((v < 6, FRONT), (v > 6, CHANCE)):
            q = P[inner & ok]
            ax.scatter(*q.T, s=21, color=colour, edgecolors="white", linewidths=0.6, zorder=5)
        x = P[inner]
        near = (x[:, 0] > box[0]) & (x[:, 0] < box[1]) & (x[:, 1] > box[2]) & (x[:, 1] < box[3])
        six = (v[inner][near] == 6).mean()
        head(fig, 0.012 + 0.495 * k, 0.905, title, f"{100 * six:.0f}% of the interior nodes shown here have six neighbours", 13.5)
    fig.text(0.012, 0.985, "Where the regular pattern breaks", fontsize=19, fontweight="bold", va="top")
    for x, colour, words in ((0.62, FRONT, "five neighbours or fewer"), (0.80, CHANCE, "seven neighbours or more")):
        fig.add_artist(plt.Line2D([x], [0.962], marker="o", color=colour, markersize=7, linestyle=""))
        fig.text(x + 0.011, 0.962, words, fontsize=10, va="center")
    save(fig, "meshing_hero.png")


# ----------------------------------------------------------------------------- a small bay, to see single elements in
def bay(line=True, h0=420.0):
    """A bay with an island and one line across it, coarse enough for every element to show."""
    x = np.linspace(-70.10, -69.90, 220)
    coast = np.c_[x, 40.052 + 0.012 * np.sin(31.0 * (x + 70)) + 0.004 * np.sin(110 * (x + 70)) - 0.022 * np.exp(-((x + 69.965) / 0.012) ** 2)]
    land = np.vstack([coast, [[-69.90, 40.2], [-70.10, 40.2]]])
    w = np.linspace(0, 2 * np.pi, 80, endpoint=False)
    isle = np.c_[-70.035 + 0.0105 * np.cos(w), 40.005 + 0.0062 * np.sin(w) + 0.002 * np.cos(2 * w)]
    s = np.linspace(0, 1, 60)
    road = np.c_[-70.012 + 0.072 * s, 39.986 + 0.030 * s + 0.004 * np.sin(5 * s)]
    more = {"constraints": [CS.layer("line", [road], False)]} if line else {}
    return Domain([Nest("bay", [np.array([[-70.08, 39.97], [-69.92, 39.97], [-69.92, 40.1], [-70.08, 40.1]])], [CS.layer("land", [land, isle], True)], h0=h0,
                        size=SizeOptions(dis=0.12, max_el=950.0), window=0, min_area=0.0, **more)])


def view(D, pad=250.0):
    q = np.vstack([D.A, D.B])
    lo, hi = q.min(axis=0) - pad, q.max(axis=0) + pad
    return lo[0], hi[0], lo[1], hi[1]


def distance():
    D = bay(False)
    S = build_size(D)
    b = view(D)
    wide = b[1] - b[0]
    fig = plt.figure(figsize=(12.6, 4.45))
    axes = [fig.add_axes([x, 0.02, 0.32, 0.80]) for x in (0.008, 0.340, 0.672)]
    # 1: the field
    gx, gy = np.meshgrid(np.linspace(b[0], b[1], 520), np.linspace(b[2], b[3], 420))
    d = D.sdf(np.c_[gx.ravel(), gy.ravel()]).reshape(gx.shape)
    top = np.nanmax(np.where(np.isfinite(d), np.abs(d), 0))
    d = np.where(np.isfinite(d), d, top)
    cm = LinearSegmentedColormap.from_list("d", ["#174f80", "#7fb0d6", "#f4f4f2", "#e0b48f", "#a65218"])
    ax = axes[0]
    ax.pcolormesh(gx, gy, d, cmap=cm, norm=TwoSlopeNorm(0, -2600, 2600), shading="auto", rasterized=True)
    c = ax.contour(gx, gy, d, levels=[-2000, -1500, -1000, -500, 500, 1000], colors=INK, linewidths=0.55, linestyles="solid", alpha=0.55)
    ax.clabel(c, levels=[-2000, -1000, 1000], fmt=lambda v: f"{v:+.0f} m".replace("-", "\u2212"), fontsize=8)
    head(fig, 0.008, 0.975, "The signed distance", "Metres to the nearest boundary: negative in the\nwater to be meshed, positive outside, zero on it.")
    # 2: the forces: a node that has left the water is put back on the nearest boundary point
    ax = axes[1]
    ax.set_facecolor(LAND)
    rng = np.random.default_rng(5)
    q = np.c_[rng.uniform(b[0], b[1], 9000), rng.uniform(b[2], b[3], 9000)]
    s = D.sdf(q)
    ax.contourf(gx, gy, d, levels=[-1e9, 0], colors=[WATER])
    out = q[(s > 330) & (s < 900) & (q[:, 1] > b[2] + 900) & (q[:, 1] < b[3] - 200) & (q[:, 0] > b[0] + 500) & (q[:, 0] < b[1] - 500)]
    keep = FR._chosen(out, np.full(len(out), 1100.0), np.arange(len(out), dtype=float))
    out = out[keep]
    back = D.project(out)
    for u, v in zip(out, back):
        ax.annotate("", v, u, arrowprops=dict(arrowstyle="-|>", color=CHANCE, lw=1.4, shrinkA=2, shrinkB=0), zorder=6)
    ax.scatter(*out.T, s=26, facecolors="white", edgecolors=CHANCE, linewidths=1.4, zorder=7)
    ax.scatter(*back.T, s=20, color=CHANCE, zorder=7)
    head(fig, 0.340, 0.975, "In the force steps", "A node pushed out of the water (distance above zero)\nis moved to the nearest point of the boundary.")
    # 3: the front: a place counts only if it is far enough inside
    ax = axes[2]
    ax.set_facecolor(LAND)
    h = S(np.c_[gx.ravel(), gy.ravel()]).reshape(gx.shape)
    ax.contourf(gx, gy, d + FR.SHORE * h, levels=[-1e9, 0], colors=[WATER])
    ax.contourf(gx, gy, np.where(d < 0, d + FR.SHORE * h, np.nan), levels=[0, 1e9], colors=["#f0cdb1"])
    F = first(D, S)
    ax.scatter(*F.p[FR.GHOSTS:].T, s=9, color=INK, zorder=6)
    ax.scatter(*F.x.T, s=17, color=FRONT, zorder=7)
    head(fig, 0.672, 0.975, "In the front", "A new point (blue) must be at least 0.45 of the element\nsize inside. It may not enter the orange band.")
    for ax in axes:
        frame(ax, b)
        shore(ax, D)
    save(fig, "meshing_distance.png")


def first(D, S, cs=None):
    """The front before its first row, on all nodes of the boundary and the lines at once."""
    fixed = cs.points if cs is not None and len(cs.segs) else np.zeros((0, 2))
    p = np.vstack([fixed, FR.first_row(D, S, fixed)])
    on = np.ones(len(p), bool)
    return FR._Front(D, S, p, S(p), on, on)


def rows():
    D = bay()
    S = build_size(D)
    cs = build_constraints(D, S)
    b = view(D)
    fig = plt.figure(figsize=(12.6, 11.0))
    F, at = first(D, S, cs), []
    n = 0
    at.append((0, F.p.copy(), F.T.tri.copy(), F.large.copy()))
    while F.row():
        n += 1
        at.append((n, F.p.copy(), F.T.tri.copy(), F.large.copy()))
    m = finished(D, S, "front")
    show = [at[0], at[1], at[3], None]
    words = [("1. Nodes on the boundary and the lines", "Spaced by the size function; corners kept."), ("2. The first row", "One point over each edge, on both sides of the line."),
             ("3. After three rows", "Blue: elements of the size asked for. White: still to be filled."), ("4. The finished mesh", f"All {at[-1][0]} rows, a few steps of the forces, connections evened out.")]
    for k, (a, (t1, t2)) in enumerate(zip(show, words)):
        x, y = 0.008 + 0.498 * (k % 2), 0.505 - 0.497 * (k // 2)
        ax = fig.add_axes([x, y + 0.006, 0.486, 0.432])
        ax.set_facecolor(LAND)
        if a is not None:
            _, p, t, large = a
            ok = (t >= FR.GHOSTS).all(axis=1)
            t, large = t[ok], large[ok]
            wet = D.sdf(p[t].mean(axis=1)) < 0
            drawn(ax, p, t[wet & large], "white", 0.25)
            drawn(ax, p, t[wet & ~large], "#bcd8ec", 0.7, 2)
            ax.scatter(*p[FR.GHOSTS:].T, s=8, color=INK, zorder=6)
            if a[0]:
                new = p[len(show[k - 1][1]):]
                ax.scatter(*new.T, s=15, color=FRONT, zorder=7)
        else:
            drawn(ax, D.from_lonlat(m.xy), m.tri, "#bcd8ec", 0.7)
        P = cs.points[cs.segs]
        ax.add_collection(LineCollection(P, colors=CHANCE, linewidths=2.2, zorder=5))
        shore(ax, D)
        frame(ax, b)
        head(fig, x, y + 0.487, t1, t2, 13)
    save(fig, "meshing_rows.png")


# ----------------------------------------------------------------------------- lines that meet
def lines():
    s = np.linspace(0, 1, 90)
    river = np.c_[-70.075 + 0.15 * s, 40.0 + 0.009 * np.sin(5 * s)]
    a = np.c_[-70.055 + 0.052 * s, 40.028 - 0.0215 * s ** 0.8]
    b_ = np.c_[-69.985 + 0.030 * s, 39.975 + 0.050 * s]
    fig = plt.figure(figsize=(12.6, 4.25))
    for k, (how, t1, t2) in enumerate((("apart", "Kept apart, as before", "The shorter line stops where it comes within half an element\nof the longer one."),
                                       ("share", "Sharing nodes", "Lines that meet, cross or run side by side use the same nodes.\nDashed: the lines as given."))):
        D = Domain([Nest("bay", [np.array([[-70.08, 39.97], [-69.92, 39.97], [-69.92, 40.03], [-70.08, 40.03]])], [], h0=330.0, size=SizeOptions(max_el=520.0),
                         constraints=[CS.layer("lines", [river, a, b_], False)])])
        S = build_size(D)
        cs = build_constraints(D, S, meeting=how)
        m = RG.finish(MG.generate(D, S, constraints=cs, clean=False), D, S, short=RG.SHORT)[0]
        ax = fig.add_axes([0.008 + 0.498 * k, 0.015, 0.486, 0.80])
        P = D.from_lonlat(m.xy)
        drawn(ax, P, m.tri, lw=0.55)
        for q in (river, a, b_):
            ax.plot(*D.from_lonlat(q).T, color=INK, lw=1.0, ls=(0, (4, 3)), zorder=4)
        e = m.constraints[m.constraint_edges_present()]
        ax.add_collection(LineCollection(P[e], colors=CHANCE, linewidths=2.8, zorder=5, capstyle="round"))
        c = D.from_lonlat(np.array([[-70.000, 40.0035]]))[0]
        frame(ax, (c[0] - 4300, c[0] + 4300, c[1] - 2300, c[1] + 2300))
        head(fig, 0.008 + 0.498 * k, 0.972, t1, t2, 12.5)
    save(fig, "meshing_lines.png")


# ----------------------------------------------------------------------------- what each step adds
def steps(numbers):
    N = json.loads(Path(numbers).read_text())
    names = [("harbor", "Sample harbor"), ("island", "Island in open water"), ("lines", "The island with 60 lines"), ("globe", "Globe with three nests")]
    names = [n for n in names if n[0] in N]
    fig = plt.figure(figsize=(12.6, 4.1))
    w = 0.94 / len(names)
    lo = 60
    for k, (n, title) in enumerate(names):
        ax = fig.add_axes([0.045 + w * k, 0.16, w - 0.028, 0.60])
        ends = {}
        for start, colour in (("random", CHANCE), ("front", FRONT)):
            y = [100 * s["six"] for s in N[n][start]]
            ax.plot(range(3), y, color=colour, lw=2, marker="o", markersize=8, markeredgecolor="white", markeredgewidth=1.5, zorder=3)
            ends[start] = y
        for i in (0, 2):
            up, down = max(ends, key=lambda s: ends[s][i]), min(ends, key=lambda s: ends[s][i])
            ax.annotate(f"{ends[up][i]:.0f}%", (i, ends[up][i]), xytext=(0, 9), textcoords="offset points", ha="center", fontsize=9.5)
            ax.annotate(f"{ends[down][i]:.0f}%", (i, ends[down][i]), xytext=(0, -17), textcoords="offset points", ha="center", fontsize=9.5)
        ax.set_xlim(-0.35, 2.35)
        ax.set_ylim(lo, 100)
        ax.set_xticks(range(3), ["points and\nforces", "evened\nout", "worst\nmended"], fontsize=8.8)
        ax.set_yticks([60, 70, 80, 90, 100], ["60%", "70%", "80%", "90%", "100%"] if k == 0 else [""] * 5, fontsize=9)
        ax.grid(axis="y", color="#e4e8ec", lw=0.8, zorder=0)
        ax.tick_params(length=0)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.set_title(title, fontsize=11, loc="left", fontweight="bold", color=INK, pad=8)
    fig.text(0.012, 0.965, "Interior nodes with six neighbours after each step", fontsize=15, fontweight="bold", va="top")
    for x, colour, words in ((0.58, CHANCE, "points at random"), (0.735, FRONT, "points laid in rows (the default)")):
        fig.add_artist(plt.Line2D([x, x + 0.022], [0.935, 0.935], color=colour, lw=2.4))
        fig.text(x + 0.029, 0.935, words, fontsize=10.5, va="center")
    save(fig, "meshing_steps.png")


# ----------------------------------------------------------------------------- the whole way from data to model files
def workflow():
    fig = plt.figure(figsize=(12.6, 6.9))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 126)
    ax.set_ylim(0, 69)
    ax.set_axis_off()

    def box(x, y, w, h, title, words, colour="white", edge="#9aa7b3", code=""):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.0", facecolor=colour, edgecolor=edge, linewidth=1.2))
        ax.text(x + 1.4, y + h - 1.5, title, fontsize=11.5, fontweight="bold", va="top")
        ax.text(x + 1.4, y + h - 4.6, words, fontsize=8.9, color=SOFT, va="top", linespacing=1.45)
        if code:
            ax.text(x + 1.4, y + 1.2, code, fontsize=8.2, color=INK, va="bottom", family="DejaVu Sans Mono")

    def arrow(a, b):
        ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.4, shrinkA=0, shrinkB=0, mutation_scale=13))
    ax.text(2, 66.8, "From data to model files", fontsize=17, fontweight="bold", va="top")
    y, h, w, g = 45.5, 15, 28.2, 3.1
    X = [2 + k * (w + g) for k in range(4)]
    box(X[0], y, w, h, "1  Data and nests", "shorelines, elevation models,\noutlines, weirs, lines to keep;\nh0 for each nest", code="geodata.py  crs.py")
    box(X[1], y, w, h, "2  Domain", "where the water is: one signed\ndistance for all nests", "#e6f0f8", FRONT, "domain.py")
    box(X[2], y, w, h, "3  Element sizes", "distance, feature size, wavelength,\nslope, channels; smooth growth", "#e6f0f8", FRONT, "edgefx.py")
    box(X[3], y, w, h, "4  Constraint sets", "lines resampled by the sizes;\nlines that meet share nodes", "#e6f0f8", FRONT, "constraints.py  meeting.py")
    for k in range(3):
        arrow((X[k] + w + 0.3, y + h / 2), (X[k + 1] - 0.3, y + h / 2))
    # generation
    ax.add_patch(FancyBboxPatch((2, 20.5), 122, 20.3, boxstyle="round,pad=0,rounding_size=1.2", facecolor="#f3f6f8", edgecolor=INK, linewidth=1.4))
    ax.text(3.6, 39.4, "5  Generation", fontsize=11.5, fontweight="bold", va="top")
    ax.text(21, 39.2, "asks the domain for distances and the size function for sizes, at any point, at every step", fontsize=8.9, color=SOFT, va="top")
    ww, gg = 22.0, 2.3
    Z = [3.6 + k * (ww + gg) for k in range(5)]
    for x, t, s, c in zip(Z, ("Boundary nodes", "Front, in tiles", "Forces", "Evening out", "Worst first"),
                          ("spaced by size, corners kept", "rows from the shoreline\nand from both sides of lines", "about 10 to 20 steps close\nthe seams between fronts", "six neighbours wherever\nit makes elements better", "angles under 30 degrees;\nwhat is left is listed"),
                          ("front.py", "front.py  tiles.py", "meshgen.py", "regular.py", "pipeline.py")):
        box(x, 22.3, ww, 13.4, t, s, code=c)
    for k in range(4):
        arrow((Z[k] + ww + 0.2, 29), (Z[k + 1] - 0.2, 29))
    arrow((X[3] + w / 2, y - 0.3), (X[3] + w / 2, 41.1))
    # afterwards
    y, h = 3, 12.8
    box(X[0], y, w, h, "6  Checks and cleaning", "issues listed and shown on the map,\nfixed by hand or automatically", code="issues.py  operators.py")
    box(X[1], y, w, h, "7  Depths", "elevations at the nodes; channels\nchecked and matched", code="geodata.py  carry.py")
    box(X[2], y, w, h, "8  Boundaries, attributes", "ocean, land, rivers, weirs; friction;\ntime step", code="boundary.py  nodal.py")
    box(X[3], y, w, h, "9  Model files", "fort.13, 14, 15, 20 and 22 for the\nAdvanced Circulation model", code="io.py  fort15.py  wind.py")
    arrow((X[0] + w / 2, 20.2), (X[0] + w / 2, y + h + 0.3))
    for k in range(3):
        arrow((X[k] + w + 0.3, y + h / 2), (X[k + 1] - 0.3, y + h / 2))
    save(fig, "meshing_workflow.png")


if __name__ == "__main__":
    a = sys.argv[1:]
    numbers = a[a.index("--numbers") + 1] if "--numbers" in a else None
    want = [x for x in a if not x.startswith("--") and x != numbers] or ["hero", "distance", "rows", "lines", "workflow"] + (["steps"] if numbers else [])
    for n in want:
        steps(numbers) if n == "steps" else globals()[n]()
