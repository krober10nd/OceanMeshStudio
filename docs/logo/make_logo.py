"""Usage: python make_logo.py path/to/GSHHS_f_L1.shp [output_folder]   (needs matplotlib, fonttools and the Montserrat
variable font; set MONTSERRAT to its path if it is not in the default place)

OceanMeshStudio logo: a meshed globe as the O (after the OceanMesh2D logo), now with a finished multiscale
mesh, topographic land and a closed ring of elements around it, followed by the wordmark "ceanMeshStudio"."""
import sys
import numpy as np
from scipy import ndimage
from scipy.spatial import Delaunay
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Circle
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2]))
from oceanmeshstudio import geodata as G

OUT = (sys.argv[2] if len(sys.argv) > 2 else ".").rstrip("/") + "/"
rng = np.random.default_rng(7)
LON0, LAT0 = -42.0, 20.0                       # the Atlantic, as in the OceanMesh2D logo
D2R = np.pi / 180

# ---------------------------------------------------------------- land mask on a lon/lat grid
shore = G.load_layer(sys.argv[1])
RES = 0.1
lon = np.arange(-180 + RES / 2, 180, RES); lat = np.arange(-90 + RES / 2, 90, RES)
# GSHHS level 1 is land outlines only, so filling every ring gives the land mask; Agg does the rasterising
from matplotlib.backends.backend_agg import FigureCanvasAgg
W, H = len(lon), len(lat)
fg = plt.figure(figsize=(W / 100, H / 100), dpi=100); FigureCanvasAgg(fg)
ax0 = fg.add_axes([0, 0, 1, 1]); ax0.set_axis_off(); ax0.set_xlim(-180, 180); ax0.set_ylim(-90, 90)
polys = [np.asarray(p, float)[:, :2] for p in shore.parts if len(p) > 3]
ax0.add_collection(PolyCollection(polys, facecolors="k", edgecolors="none", antialiaseds=False))
fg.canvas.draw()
buf = np.asarray(fg.canvas.buffer_rgba())[:, :, 0]
land = (buf < 128)[::-1]
plt.close(fg)
print("land fraction", land.mean().round(3))

# ---------------------------------------------------------------- orthographic globe raster (radius 1)
def inverse(x, y):
    rho = np.hypot(x, y); c = np.arcsin(np.clip(rho, 0, 1))
    with np.errstate(invalid="ignore", divide="ignore"):
        la = np.arcsin(np.cos(c) * np.sin(LAT0 * D2R) + np.where(rho > 0, y * np.sin(c) * np.cos(LAT0 * D2R) / rho, 0))
        lo = LON0 * D2R + np.arctan2(x * np.sin(c), rho * np.cos(c) * np.cos(LAT0 * D2R) - y * np.sin(c) * np.sin(LAT0 * D2R))
    return (lo / D2R + 540) % 360 - 180, la / D2R
N = 1400
ax_ = np.linspace(-1, 1, N)
X, Y = np.meshgrid(ax_, ax_[::-1])
disk = X ** 2 + Y ** 2 <= 1
LOg, LAg = inverse(X, Y)
ii = np.clip(np.searchsorted(lat, LAg) - 1, 0, len(lat) - 1); jj = np.clip(np.searchsorted(lon, LOg) - 1, 0, len(lon) - 1)
img_land = land[ii, jj] & disk
cell = 2 / (N - 1)
d_sea = ndimage.distance_transform_edt(~img_land) * cell        # distance to land, for water
d_land = ndimage.distance_transform_edt(img_land) * cell        # distance to water, for land
dcoast = np.where(img_land, d_land, d_sea)
def sample(F, x, y):
    j = np.clip(np.rint((x + 1) / cell).astype(int), 0, N - 1); i = np.clip(np.rint((1 - y) / cell).astype(int), 0, N - 1)
    return F[i, j]

# ---------------------------------------------------------------- multiscale mesh of the disk (DistMesh-style)
HMIN, HMAX, GRAD = 0.024, 0.15, 0.42
def hfun(x, y):
    d = sample(dcoast, x, y); onland = sample(img_land, x, y)
    return np.minimum(HMAX * np.where(onland, 1.25, 1.0), HMIN + GRAD * d)
# fixed points on the limb
nb = int(2 * np.pi / 0.045)
t = np.linspace(0, 2 * np.pi, nb, endpoint=False)
fixed = np.c_[np.cos(t), np.sin(t)]
# interior points by rejection, density ~ 1/h^2
cand = rng.uniform(-1, 1, (400000, 2)); cand = cand[(cand ** 2).sum(1) < 0.985]
h = hfun(cand[:, 0], cand[:, 1])
keep = rng.random(len(cand)) < 1.155 / h ** 2 / (len(cand) / 4.0)
P = cand[keep]
print("interior points", len(P))
for it in range(45):
    A = np.vstack([fixed, P])
    T = Delaunay(A).simplices
    E = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]); E = np.unique(np.sort(E, 1), axis=0)
    v = A[E[:, 1]] - A[E[:, 0]]; L = np.hypot(*v.T)
    mid = (A[E[:, 0]] + A[E[:, 1]]) / 2
    hb = hfun(mid[:, 0], mid[:, 1])
    L0 = hb * 1.2 * np.sqrt((L ** 2).sum() / (hb ** 2).sum())
    F = np.maximum(L0 - L, 0) / np.maximum(L, 1e-12)
    Fv = v * F[:, None]
    move = np.zeros_like(A)
    np.add.at(move, E[:, 0], -Fv); np.add.at(move, E[:, 1], Fv)
    P = P + 0.2 * move[len(fixed):]
    r = np.hypot(*P.T); out = r > 0.995
    P[out] *= (0.995 / r[out])[:, None]
A = np.vstack([fixed, P]); T = Delaunay(A).simplices
C = A[T].mean(1)
onland = sample(img_land, C[:, 0], C[:, 1])
dc = sample(dcoast, C[:, 0], C[:, 1])
print("elements", len(T), "water", (~onland).sum(), "land", onland.sum())

# ---------------------------------------------------------------- colours (OceanMesh2D palette, topobathy land)
def ramp(s, stops):
    s = np.clip(s, 0, 1); out = np.zeros((len(s), 3))
    xs = [a for a, _ in stops]; cs = np.array([c for _, c in stops], float) / 255
    for k in range(3):
        out[:, k] = np.interp(s, xs, cs[:, k])
    return out
WATER = [(0, (154, 210, 217)), (0.12, (104, 175, 202)), (0.3, (62, 105, 175)), (0.6, (62, 78, 154)), (1, (46, 45, 91))]
LAND = [(0, (102, 153, 102)), (0.35, (126, 170, 104)), (0.7, (176, 178, 120)), (1, (170, 140, 100))]
jit = rng.normal(0, 0.035, len(T))
wcol = ramp(np.sqrt(dc / 0.5) + jit, WATER)
lcol = ramp(dc / 0.25 + jit * 0.5, LAND)

THEMES = {   # light: for white pages; dark: for dark pages (GitHub dark mode, dark slides)
    "light": dict(limb="#141633", ring=[(0, (154, 210, 217)), (0.5, (62, 105, 175)), (1, (46, 45, 91))], text=("#141633", "#3e69af")),
    # universal: mid-tone lettering readable on white and on dark pages alike (for places that cannot switch)
    "universal": dict(limb="#6f8fb8", ring=[(0, (154, 210, 217)), (0.5, (80, 130, 196)), (1, (62, 105, 175))], text=("#2f6db5", "#3fa0d8")),
    "dark": dict(limb="#d6e6f2", ring=[(0, (184, 228, 234)), (0.5, (104, 160, 214)), (1, (70, 112, 186))], text=("#eef3f9", "#7db3ea")),
}

def draw_globe(ax, cx, cy, R, lw=0.35, theme="light"):
    th = THEMES[theme]
    tri = A[T] * R + [cx, cy]
    ax.add_collection(PolyCollection(tri[onland], facecolors=lcol[onland], edgecolors=lcol[onland], linewidths=0.4, zorder=2))
    ax.add_collection(PolyCollection(tri[~onland], facecolors=wcol[~onland], edgecolors="#141633", linewidths=lw, zorder=3))
    ax.add_patch(Circle((cx, cy), R, fill=False, edgecolor=th["limb"], linewidth=lw * 3.2, zorder=4))
    # the closed ring: a strip of triangles all the way round (the mesh is complete)
    n = 96
    r0, r1 = R * 1.075, R * 1.155
    a = np.linspace(0, 2 * np.pi, n, endpoint=False) + np.pi / 2
    ins = np.c_[np.cos(a), np.sin(a)] * r0 + [cx, cy]
    a2 = a + np.pi / n
    outs = np.c_[np.cos(a2), np.sin(a2)] * r1 + [cx, cy]
    tris, cols = [], []
    ring = ramp(0.5 - 0.5 * np.cos(np.linspace(0, 2 * np.pi, n, endpoint=False)), th["ring"])
    for k in range(n):
        k1 = (k + 1) % n
        tris.append([ins[k], ins[k1], outs[k]]); cols.append(ring[k])
        tris.append([outs[k], ins[k1], outs[k1]]); cols.append(ring[k] * 0.82 + 0.18)
    ax.add_collection(PolyCollection(tris, facecolors=cols, edgecolors="#141633", linewidths=lw * 0.9, zorder=3))

# ---------------------------------------------------------------- wordmark
from fontTools.ttLib import TTFont
from fontTools.varLib import instancer
import os
f = TTFont(os.environ.get("MONTSERRAT", "/usr/share/fonts/truetype/google-fonts/ofl/montserrat/Montserrat[wght].ttf"))  # Montserrat variable font (SIL Open Font Licence)
instancer.instantiateVariableFont(f, {"wght": 700}, inplace=True)
f.save(OUT + "Montserrat-Bold-static.ttf")
fp = FontProperties(fname=OUT + "Montserrat-Bold-static.ttf")

def wordmark(ax, x0, base, size, gap, theme="light"):
    c1, c2 = THEMES[theme]["text"]
    p1 = TextPath((0, 0), "ceanMesh", size=size, prop=fp)
    p2 = TextPath((0, 0), "Studio", size=size, prop=fp)
    w1 = p1.get_extents().x1
    for path, dx, col in ((p1, 0, c1), (p2, w1 + gap, c2)):
        verts = path.vertices + [x0 + dx, base]
        ax.add_patch(PathPatch(MPath(verts, path.codes), facecolor=col, edgecolor=col, linewidth=size * 0.055,
                               joinstyle="round", capstyle="round", zorder=5))
    return x0 + w1 + gap + p2.get_extents().x1

def save(fig, name, dpi_png):
    for ext in ("svg", "png"):
        fig.savefig(OUT + f"{name}.{ext}", transparent=True, dpi=dpi_png if ext == "png" else None,
                    metadata={"Date": None} if ext == "svg" else None)
    plt.close(fig)

plt.rcParams["svg.fonttype"] = "path"
plt.rcParams["svg.hashsalt"] = "oceanmeshstudio"

R = 1.0
size = 1.18
for theme, sfx in (("light", ""), ("dark", "_dark"), ("universal", "_universal")):
    # full logo: globe as the O, text baseline near the globe's bottom (as in the original)
    fig = plt.figure(figsize=(11.6, 2.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off(); ax.set_aspect("equal")
    draw_globe(ax, 0, 0, R, theme=theme)
    end = wordmark(ax, R * 1.22, -R * 0.86, size, 0.06, theme=theme)
    ax.set_xlim(-R * 1.2, end + 0.05); ax.set_ylim(-R * 1.2, R * 1.2)
    fig.set_size_inches(2.4 * (end + 0.05 + R * 1.2) / (2.4 * R), 2.4)
    save(fig, "oceanmeshstudio_logo" + sfx, 160)
    # icon: the globe and its ring
    fig = plt.figure(figsize=(4, 4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off(); ax.set_aspect("equal")
    draw_globe(ax, 0, 0, 1.0, lw=0.5, theme=theme)
    ax.set_xlim(-1.19, 1.19); ax.set_ylim(-1.19, 1.19)
    save(fig, "oceanmeshstudio_icon" + sfx, 128)
print("done")
