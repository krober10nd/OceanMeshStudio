"""A quality report of a mesh: one page (HTML, everything in the one file) with its numbers, pictures, checks, settings and sources, to keep with the
mesh, print, or send to someone who has to rely on it.

    from oceanmeshstudio import read_mesh, load_layer
    from oceanmeshstudio.quality_report import write
    write(read_mesh("fort.14"), "fort14_report.html", title="Harbor mesh", dems=[load_layer("dem.tif")])

Author: Keith Roberts.
"""
from __future__ import annotations

import base64
import math
import struct
import time
import zlib
from html import escape
from pathlib import Path

import numpy as np

from . import quality as Q
from .boundary import list_strings
from .conveyance import Conveyance, Locator, check, summary
from .crs import lonlat_to_merc
from .issues import CATEGORY_INFO, Thresholds, find_issues
from .mesh import Mesh, haversine
from .coarse import sizes
from .timestep import steps

WATER = [(0, (0.74, 0.90, 0.97)), (0.2, (0.48, 0.75, 0.91)), (0.45, (0.22, 0.49, 0.77)), (0.75, (0.09, 0.27, 0.57)), (1, (0.03, 0.10, 0.33))]
LAND = [(0, (0.40, 0.66, 0.35)), (0.25, (0.63, 0.76, 0.42)), (0.5, (0.85, 0.80, 0.53)), (0.75, (0.65, 0.49, 0.31)), (1, (0.96, 0.95, 0.93))]
_VIRIDIS = np.array([[0.2777, 0.0054, 0.3341], [0.1051, 1.4046, 1.3846], [-0.3309, 0.2148, 0.0951], [-4.6342, -5.7991, -19.3324],
                     [6.2283, 14.1799, 56.6906], [4.7764, -13.7451, -65.3530], [-5.4355, 4.6459, 26.3124]])


# ----------------------------------------------------------------------------- colours and pictures (the viewer's own)
def _stops(t, table):
    x = [s[0] for s in table]
    return np.stack([np.interp(t, x, [s[1][i] for s in table]) for i in range(3)], axis=-1)


def _ryg(t):
    t = np.clip(np.asarray(t, float), 0, 1)
    a, b = t, t - 0.5
    return np.where((t < 0.5)[..., None], np.stack([0 * a + 0.84, 0.19 + 1.3 * a, 0 * a + 0.15], -1), np.stack([0.84 - 1.3 * b, 0.84 - 0.2 * b, 0.15 + 0.2 * b], -1))


def _viridis(t):
    t = np.clip(np.asarray(t, float), 0, 1)[..., None]
    v = _VIRIDIS[6] + 0 * t
    for k in range(5, -1, -1):
        v = _VIRIDIS[k] + t * v
    return np.clip(v, 0, 1)


def _topo(z, lo, hi):
    z = np.asarray(z, float)
    return np.where((z < 0)[..., None], _stops(np.clip(z / min(lo, -1e-9), 0, 1), WATER), _stops(np.clip(z / max(hi, 1e-9), 0, 1), LAND))


def _png(rgb):
    a = (np.clip(rgb, 0, 1) * 255 + 0.5).astype(np.uint8)
    h, w = a.shape[:2]
    raw = np.concatenate([np.zeros((h, 1), np.uint8), a.reshape(h, -1)], axis=1).tobytes()
    part = lambda k, d: struct.pack(">I", len(d)) + k + d + struct.pack(">I", zlib.crc32(k + d))
    return b"\x89PNG\r\n\x1a\n" + part(b"IHDR", struct.pack(">2I5B", w, h, 8, 2, 0, 0, 0)) + part(b"IDAT", zlib.compress(raw, 6)) + part(b"IEND", b"")


class Canvas:
    """The mesh on a grid of pixels: which element is at each, and how close to the element's sides."""

    def __init__(self, plane, tri, up, width=900, tallest=1000):
        """plane: the nodes on the map; up: whether its second coordinate grows upward."""
        lo, hi = plane.min(axis=0), plane.max(axis=0)
        span = np.maximum(hi - lo, 1e-12)
        lo, hi = lo - 0.015 * span.max(), hi + 0.015 * span.max()
        self.scale = min(width / (hi - lo)[0], tallest / (hi - lo)[1])
        self.w, self.h = (max(int(round(v * self.scale)), 2) for v in hi - lo)
        x, y = lo[0] + (np.arange(self.w) + 0.5) / self.scale, lo[1] + (np.arange(self.h) + 0.5) / self.scale
        self.lo, self.hi = lo, hi
        T = plane[tri]
        far = np.ptp(T[:, :, 0], axis=1) > 0.5 * span[0] if span[0] > 0.5 and not up else np.zeros(len(T), bool)      # across 180 degrees
        self.rows = np.flatnonzero(~far)
        T = T[self.rows]
        yy = y[::-1] if up else y
        e, W = Locator(T)(np.c_[np.tile(x, self.h), np.repeat(yy, self.w)])
        k = e >= 0
        self.element = np.full(len(e), -1)
        self.element[k] = self.rows[e[k]]
        self.weights = W
        # distance to the nearest side, pixels: the weight of a corner times its height
        t = T[e[k]]
        A = np.abs((t[:, 1, 0] - t[:, 0, 0]) * (t[:, 2, 1] - t[:, 0, 1]) - (t[:, 1, 1] - t[:, 0, 1]) * (t[:, 2, 0] - t[:, 0, 0]))
        side = np.stack([np.hypot(*(t[:, (i + 1) % 3] - t[:, (i + 2) % 3]).T) for i in range(3)], -1)
        high = A[:, None] / np.maximum(side, 1e-300) * self.scale
        self.line = np.zeros(len(e))
        near = (W[k] * high).min(axis=1)
        self.line[k] = 0.45 * np.clip(1.1 - near, 0, 1) * np.clip((high.min(axis=1) - 4) / 8, 0, 1)                  # sides of small elements would only darken it
        self.k = k

    def picture(self, colour):
        """PNG of the mesh: colour(elements, weights) gives a colour for each pixel in it."""
        out = np.full((len(self.element), 3), 1.0)
        out[self.k] = colour(self.element[self.k], self.weights[self.k])
        out *= (1 - self.line)[:, None]
        return _png(out.reshape(self.h, self.w, 3))


def _uri(png):
    return "data:image/png;base64," + base64.b64encode(png).decode()


# ----------------------------------------------------------------------------- words, tables, charts
def metres(v):
    if v is None or not np.isfinite(v):
        return "–"
    a = abs(v)
    return f"{v / 1000:,.0f} km" if a >= 1e5 else f"{v / 1000:.3g} km" if a >= 1000 else f"{v:.0f} m" if a >= 100 else f"{v:.3g} m"


def _table(head, rows, num=()):
    c = lambda i: ' class="n"' if i in num else ""
    return ("<table>" + ("<tr>" + "".join(f"<th{c(i)}>{escape(str(h))}</th>" for i, h in enumerate(head)) + "</tr>" if head else "")
            + "".join("<tr>" + "".join(f"<td{c(i)}>{v if isinstance(v, _Html) else escape(str(v))}</td>" for i, v in enumerate(r)) + "</tr>" for r in rows) + "</table>")


class _Html(str):
    """Text that is markup already."""


def _bars(title, note, counts, colours, ticks, marks=()):
    """A histogram as SVG.  ticks, marks: (place from 0 to 1, text)."""
    W, H, top, base = 340, 128, 20, 104
    n, most = len(counts), max(max(counts), 1)
    hexa = lambda c: "#%02x%02x%02x" % tuple(int(np.clip(v, 0, 1) * 255) for v in c)
    s = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{escape(title)}">']
    for i, c in enumerate(counts):
        if c:
            h = max((base - top) * c / most, 1.0)
            s.append(f'<rect x="{10 + i * (W - 20) / n:.1f}" y="{base - h:.1f}" width="{(W - 20) / n - 0.6:.1f}" height="{h:.1f}" fill="{hexa(colours(i))}"/>')
    s.append(f'<line x1="10" x2="{W - 10}" y1="{base}" y2="{base}" stroke="#9a978e"/>')
    for x, t in marks:
        X = 10 + x * (W - 20)
        s.append(f'<line x1="{X:.1f}" x2="{X:.1f}" y1="{top - 6}" y2="{base}" stroke="#333" stroke-dasharray="3 3"/><text x="{X + 3:.1f}" y="{top - 1}">{escape(t)}</text>')
    for x, t in ticks:
        a = "start" if x < 0.05 else "end" if x > 0.95 else "middle"
        s.append(f'<text x="{10 + x * (W - 20):.1f}" y="{base + 15}" text-anchor="{a}">{escape(t)}</text>')
    return f'<figure class="chart"><figcaption><b>{escape(title)}</b> {escape(note)}</figcaption>' + "".join(s) + "</svg></figure>"


def _scale_bar(colour, left, right, middle=None):
    c = np.asarray(colour(np.linspace(0, 1, 24)))
    g = ", ".join("rgb(%d,%d,%d)" % tuple(int(v * 255) for v in np.clip(q, 0, 1)) for q in c)
    return (f'<div class="key"><span>{escape(left)}</span><i style="background:linear-gradient(90deg,{g})"></i><span>{escape(right)}</span></div>'
            + (f'<div class="small">{escape(middle)}</div>' if middle else ""))


NAMES = {"open": "open", "mainland": "mainland", "island": "island", "river": "river", "weir": "weir"}


def limits(th: Thresholds):
    """What each check looks for, in words."""
    return {"low_quality": f"below {th.min_quality:g}", "small_angle": f"below {th.min_angle:g}°", "large_angle": f"above {th.max_angle:g}°",
            "area_change": f"above {100 * th.max_area_change:g}%", "high_valence": f"more than {th.max_valence} elements at a node",
            "low_valence": f"{th.min_valence} elements or fewer at an interior node", "tiny_island": f"{th.tiny_island_nodes} nodes or fewer",
            "courant": f"above {th.max_courant:g} at {th.dt or 0:g} s", "too_coarse": f"Courant number below {th.min_courant:g} at {th.dt or 0:g} s", "steep_slope": f"above {th.max_slope or 0:g}"}


def size_words(z):
    """A nest's size settings (the viewer's form) in words."""
    on = lambda k: z.get(k) not in (None, "", False, 0, "0")
    out = []
    if on("use_fs") and on("fs"):
        out.append(f"{'up to ' if z.get('fs_auto') else ''}{z['fs']} elements across a feature of the shoreline")
    elif z.get("use_dis", True) and on("dis"):
        out.append(f"growing {z['dis']} m for each metre from the shoreline")
    if on("use_wl") and on("wl"):
        out.append(f"{z['wl']} elements to a wave of {z.get('period') or 12.42} hours")
    if on("use_slp") and on("slp"):
        out.append(f"{z['slp']} nodes to a slope length")
    if on("use_ch") and on("ch"):
        out.append(f"channels: depth / size of {z['ch']}, {z.get('min_el_ch') or 100} m or more")
    if on("max_el"):
        out.append(f"at most {z['max_el']} m")
    if on("max_el_land"):
        out.append(f"over land at most {z['max_el_land']} m" + (f", from {z['land_from']} m up" if z.get("land_from") not in (None, "") else ""))
    if on("max_el_ns"):
        out.append(f"near the shore at most {z['max_el_ns']} m")
    if on("g"):
        out.append(f"gradation {z['g']}")
    if on("bounds"):
        out.append(f"bounds by elevation {z['bounds']}")
    if str(z.get("dt", "")).lower() not in ("", "off", "none", "-1"):
        out.append(f"Courant number at most {z.get('cr_max') or 0.5} for a time step of " + ("the tool's choice" if str(z["dt"]) in ("auto", "0") else f"{z['dt']} s"))
    return "; ".join(out) or "none"


def _settings(made):
    """Tables of what a mesh was made with, as recorded when it was generated."""
    L = {str(k): v for k, v in (made.get("layers") or {}).items()}
    name = lambda ids: ", ".join(L.get(str(i), {}).get("name", f"layer {i}") for i in ids or []) or "–"
    rows = [(k + 1, n.get("name") or f"nest {k + 1}", metres(float(n.get("h0") or 1000)), "inside " + name([n["flood"]]) if n.get("flood") not in (None, "") else "–" if n.get("floodplain") in (None, "") else f"{n['floodplain']} m, where water reaches", size_words(n.get("size") or {}))
            for k, n in enumerate(made.get("nests") or [])]
    out = "<h3>Nests</h3>" + _table(["", "Nest", "Smallest size", "Over land up to", "Sizes"], rows)
    if L:
        out += "<h3>Data</h3>" + _table(["Layer", "Used as", "File", "Coordinates", "Resolution"],
                                        [(v.get("name"), v.get("role") or "–", v.get("file") or "drawn in the viewer", v.get("crs") or "–", v.get("resolution") or "–") for v in L.values()])
    if made.get("weirs"):
        out += "<h3>Weirs</h3>" + _table(["Line", "Crest"], [(name([w.get("id")]), f"{w.get('crest', 1):g} m") for w in made["weirs"]])
    return out


STYLE = """
:root{color-scheme:light} body{font:15px/1.5 system-ui,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;color:#1d1d1b;background:#fff;max-width:1060px;margin:0 auto;padding:28px 24px 48px}
h1{font-size:28px;line-height:1.2;margin:0 0 4px} h2{font-size:19px;margin:34px 0 8px;padding-top:12px;border-top:1px solid #dcd9d1} h3{font-size:15px;margin:18px 0 6px}
.small{font-size:13px;color:#5f5d57} .by{color:#5f5d57;margin:0 0 14px} .tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(130px,1fr));gap:10px;margin:18px 0}
.tile{border:1px solid #dcd9d1;border-radius:8px;padding:9px 12px} .tile b{display:block;font-size:20px;line-height:1.3} .tile span{font-size:12.5px;color:#5f5d57} .bad b{color:#b3261e}
table{border-collapse:collapse;width:100%;font-size:13.5px;margin:6px 0 12px} th{text-align:left;font-weight:600;border-bottom:1.5px solid #9a978e} td,th{padding:4px 10px 4px 0;vertical-align:top} td{border-bottom:1px solid #eceae4;overflow-wrap:break-word} .n{text-align:right;font-variant-numeric:tabular-nums}
.bad{color:#b3261e} .ok{color:#2e7d32} .pics{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:18px} figure{margin:0} .wide{margin-top:18px} figure img{width:100%;box-sizing:border-box;border:1px solid #dcd9d1;border-radius:6px;display:block}
figcaption{font-size:13px;margin:0 0 5px} .key{display:flex;gap:8px;align-items:center;font-size:12px;margin-top:5px} .key i{flex:1;height:10px;border-radius:3px} .charts{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:14px}
.chart svg{width:100%} .chart text{font-size:10.5px;fill:#444} .note{border-left:3px solid #1f5f8b;padding:2px 12px;white-space:pre-wrap} footer{margin-top:36px;border-top:1px solid #dcd9d1;padding-top:8px;font-size:12px;color:#5f5d57}
.draft{position:fixed;inset:0;display:flex;align-items:center;justify-content:center;pointer-events:none;font-size:150px;font-weight:700;letter-spacing:.1em;color:rgba(0,0,0,.05);transform:rotate(-30deg)}
@media print{body{max-width:none;padding:0;font-size:11pt} h2{break-after:avoid} figure,tr,.tile{break-inside:avoid} .pics{grid-template-columns:repeat(3,1fr)} *{print-color-adjust:exact;-webkit-print-color-adjust:exact}} @page{margin:16mm}
@media (max-width:560px){.pics{grid-template-columns:1fr}}
"""


def page(mesh: Mesh, *, title=None, by="", note="", draft=False, thresholds=None, issues=None, made=None, history=None, dems=(), channels=None, lonlat=None, cr=0.5,
         level=0.0, extra=(), file=None, coordinates=None, depth_from=None):
    """The report as HTML text.

    title, by, note: what goes at the top; draft: mark it as a draft; thresholds, issues: what the checks look for, and what they found (worked out if not given);
    made: the settings the mesh was generated with; history: its later steps [{"label", "time"}]; dems: elevation models, for the channels; channels: a Conveyance worked
    out already; lonlat: the nodes' positions for a mesh that is not in longitude and latitude; extra: more pictures [(caption, "data:image/png;base64,...")]."""
    from . import build_info
    th = thresholds or Thresholds()
    rep = issues or find_issues(mesh, th)
    q, ang, h = Q.element_quality(mesh), Q.element_angles(mesh).min(axis=1), Q.element_size(mesh)
    if not len(q):
        raise ValueError("the mesh has no elements")
    counts = rep.counts()
    err = sum(n for k, n in counts.items() if CATEGORY_INFO[k][0] == "error")
    warn = sum(n for k, n in counts.items() if CATEGORY_INFO[k][0] == "warning")
    ll = mesh.xy if mesh.geographic else lonlat
    deep = mesh.depth is not None and bool(np.any(mesh.depth))
    title = (title or mesh.title or (Path(file).stem if file else "") or "Mesh").strip()
    out = []
    add = out.append
    # ---- top
    add(f"<h1>{escape(title)}</h1>")
    add('<p class="by">Mesh quality report' + (f" · prepared by {escape(by.strip())}" if by.strip() else "") + f" · {time.strftime('%d %B %Y').lstrip('0')}" + (f" · {escape(Path(file).name)}" if file else "") + ("" if not draft else " · draft") + "</p>")
    if note.strip():
        add(f'<div class="note">{escape(note.strip())}</div>')
    fine = th.model == "schism"                       # a model that needs a Courant number above a limit
    S = (sizes(mesh, th.min_courant, th.velocity) if fine else steps(mesh, cr, th.velocity)) if deep else None
    tile = lambda v, t, bad=False: f'<div class="tile{" bad" if bad else ""}"><b>{escape(v)}</b><span>{escape(t)}</span></div>'
    add('<div class="tiles">' + tile(f"{mesh.n_nodes:,}", "nodes") + tile(f"{mesh.n_elems:,}", "elements") + tile(metres(float(h.min())), f"smallest element; largest {metres(float(h.max()))}")
        + tile(f"{q.mean():.3f}", f"mean quality (1 is best); lowest {q.min():.2f}") + tile(f"{err:,}", "errors", err > 0) + tile(f"{warn:,}", "warnings")
        + (tile(f"{S.now:.3g} s", f"{'smallest' if fine else 'largest'} time step at a Courant number of {th.min_courant if fine else cr:g}") if S else "") + "</div>")
    # ---- where and how large
    lo, hi = mesh.xy.min(axis=0), mesh.xy.max(axis=0)
    rows = []
    if ll is not None:
        a, b = ll.min(axis=0), ll.max(axis=0)
        ew, ns = float(haversine(a[0], (a[1] + b[1]) / 2, b[0], (a[1] + b[1]) / 2)), float(haversine(a[0], a[1], a[0], b[1]))
        rows.append(("Extent", f"longitude {a[0]:.4f} to {b[0]:.4f}, latitude {a[1]:.4f} to {b[1]:.4f}" + (f" ({metres(ew)} by {metres(ns)})" if b[0] - a[0] < 180 else "")))
    else:
        rows.append(("Extent", f"{lo[0]:,.0f} to {hi[0]:,.0f}, {lo[1]:,.0f} to {hi[1]:,.0f}"))
    rows.append(("Coordinates", coordinates or ("longitude and latitude" if mesh.geographic else getattr(mesh, "crs_text", None) or "plane")))
    rows.append(("Area", f"{Q.element_area(mesh).sum() / 1e6:,.1f} km²"))
    rows.append(("Depth", f"{mesh.depth.min():.2f} to {mesh.depth.max():.2f} m (positive down)" + (f", {depth_from}" if depth_from else "") if deep else "none yet"))
    if len(mesh.constraints):
        rows.append(("Kept lines", f"{len(mesh.constraints):,} element edges follow shorelines, levees or other lines that were to be kept"))
    add(_table(None, rows))
    # ---- pictures
    add("<h2>Pictures</h2>")
    if ll is not None:
        C = Canvas(lonlat_to_merc(ll[:, 0], np.clip(ll[:, 1], -84, 84)), mesh.tri, up=False)
    else:
        C = Canvas(mesh.xy, mesh.tri, up=True)
    pics = []
    if deep:
        z = -np.asarray(mesh.depth, float)
        zl, zh = min(float(np.percentile(z, 1)), -0.5), max(float(np.percentile(z, 99)), 0.5)
        pics.append((f"<b>Elevation</b> of the mesh, metres above its datum", C.picture(lambda e, w: _topo((z[mesh.tri[e]] * w).sum(axis=1), zl, zh)),
                     _scale_bar(lambda t: _topo(np.where(t < 0.5, (1 - 2 * t) * zl - 1e-9, (2 * t - 1) * zh), zl, zh), f"{zl:.3g} m", f"{zh:.3g} m", "0 m in the middle of the scale; water below it, land above")))
    hl, hh = np.log(max(float(np.percentile(h, 0.5)), 1e-9)), np.log(float(np.percentile(h, 99.5)))
    hh = max(hh, hl + 0.01)
    pics.append(("<b>Element size</b>", C.picture(lambda e, w: _viridis((np.log(np.maximum(h[e], 1e-9)) - hl) / (hh - hl))), _scale_bar(_viridis, metres(math.exp(hl)), metres(math.exp(hh)), "a logarithmic scale")))
    pics.append(("<b>Element quality</b>", C.picture(lambda e, w: _ryg(q[e])), _scale_bar(_ryg, "0, flat", "1, equal-sided")))
    add('<div class="pics">' + "".join(f'<figure><figcaption>{c}</figcaption><img alt="" src="{_uri(p)}">{k}</figure>' for c, p, k in pics)
        + "</div>" + "".join(f'<figure class="wide"><figcaption>{escape(c)}</figcaption><img alt="" src="{escape(u, quote=True)}"></figure>' for c, u in extra if str(u).startswith("data:image/png;base64,")))
    # ---- quality
    add("<h2>Quality of the elements</h2>")
    a = np.histogram(np.clip(q, 0, 1), 40, (0, 1))[0]
    b = np.histogram(ang, 40, (0, 60))[0]
    l0, l1 = np.floor(np.log10(max(h.min(), 1e-9)) * 2) / 2, np.ceil(np.log10(h.max()) * 2) / 2
    l1 = max(l1, l0 + 0.5)
    c = np.histogram(np.log10(np.maximum(h, 1e-9)), 40, (l0, l1))[0]
    ticks = [((t - l0) / (l1 - l0), metres(10.0 ** t)) for t in (np.linspace(l0, l1, 3) if l1 - l0 < 1.5 else np.arange(np.ceil(l0), l1 + 1e-9))]
    add('<div class="charts">' + _bars("Quality", f"mean {q.mean():.3f}, mean − 3 standard deviations {q.mean() - 3 * q.std():.3f}, lowest {q.min():.3f}", a, lambda i: _ryg((i + 0.5) / 40), [(0, "0"), (0.5, "0.5"), (1, "1")],
                                    [(th.min_quality, f"{th.min_quality:g}")])
        + _bars("Smallest angle", f"median {np.median(ang):.1f}°, smallest {ang.min():.1f}°", b, lambda i: _ryg((i + 0.5) / 40), [(0, "0°"), (0.5, "30°"), (1, "60°")], [(th.min_angle / 60, f"{th.min_angle:g}°")])
        + _bars("Element size", f"median {metres(float(np.median(h)))}", c, lambda i: (0.42, 0.56, 0.68), ticks) + "</div>")
    lim = limits(th)
    off = {k for k in CATEGORY_INFO if (k == "courant" and (not th.dt or not deep or th.model == "schism")) or (k == "too_coarse" and (not th.dt or not deep or th.model != "schism")) or (k == "steep_slope" and (not th.max_slope or not deep)) or (th.checks is not None and k not in th.checks)}
    rows = [(v[1], lim.get(k, ""), f"{counts[k]:,}", _Html('<span class="bad">error</span>') if v[0] == "error" else "warning") for k, v in CATEGORY_INFO.items() if counts.get(k) and k not in off]
    low = lambda t: t if t.startswith("Courant") else t[:1].lower() + t[1:]
    clear = [low(v[1]) + (f" ({lim[k]})" if k in lim else "") for k, v in CATEGORY_INFO.items() if not counts.get(k) and k not in off]
    add("<h3>Checks</h3>" + (_table(["Found", "Flagged when", "How many", "Kind"], rows, (2,)) if rows else ""))
    add((f"<p><b class=\"ok\">Clear:</b> {escape(', '.join(clear))}.</p>" if clear else "") + (f"<p><b>Not checked:</b> {escape(', '.join(low(CATEGORY_INFO[k][1]) for k in CATEGORY_INFO if k in off))}.</p>" if off else ""))
    add('<p class="small">Errors keep a model from running or make its answer wrong at that place. Warnings are places to look at. Quality is 4√3 times the area over the sum of the squared sides: 1 for an equal-sided triangle, 0 for a flat one.</p>')
    # ---- boundaries
    add("<h2>Boundaries</h2>")
    B = list_strings(mesh)
    if B:
        kinds = {}
        for s in B:
            kinds.setdefault(s["type"], []).append(s)
        add(_table(["Kind", "How many", "Nodes", "Length", ""], [(k[:1].upper() + k[1:], len(v), f"{sum(s['nodes'] for s in v):,}", metres(sum(s["length"] for s in v)),
                                                                   ("crests " + " to ".join(f"{x:g}" for x in sorted({min(s["crest"][0] for s in v), max(s["crest"][1] for s in v)})) + " m") if k == "weir" and all(s.get("crest") for s in v) else "")
                                                                  for k, v in kinds.items()], (1, 2, 3)))
    else:
        add("<p>None are labelled: a model does not know yet which edges are open ocean and which are land.</p>")
    # ---- time step
    add("<h2>Time step</h2>")
    if S and fine:
        P, n, bad = S.places(th.dt, 8) if th.dt else ([], 0, 0)
        add(f"<p>For a model such as SCHISM, which needs a Courant number of at least {th.min_courant:g}, the mesh is fine enough for a time step of <b>{S.now:.3g} s</b> or longer."
            + (f" {n:,} place{'s are' if n != 1 else ' is'} ({bad:,} elements) too coarse for {th.dt:.3g} s." if n else "") + "</p>")
        if P:
            W = [(ll if ll is not None else mesh.xy)[mesh.tri[p["elem"]]].mean(axis=0) for p in P]
            add(_table(["Where", "Courant number", "Depth", "Longest side", "Allowed", "Elements"], [(_where(w, ll is not None), f"{p['courant']:.2g}", f"{p['depth']:.1f} m", metres(p["side"]), metres(p["most"]), f"{p['elems']:,}")
                                                                                                   for p, w in zip(P, W)], (1, 2, 3, 4, 5)))
        add('<p class="small">The Courant number is the time step times √(g·depth) over the length of a side; depths under 0.1 m, and dry land, count as 0.1 m.</p>')
    elif S:
        t = S.suggest()
        P, n, bad = S.places(t, 8)
        add(f"<p>With a Courant number of at most {cr:g}, the mesh allows a time step of <b>{S.now:.3g} s</b>." + (f" {n:,} place{'s' if n != 1 else ''} ({bad:,} nodes) stand{'s' if n == 1 else ''} in the way of {t:.3g} s, "
                                                                                                                     f"with which a run takes {S.now / t:.0%} of the steps." if n and t > S.now * 1.1 else "") + "</p>")
        if P and t > S.now * 1.1:
            add(_table(["Node", "Where", "Allows", "Depth", "Shortest edge", f"Needed for {t:.3g} s"], [(f"{p['node'] + 1:,}", _where(ll[p["node"]] if ll is not None else mesh.xy[p["node"]], ll is not None), f"{p['limit']:.3g} s",
                                                                                                         f"{p['depth']:.1f} m", metres(p["edge"]), metres(p["needs"])) for p in P], (2, 3, 4, 5)))
        add('<p class="small">The Courant number is the time step times the speed of a long wave, √(g·depth) + √(g/depth), over the shortest edge at a node; depths under 1 m count as 1 m. What a model really allows depends on its scheme too.</p>')
    else:
        add("<p>Not known: the mesh has no depths yet.</p>")
    # ---- channels
    add("<h2>What the channels carry</h2>")
    why = ""
    if channels is None and dems and ll is not None:
        try:
            channels = check(mesh, dems, level=level, lonlat=ll)
        except ValueError as e:
            why = str(e)
    if isinstance(channels, Conveyance):
        add(f"<p>{escape(summary(channels))} Water level {channels.level:g} m.</p>")
        w = channels.worst()[:10]
        if len(w):
            f = lambda v: f"{v:+.0f}%"
            add(_table(["Where", "Width", "Flow area", "Conveyance", "Deepest, model", "Deepest, mesh", "Elements across"],
                       [(_where((channels.a[k] + channels.b[k]) / 2, True), metres(channels.width[k]), f(channels.area_change[k]), f(channels.change[k]), f"{channels.deep_model[k]:.1f} m", f"{channels.deep_mesh[k]:.1f} m",
                         f"{channels.across[k]:.1f}") for k in w], (1, 2, 3, 4, 5, 6)))
        add('<p class="small">Cross-sections from bank to bank, read from the elevation model and from the mesh. Conveyance is depth to the power 5/3 summed over the width: what the flow is proportional to for a given slope and roughness.</p>')
    else:
        add(f"<p>Not compared: {escape(why or 'no elevation model was given')}.</p>")
    # ---- how it was made
    add("<h2>How it was made</h2>")
    add(_settings(made) if made and made.get("nests") else "<p>The settings are not recorded: the mesh was opened from a file, or made before reports existed.</p>")
    if history:
        add("<h3>Steps</h3>" + _table(["", "Step", "When"], [(i + 1, s.get("label") or s.get("step"), s.get("time") or "") for i, s in enumerate(history)]))
    v = build_info()
    add(f"<footer>Made with OceanMeshStudio {escape(str(v['version']))} ({escape(str(v['commit']))}), {time.strftime('%Y-%m-%d %H:%M')}.</footer>")
    return (f'<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>{escape(title)}: mesh quality report</title><style>{STYLE}</style></head><body>'
            + ('<div class="draft" aria-hidden="true">DRAFT</div>' if draft else "") + "\n".join(out) + "</body></html>\n")


def _where(p, geo):
    return f"{p[0]:.4f}, {p[1]:.4f}" if geo else f"{p[0]:,.0f}, {p[1]:,.0f}"


def write(mesh: Mesh, path, overwrite=False, **options):
    """Write the report to a file (.html); options as for page().  Returns the path."""
    path = Path(path)
    if path.suffix.lower() not in (".html", ".htm"):
        path = path.with_name(path.name + ".html")
    if path.exists() and not overwrite:
        raise FileExistsError(f"{path} exists; pass overwrite=True")
    text = page(mesh, **options)
    path.write_text(text, encoding="utf-8")
    return path
