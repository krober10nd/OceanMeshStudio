"""Mesh size functions (OceanMesh2D edgefx and the oceanmesh Python sizing functions), on each nest's grid.

Each option gives a size field in metres; they are combined as in Roberts et al. (2019, eq. 13 onwards):

    h = min(distance or feature size, wavelength, slope, channels, distance from lines and points)
    nearshore cap max_el_ns;  h >= h0;  max_el (everywhere or by elevation range);  elevation bounds
    gradation  |grad h| <= g   (g everywhere or by elevation range)
    Courant number limit for a time step dt (dt = 0: chosen automatically from the distance or feature size)

Options (SizeOptions):

  dis        h = h0 + dis * d, d the distance to the shoreline                       (OceanMesh2D 'dis')
  fs         h = 2 W / R with W the local width (distance to the shoreline plus distance to the medial
             axis); R elements across;  fs < 0: R = min(-fs, ceil(W / h0)) (automatic)      ('fs')
  wl         h = T sqrt(g |b|) / wl, T the M2 period; [[wl, zmin, zmax], ...] by elevation  ('wl')
  slp        h = (2 pi / slp) |b| / |grad b|; [[slp, zmin, zmax], ...]                         ('slp')
  fl         bathymetry filter before the slope: 0 none; -f Rossby radius / f (barotropic);
             ('rossby_baroclinic', f); [lambda] low-pass; [lo, hi] band-pass; [0, lambda] high-pass ('fl')
  ch         channels: around each thalweg point within tan(angle) * depth, h = depth / ch, at least
             min_el_ch                                                         ('ch', 'AngOfRe', 'min_el_ch')
  lines      [(polylines, h, rate, max)]: h + rate * distance                 (oceanmesh, from lines)
  points     [(points, h, rate, max)]:   h + rate * distance                  (oceanmesh, from points)
  max_el     scalar, or [[max, zmin, zmax], ...]                                            ('max_el')
  max_el_ns  largest size within 2/3 h0 of the shoreline                                    ('max_el_ns')
  bounds     [[min, max, zmin, zmax], ...] sizes kept within [min, max] where zmin <= z < zmax
             (oceanmesh enforce_mesh_size_bounds_elevation)
  g          gradation rate, scalar or [[g, zmin, zmax], ...]                                   ('g')
  dt         time step (s) for the Courant number limit; -1 off; 0 automatic           ('dt')
  cr         (min, max) Courant number bounds; default (0, 0.5) as OceanMesh2D

Author: Keith Roberts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from .grid import (Grid, densify, edt, filt2, limit_gradation, mark_points, rossby_filtered_gradient,
                   elevation_on_grid)
from .cancel import check as _stop_check
from . import progress as _progress

GRAV = 9.807
M2 = 12.42 * 3600


@dataclass
class SizeOptions:
    h0: float | None = None            # None: the nest's h0
    dis: float = 0.15
    fs: float = 0.0
    wl: object = 0.0
    slp: object = 0.0
    fl: object = 0.0
    ch: float = 0.0
    angle: float = 60.0
    min_el_ch: float = 100.0
    period: float = M2
    lines: list = field(default_factory=list)
    points: list = field(default_factory=list)
    max_el: object = math.inf
    max_el_ns: float = math.inf
    bounds: list = field(default_factory=list)
    g: object = 0.20
    dt: float = -1.0
    cr: tuple = (0.0, 0.5)

    def needs_dem(self):
        ranged = lambda v: isinstance(v, (list, tuple, np.ndarray)) and len(v) and np.ndim(v) == 2
        return bool(_ranges(self.wl) or _ranges(self.slp) or self.ch > 0 or self.dt >= 0 or ranged(self.max_el)
                    or ranged(self.g) or self.bounds)


def _ranges(v):
    """[(value, zmin, zmax)] from a scalar or a list of triples."""
    if isinstance(v, (list, tuple, np.ndarray)) and len(v) and np.ndim(v) == 2:
        return [(float(r[0]), float(r[1]), float(r[2])) for r in v]
    v = float(np.asarray(v).ravel()[0]) if np.size(v) else 0.0
    return [(v, -math.inf, math.inf)] if v != 0 else []


@dataclass
class NestSize:
    grid: Grid
    H: np.ndarray                     # final size (metres) on the grid
    parts: dict                       # component fields, for display
    dt: float | None = None
    notes: list = field(default_factory=list)


def build_nest_size(domain, k, opts: SizeOptions | None = None):
    """Size field of nest k of a Domain."""
    D = domain.data[k]
    n = D.nest
    o = opts or n.size or SizeOptions()
    G = D.grid
    h0 = float(o.h0 or n.h0)
    notes = []
    z = D.z
    if z is None and o.needs_dem():
        if not n.dems:
            raise ValueError(f"nest '{n.name}': these size options need an elevation model")
        z = elevation_on_grid(G, n.dems).astype(np.float32)
        D.z = z
    parts = {}
    # distance to the shoreline (land polygons and open lines of this nest, plus its boundary on land)
    shore_src = np.zeros(G.shape, bool)
    lines = list(D.land) + list(D.open_lines)
    if lines:
        shore_src |= mark_points(G, densify(lines, G.dx * 0.5, [True] * len(D.land) + [False] * len(D.open_lines)))
    if n.source == "dem" or (n.floodplain is not None and D.z is not None):
        m = D.mask
        shore_src |= (m != np.roll(m, 1, 0)) | (m != np.roll(m, 1, 1))
    dshore = edt(G, shore_src) if shore_src.any() else np.full(G.shape, np.inf)
    if o.dis and o.dis > 0:
        parts["distance"] = h0 + o.dis * dshore
    if any(w.ok for w in D.weirs):                     # the spacing of a weir's nodes at its faces, growing away from it
        rate = o.dis if o.dis and o.dis > 0 else 0.15
        f = np.full(G.shape, np.inf)
        for w in D.weirs:
            if w.ok:
                d = edt(G, mark_points(G, densify([w.crest], G.dx * 0.5)))
                f = np.minimum(f, w.spacing + rate * np.maximum(d - w.spacing, 0))
        parts["weirs"] = f
    if o.fs and o.fs != 0:
        parts["feature size"], fs_note = _feature_size(G, D.mask, dshore, h0, o.fs)
        notes.append(fs_note)
    if z is not None:
        if _ranges(o.wl):
            parts["wavelength"] = _wavelength(z, _ranges(o.wl), o.period)
        if _ranges(o.slp):
            lat = G.lonlat()[:, 1].reshape(G.shape)
            parts["slope"] = _slope(G, z, _ranges(o.slp), o.fl, lat)
        if o.ch > 0 and n.channels:
            parts["channels"] = _channels(G, z, n.channels, domain, o.ch, o.angle, o.min_el_ch)
    for spec in list(o.lines) + list(n.features):
        L, h, rate, mx = (list(spec) + [None, None, None])[:4]
        h = h or h0
        rate = 0.15 if rate is None else rate
        lines_p = [domain.proj.forward(p[:, 0], p[:, 1]) for p in getattr(L, "parts", L)]
        d = edt(G, mark_points(G, densify(lines_p, G.dx * 0.5)))
        f = h + rate * d
        if mx:
            f = np.minimum(f, mx)
        parts["lines"] = np.fmin(parts.get("lines", np.inf), f)
    for spec in o.points:
        pts, h, rate, mx = (list(spec) + [None, None, None])[:4]
        P = domain.proj.forward(np.asarray(pts)[:, 0], np.asarray(pts)[:, 1])
        f = (h or h0) + (0.15 if rate is None else rate) * edt(G, mark_points(G, P))
        if mx:
            f = np.minimum(f, mx)
        parts["points"] = np.fmin(parts.get("points", np.inf), f)
    # combine
    if parts:
        with np.errstate(invalid="ignore"):
            hh = np.fmin.reduce([np.where(np.isfinite(v), v, np.nan) for v in parts.values()])
    else:
        hh = np.full(G.shape, np.nan)
    if math.isfinite(o.max_el_ns):
        near = dshore < 2.0 / 3.0 * h0
        hh = np.where(near & (np.isnan(hh) | (hh > o.max_el_ns)), o.max_el_ns, hh)
    hh = np.where(hh < h0, h0, hh)
    if "weirs" in parts:
        hh = np.fmin(hh, parts["weirs"])                # a weir may be set finer than h0
    max_ranges = [] if (np.ndim(o.max_el) == 0 and math.isinf(float(o.max_el))) else _ranges(o.max_el)
    for mx, zlo, zhi in max_ranges:
        sel = (np.isnan(hh) | (hh > mx))
        if math.isfinite(zlo) or math.isfinite(zhi):
            sel &= np.isfinite(z) & (z >= zlo) & (z < zhi) if z is not None else False
        hh = np.where(sel, mx, hh)
    for lo, hi, zlo, zhi in o.bounds:
        if z is None:
            break
        sel = np.isfinite(z) & (z >= zlo) & (z < zhi)
        hh = np.where(sel, np.clip(hh, lo, hi), hh)
    if np.isnan(hh).any():
        fill = np.nanmax(hh) if np.isfinite(hh).any() else h0
        fill = min(fill, float(o.max_el)) if np.ndim(o.max_el) == 0 and math.isfinite(float(o.max_el)) else fill
        hh = np.where(np.isnan(hh), fill, hh)
    # gradation
    grr = _ranges(o.g)
    if grr:
        gfield = np.zeros(G.shape)
        for gv, zlo, zhi in grr:
            if math.isinf(zlo) and math.isinf(zhi):
                gfield[:] = gv
            elif z is not None:
                sel = np.isfinite(z) & (z >= zlo) & (z < zhi)
                gfield[sel] = gv
        gfield = np.where(gfield > 0, gfield, max(v for v, *_ in grr))
        hh = limit_gradation(hh, G.dx, gfield)
    # Courant number limit
    dt = None
    if o.dt is not None and o.dt >= 0:
        if z is None:
            raise ValueError("the Courant number limit needs an elevation model")
        zz = np.where(np.isfinite(z), np.minimum(z, -1.0), -1.0)
        u = np.sqrt(GRAV * np.abs(zz)) + np.sqrt(GRAV / np.abs(zz))
        crmin, crmax = (o.cr if o.cr else (0.0, 0.5))
        crmin = max(crmin, 1e-12)
        dt = float(o.dt)
        if dt == 0:
            base = parts.get("distance", parts.get("feature size"))
            if base is None:
                raise ValueError("automatic time step needs the distance or feature size option")
            sel = D.mask
            dt = float(np.min((crmax * np.maximum(base, h0) / u)[sel])) if sel.any() else float(np.min(crmax * base / u))
            notes.append(f"automatic time step {dt:.3g} s")
        cr = dt * u / hh
        hh = np.where(cr > crmax, u * dt / crmax, hh)
        hh = np.where(cr <= crmin, u * dt / crmin, hh)
        notes.append(f"Courant number held at most {crmax:g} for dt = {dt:.3g} s" if crmin <= 1e-9
                     else f"Courant number held within {crmin:g} to {crmax:g} for dt = {dt:.3g} s")
    return NestSize(G, hh.astype(np.float32), parts, dt, notes)


def _feature_size(G: Grid, mask, dshore, h0, fs):
    """OceanMesh2D feature size: medial axis where |grad d| < 0.9 and d < -h0/2, plus cells of one-cell
    channels; spurious medial points pruned; W = distance to the medial axis + distance to the shoreline."""
    d = np.where(mask, -dshore, dshore)
    gy, gx = np.gradient(d, G.dx)
    grad = np.hypot(gx, gy)
    med = (grad < 0.9) & (d < -0.5 * h0)
    # one-cell-wide channels
    m = mask
    narrow = np.zeros_like(m)
    narrow[1:-1, 1:-1] = m[1:-1, 1:-1] & ((~m[:-2, 1:-1] & ~m[2:, 1:-1]) | (~m[1:-1, :-2] & ~m[1:-1, 2:]))
    med |= narrow
    ii, jj = np.nonzero(med)
    note = f"{len(ii):,} medial-axis cells"
    if len(ii) > 12:
        pts = np.c_[jj, ii].astype(float) * G.dx
        dd, _ = cKDTree(pts).query(pts, k=4, workers=-1)
        co = 2 * math.sqrt(2) * G.dx
        prune = (dd[:, 1] > co) | (dd[:, 2] > 2 * co) | (dd[:, 3] > 3 * co)
        med[ii[prune], jj[prune]] = False
        note += f", {int(prune.sum()):,} isolated ones pruned"
    if med.sum() <= 12:
        return h0 + 0.2 * dshore, "no medial axis found: distance used instead"
    dmed = edt(G, med)
    W = dmed + np.abs(d)
    if fs < 0:
        R = np.minimum(-fs, np.ceil(W / h0))
        return 2 * W / np.maximum(R, 1), note
    return 2 * W / fs, note


def _wavelength(z, ranges, period):
    out = np.full(z.shape, np.nan)
    for wl, zlo, zhi in ranges:
        h = period * np.sqrt(GRAV * np.maximum(np.abs(z), 1.0)) / wl
        sel = np.isfinite(z) & (z >= zlo) & (z < zhi)
        out[sel] = h[sel]
    return out


def _slope(G: Grid, z, ranges, fl, lat):
    zc = np.where(np.isfinite(z), np.minimum(z, 50.0), np.nan)
    if isinstance(fl, (tuple, list)) and len(fl) == 2 and isinstance(fl[0], str):
        bs = rossby_filtered_gradient(G, zc, lat, abs(float(fl[1])), baroclinic=True)
    elif np.ndim(fl) == 0 and float(fl) < 0:
        bs = rossby_filtered_gradient(G, zc, lat, abs(float(fl)))
    else:
        lams = [] if (np.ndim(fl) == 0 and float(fl) == 0) else ([fl] if np.ndim(fl) == 1 else list(fl)) \
            if np.ndim(fl) else [[float(fl)]]
        zf = np.zeros(z.shape) if lams else np.where(np.isfinite(zc), zc, 0)
        for lam in lams:
            lam = list(np.atleast_1d(lam))
            if len(lam) == 1 or lam[1] == 0:
                zf = zf + filt2(zc, G.dx, lam[0], "lowpass")
            elif lam[0] == 0:
                zf = zf + filt2(zc, G.dx, lam[1], "highpass")
            else:
                zf = zf + filt2(zc, G.dx, lam, "bandpass")
        gy, gx = np.gradient(zf, G.dx)
        bs = np.hypot(gx, gy)
    out = np.full(z.shape, np.nan)
    for slp, zlo, zhi in ranges:
        h = (2 * math.pi / slp) * np.maximum(1.0, -zc) / (bs + 1e-12)
        sel = np.isfinite(zc) & (zc >= zlo) & (zc < zhi)
        out[sel] = h[sel]
    return out


def _channels(G: Grid, z, layers, domain, ch, angle, min_el_ch):
    """OceanMesh2D channel function: around each thalweg point, within tan(angle) * depth, h = depth / ch."""
    P = densify([domain.proj.forward(p[:, 0], p[:, 1]) for L in layers for p in L.parts], G.dx * 0.5)
    if len(P) == 0:
        return np.full(G.shape, np.nan)
    src = mark_points(G, P)
    zc = np.where(np.isfinite(z), z, 0.0)
    # depth at each channel cell sets its radius
    dist, (ii, jj) = ndimage.distance_transform_edt(~src, sampling=G.dx, return_indices=True)
    depth_src = np.maximum(1.0, -zc[ii, jj])
    radius = math.tan(math.radians(angle)) * depth_src
    sel = dist <= np.maximum(radius, 0.5 * G.dx)
    out = np.full(G.shape, np.nan)
    h = np.maximum(np.maximum(1.0, -zc) / ch, min_el_ch)
    out[sel] = h[sel]
    return out


# ----------------------------------------------------------------------------- multiscale
@dataclass
class SizeField:
    """Sizes of all nests of a Domain, combined; evaluates the size (projected metres) at points."""
    domain: object
    nests: list                       # NestSize per nest (coarse to fine)
    blend: str = "gradation"          # 'gradation' (OceanMesh2D smooth_outer) or 'blend' (oceanmesh)
    notes: list = field(default_factory=list)

    @property
    def h0(self):
        return float(min(np.nanmin(n.H) for n in self.nests))

    def __call__(self, P):
        g = self.domain.grid_of(P)
        out = np.empty(len(P))
        for k, N in enumerate(self.nests):
            sel = np.flatnonzero(g == k)
            if len(sel):
                out[sel] = N.grid.interp(N.H, P[sel])
        miss = g < 0
        if miss.any():
            out[miss] = self.nests[0].grid.interp(self.nests[0].H, P[miss])
        # sizes are true metres; the projection stretches lengths by its scale factor
        return out * self.nests[0].grid.scale_factor(P)

    def estimate_nodes(self, per_nest=False):
        """Expected number of nodes: the integral of 1 / (h^2 sqrt(3)/2) over the meshing region (with
        per_nest, the share of each nest, where it is the finest)."""
        D = self.domain
        total = 0.0
        shares = []
        for k, (Dk, N) in enumerate(zip(D.data, self.nests)):
            own = Dk.region & Dk.mask
            if k + 1 < len(D.data):
                finer = D.nest_of(Dk.grid.points()).reshape(Dk.grid.shape) > k
                own &= ~finer
            h = N.H[own].astype(float)
            part = float(np.sum(1.0 / (h ** 2 * math.sqrt(3) / 2))) * Dk.grid.dx ** 2
            shares.append(part)
            total += part
        return [int(v) for v in shares] if per_nest else int(total)


def build_size(domain, blend="gradation", blend_width=None, blend_power=1.0, progress=None):
    """Size fields of every nest, then the transitions between nests:

    gradation: each coarser grid takes the minimum of its own sizes and the finer nests' sizes inside them,
               then is graded with its own rate, so sizes grow at most at that rate outward from each nest
               (OceanMesh2D smooth_outer);
    blend:     over `blend_width` metres outside each finer nest, the coarser sizes are blended from the
               finer nest's edge values with weight (distance / width)^power (as oceanmesh's blend).

    Nest.transition of a finer nest overrides these for its own edge (see transition_of)."""
    say = progress or (lambda m: None)
    nests = []
    _progress.stage("Building the size function", len(domain.data) + 1)
    for k in range(len(domain.data)):
        say(f"sizes for nest {k + 1}/{len(domain.data)}")
        _progress.note(f"Building the size function: nest {k + 1} of {len(domain.data)}")
        _stop_check()
        nests.append(build_nest_size(domain, k))
        _progress.advance()
    _progress.note("Building the size function: transitions between nests, gradation")
    notes = []
    for k in range(len(nests) - 1, 0, -1):                 # fine to coarse
        tr = transition_of(domain.data[k].nest, blend, blend_width, blend_power)
        for p in range(k - 1, -1, -1):
            Gp = nests[p].grid
            reg, hf = finer_on(domain, k, nests[k].H, Gp)
            if reg is not None:
                nests[p].H = merge_sizes(nests[p].H, Gp.dx, reg, hf, own_rate(domain.data[p].nest), tr).astype(np.float32)
        notes.append(f"nest {k + 1} blended into the coarser nests by {tr['mode']}"
                     + (f" over {_m(tr['width'])}" if tr["mode"] == "blend" and tr["width"] else "")
                     + (f" at a growth rate of {tr['rate']:g}" if tr["mode"] == "gradation" and tr["rate"] else ""))
    return SizeField(domain, nests, blend, notes)


def own_rate(nest):
    """A nest's gradation as one number (the largest when it is given by elevation range)."""
    r = _ranges(nest.size.g) if nest.size else []
    return max(v for v, *_ in r) if r else 0.2


def transition_of(nest, blend="gradation", width=None, power=1.0):
    """How a nest's sizes pass into the nests around it: its own settings (Nest.transition), else those given.
    mode 'gradation' or 'blend'; width in metres (None: automatic); power; rate (None: the coarser nest's gradation)."""
    t = {"mode": blend, "width": width, "power": power, "rate": None, **{k: v for k, v in (nest.transition or {}).items() if v not in (None, "")}}
    if t["mode"] not in ("gradation", "blend"):
        raise ValueError("between nests: the mode must be 'gradation' or 'blend'")
    for k, what in (("width", "blend width"), ("rate", "growth rate"), ("power", "power")):
        if t[k] is not None:
            t[k] = float(t[k])
            if not (math.isfinite(t[k]) and t[k] > 0):
                raise ValueError(f"between nests: the {what} must be above zero")
    return t


def finer_on(domain, k, H, Gp):
    """Nest k's region and its sizes H (on its own grid) on another grid: (cells inside, sizes), or (None, None)."""
    Dk, Pp = domain.data[k], Gp.points()
    sub = np.flatnonzero(Dk.grid.contains(Pp))
    if not len(sub):
        return None, None
    reg = np.zeros(len(Pp), bool)
    fx, fy = Dk.grid.fractional(Pp[sub])
    j, i = np.rint(fx).astype(np.int64), np.rint(fy).astype(np.int64)
    reg[sub] = Dk.region[np.clip(i, 0, Dk.grid.ny - 1), np.clip(j, 0, Dk.grid.nx - 1)]
    if not reg.any():
        return None, None
    hf = np.full(len(Pp), np.nan)
    hf[sub] = Dk.grid.interp(H, Pp[sub])
    return reg.reshape(Gp.shape), hf.reshape(Gp.shape)


def merge_sizes(H, dx, reg, hf, own, tr):
    """The coarser sizes H with a finer nest's (hf, inside reg) taken in, by the transition tr; own: the coarser nest's
    gradation."""
    H = np.asarray(H, float)
    inner = np.where(reg, np.fmin(H, hf), H)
    if tr["mode"] == "blend":
        # sizes outside the finer nest move from its edge values to the coarse ones over the blend width with smooth
        # (C1) weights; with no width given, each place takes the width that the gradation rate needs to cover its
        # size difference; the rate is enforced afterwards
        rate = tr["rate"] or own
        dist, (ii, jj) = ndimage.distance_transform_edt(~reg, sampling=dx, return_indices=True)
        edge_val = hf[ii, jj]
        w = tr["width"] if tr["width"] else np.maximum((H - edge_val) / rate, dx)
        tt = np.clip(dist / w, 0, 1)
        wt = (tt * tt * (3 - 2 * tt)) ** tr["power"]
        Hb = (1 - wt) * edge_val + wt * H
        H = np.where(reg, inner, np.where(dist < w, np.fmin(H, Hb), H))
        return limit_gradation(H, dx, rate * (1.5 if tr["width"] else 1.0))
    if tr["rate"]:                                         # this transition's own rate; the rest of the nest is graded already
        grown = limit_gradation(np.where(reg, inner, np.nan), dx, tr["rate"])
        return np.fmin(inner, grown)
    return limit_gradation(inner, dx, own)


# ----------------------------------------------------------------------------- display bands
def size_bands(hmin, hmax, step=None, target=10):
    """Whole-metre colour bands from floor(hmin) to ceil(hmax): a step that divides the range exactly, chosen
    near `target` bands and preferring round numbers (1, 2, 5, 10, 25, ... m); when no divisor gives 5 to 16
    bands (a prime range, say), the top is raised to the next multiple of a round step.  Returns (edges, step)."""
    import math
    lo, hi = int(math.floor(hmin + 1e-6)), int(math.ceil(hmax - 1e-6))      # 5000.0000001 is 5000
    if hi <= lo:
        hi = lo + 1
    rng = hi - lo
    if step:
        step = max(1, int(round(step)))
        hi = lo + step * math.ceil(rng / step)
        return list(range(lo, hi + 1, step)), step

    def roundness(s):
        z = len(str(s)) - len(str(s).rstrip("0"))
        lead = int(str(s).rstrip("0") or "0")
        return z * 2 + (2 if lead in (1, 2, 5) else 1 if lead in (25, 3, 4) else 0)

    best = None
    d = 1
    while d * d <= rng:
        if rng % d == 0:
            for s in (d, rng // d):
                n = rng // s
                if 5 <= n <= 16:
                    score = abs(n - target) - 2.0 * roundness(s)
                    if best is None or score < best[0]:
                        best = (score, s)
        d += 1
    if best is not None:
        s = best[1]
        return list(range(lo, hi + 1, s)), s
    # no clean divisor: a round step, the top raised to a multiple of it
    raw = rng / target
    mag = 10 ** int(math.floor(math.log10(max(raw, 1))))
    s = min((m * mag for m in (1, 2, 2.5, 5, 10)), key=lambda v: abs(v - raw))
    s = max(1, int(round(s)))
    hi = lo + s * math.ceil(rng / s)
    return list(range(lo, hi + 1, s)), s


def quick_estimate(nests, invert=False, blend="gradation", blend_width=None, budget_cells=2_000_000, progress=None):
    """How many nodes a design will have, before meshing and quickly: the domain and size function are built
    with every nest's h0 raised by factors f, 2f and 4f so the grids stay within `budget_cells`, and the node
    count is carried back to the real h0 along a curve through the three (log N quadratic in log h0; N goes as
    about h0^-1 where the coast sets the sizes and h0^-2 where h0 fills an area).  Small designs are built at
    their own h0.  Returns a dict: nodes, per-nest nodes, the exponent p (halving every h0 multiplies the
    nodes by about 2^p), the factors used and the seconds taken."""
    import dataclasses
    import time
    from .domain import Domain
    t0 = time.time()
    say = progress or (lambda m: None)
    nests = [n for n in nests if n.enabled]
    if not nests:
        raise ValueError("no nests to estimate")
    cells = 0.0
    for n in nests:
        ll = Domain._extent_points(n)
        lo, hi = ll.min(axis=0), ll.max(axis=0)
        lat = math.radians(float(np.clip((lo[1] + hi[1]) / 2, -89, 89)))
        w = (hi[0] - lo[0]) * 111_320.0 * math.cos(lat)
        h = (hi[1] - lo[1]) * 110_574.0
        cells += max(w * h, 1.0) / (n.h0 / 2) ** 2         # uncapped: the factor must bring the real grid within budget
    f = max(1.0, math.sqrt(cells / budget_cells))
    need_dem = any(n.size is not None and n.size.needs_dem() for n in nests)

    def run(k):
        _stop_check()
        say(f"estimating with h0 x {k:.1f}")
        def coarser(n):                                     # a size-option h0 (preferred when set) scales with the nest's
            sz = n.size
            if sz is not None and getattr(sz, "h0", None):
                sz = dataclasses.replace(sz, h0=sz.h0 * k)
            return dataclasses.replace(n, h0=n.h0 * k, size=sz)
        scaled = [coarser(n) for n in nests]
        D = Domain(scaled, invert=invert, need_dem=need_dem)
        S = build_size(D, blend=blend, blend_width=blend_width)
        return np.asarray(S.estimate_nodes(per_nest=True), float)

    if f < 1.25:
        per = run(1.0)
        return {"nodes": int(per.sum()), "per_nest": [int(v) for v in per], "p": None, "factors": [1.0],
                "seconds": time.time() - t0, "exact": True}
    ks = np.array([f, 2 * f, 4 * f])
    levels = np.array([run(k) for k in ks])                  # (3, nests)

    def extrapolate(N):
        if (N <= 0).any():
            return 0.0, None
        x, y = np.log(ks), np.log(N)
        s1, s2 = (y[1] - y[0]) / (x[1] - x[0]), (y[2] - y[1]) / (x[2] - x[1])
        g = float(np.clip((s2 - s1) / (x[2] - x[0]), -0.5, 0.5))
        return math.exp(y[0] + s1 * (0 - x[0]) + g * (0 - x[0]) * (0 - x[1])), float(-s1)
    per = [extrapolate(levels[:, j])[0] for j in range(levels.shape[1])]
    _, p = extrapolate(levels.sum(axis=1))
    return {"nodes": int(round(sum(per))), "per_nest": [int(round(v)) for v in per], "p": p,
            "factors": [float(k) for k in ks], "seconds": time.time() - t0, "exact": False}


# ----------------------------------------------------------------------------- settings checked against each other
def _m(v):
    """Metres for messages: '30 m', '2,500 m', '0.5 m'."""
    v = float(v)
    return f"{v:,.0f} m" if abs(v) >= 10 else f"{v:g} m"


def _overlaps(ranges):
    """Pairs of elevation ranges that overlap and give different values."""
    out = []
    for i in range(len(ranges)):
        for j in range(i + 1, len(ranges)):
            (a, lo1, hi1), (b, lo2, hi2) = ranges[i][:3], ranges[j][:3]
            if max(lo1, lo2) < min(hi1, hi2) and a != b:
                out.append((ranges[i], ranges[j]))
    return out


def size_range(h0, o: SizeOptions):
    """(smallest, largest) size the settings allow in a nest: h0, and the maximum size (or inf)."""
    if np.ndim(o.max_el) == 0:
        hi = float(o.max_el)
    else:
        rr = _ranges(o.max_el)
        hi = max(r[0] for r in rr) if rr else math.inf
    return float(h0), hi


def check_options(h0, o: SizeOptions, both_shore=False):
    """Settings of one nest that conflict with another or can never take effect.  Returns a list of
    {level: 'error' | 'warning', field, message}; errors stop the size function from being built."""
    out = []

    def add(level, fld, msg):
        out.append({"level": level, "field": fld, "message": msg})
    h0 = float(h0)
    below = f"below this nest's smallest size (h0 = {_m(h0)})"
    if both_shore:
        add("warning", "shore", "distance and feature size cannot both be used (the smaller would hide the other near "
                                "the shoreline): feature size is used")
    scalar_max = math.inf
    if np.ndim(o.max_el) == 0:
        scalar_max = float(o.max_el)
        if scalar_max < h0:
            add("error", "max_el", f"largest size {_m(scalar_max)} is {below}")
    else:
        rr = _ranges(o.max_el)
        for v, lo, hi in rr:
            if v < h0:
                add("error", "max_el", f"largest size {_m(v)} for elevations {lo:g} to {hi:g} m is {below}")
        if _overlaps(rr):
            add("warning", "max_el", "elevation ranges overlap with different largest sizes: the smaller applies where they overlap")
    if math.isfinite(o.max_el_ns):
        if o.max_el_ns < h0:
            add("error", "max_el_ns", f"nearshore largest size {_m(o.max_el_ns)} is {below}")
        elif math.isfinite(scalar_max) and o.max_el_ns >= scalar_max:
            add("warning", "max_el_ns", f"nearshore largest size {_m(o.max_el_ns)} can never take effect: the largest size "
                                        f"everywhere is already {_m(scalar_max)}")
    if np.ndim(o.g) != 0 and _overlaps(_ranges(o.g)):
        add("warning", "g", "elevation ranges overlap with different gradation rates: the smaller applies where they overlap")
    for mn, mx, zlo, zhi in [tuple(b)[:4] for b in (o.bounds or [])]:
        where = f"for elevations {zlo:g} to {zhi:g} m"
        if mx < mn:
            add("error", "bounds", f"size bounds {where}: the upper bound {_m(mx)} is below the lower {_m(mn)}")
        elif mx < h0:
            add("error", "bounds", f"size bounds {where}: the upper bound {_m(mx)} is {below}")
        elif mn < h0:
            add("warning", "bounds", f"size bounds {where}: the lower bound {_m(mn)} is {below} and is raised to h0")
        if math.isfinite(scalar_max) and mn > scalar_max:
            add("warning", "bounds", f"size bounds {where}: the lower bound {_m(mn)} is above the largest size "
                                     f"{_m(scalar_max)}, which wins")
    if o.ch > 0 and o.min_el_ch < h0:
        add("warning", "min_el_ch", f"smallest channel size {_m(o.min_el_ch)} is {below} and is raised to h0")
    for i, (_, h, rate, mx) in enumerate(o.lines or []):
        if h is not None and float(h) < h0:
            add("warning", "attractor", f"attractor {i + 1}: its smallest size {_m(h)} is {below} and is raised to h0 here")
        if h is not None and mx is not None and float(mx) < float(h):
            add("error", "attractor", f"attractor {i + 1}: its largest size {_m(mx)} is below its smallest {_m(h)}")
    return out


def check_nests(domain, sizes=None, blend="gradation", blend_width=None):
    """Checks across nests and against the elevation models, made when the size function is built: an outer nest
    whose largest size is below a finer nest's h0, a blend width too narrow for the size step at the nest's
    gradation rate, and Courant number limits that cannot keep h0 or the largest size.  Returns messages."""
    notes = []
    data = domain.data
    for k in range(1, len(data)):
        inner = data[k].nest
        for p in range(k):
            outer = data[p].nest
            oo = outer.size or SizeOptions()
            _, hi = size_range(outer.h0, oo)
            if hi < inner.h0:
                notes.append(f"nest {p + 1}'s largest size ({_m(hi)}) is below nest {k + 1}'s smallest size "
                             f"(h0 = {_m(inner.h0)}): around nest {k + 1} the sizes cannot match")
        tr = transition_of(inner, blend, blend_width)
        own = own_rate(data[k - 1].nest)
        if tr["mode"] == "gradation" and tr["rate"] and tr["rate"] > own * 1.001:
            notes.append(f"around nest {k + 1} sizes grow at {tr['rate']:g}, faster than nest {k}'s gradation ({own:g})")
        if tr["mode"] == "blend" and tr["width"]:
            io = inner.size or SizeOptions()
            g = float(io.g) if np.ndim(io.g) == 0 else min(r[0] for r in _ranges(io.g))
            step = data[0].nest.h0 - inner.h0
            if g > 0 and step > 0 and tr["width"] < step / g:
                notes.append(f"the blend width {_m(tr['width'])} is too narrow to grow from nest {k + 1}'s h0 "
                             f"({_m(inner.h0)}) to nest 1's ({_m(data[0].nest.h0)}) at gradation {g:g}: it needs "
                             f"about {_m(step / g)}")
    for k, D in enumerate(data):
        o = D.nest.size or SizeOptions()
        z = getattr(D, "z", None)
        dt = sizes.nests[k].dt if sizes is not None and k < len(sizes.nests) else (o.dt if o.dt > 0 else None)
        if z is None or dt is None or not np.isfinite(z).any():
            continue
        deep = float(np.nanmax(np.maximum(-z, 0)))
        shallow = 1.0                                     # OceanMesh2D: at least 1 m of water in the wave speed
        crmin, crmax = o.cr
        if deep > 0 and crmax > 0:
            need = math.sqrt(GRAV * deep) * dt / crmax
            _, hi = size_range(D.nest.h0, o)
            if need > D.nest.h0:
                notes.append(f"nest {k + 1}: with a time step of {dt:g} s, water {deep:,.0f} m deep needs elements of at "
                             f"least {_m(need)} (largest Courant number {crmax:g}), more than h0 ({_m(D.nest.h0)}): the "
                             "smallest elements there are made larger")
            if need > hi:
                notes.append(f"nest {k + 1}: the Courant number limit needs {_m(need)} in the deepest water, more than the "
                             f"largest size ({_m(hi)}): it cannot be met there")
        if crmin > 0:
            cap = math.sqrt(GRAV * shallow) * dt / crmin
            if cap < D.nest.h0:
                notes.append(f"nest {k + 1}: the smallest Courant number {crmin:g} with a time step of {dt:g} s needs "
                             f"elements below {_m(cap)} in shallow water, below h0 ({_m(D.nest.h0)})")
    return notes
