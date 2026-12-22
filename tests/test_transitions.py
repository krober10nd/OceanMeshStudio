"""How sizes pass between nests: settings per nest, and the preview made before the size function is built (change
improve-boundaries-..., part I)."""
import os
import time

import numpy as np
import pytest

from oceanmeshstudio import domain as ED
from oceanmeshstudio import edgefx as EF
from oceanmeshstudio.cones import Cones, Edge
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.geodata import LineLayer
from oceanmeshstudio.transitions import TransitionPreview, nice_levels


def box(x0, y0, x1, y1):
    return np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]], float)


COAST = LineLayer("coast", "", CRS.geographic(), [box(-76, 37.5, -74.95, 39.5)], [True])
OUTER, MIDDLE, INNER = box(-75.5, 37.8, -73.0, 39.2), box(-75.3, 38.2, -74.3, 38.8), box(-75.0, 38.45, -74.85, 38.55)


def nests(t=None, middle=False, h0=1000, inner=30, largest=5000):
    N = [ED.Nest("outer", [OUTER], [COAST], h0=h0, size=EF.SizeOptions(dis=0.2, max_el=largest, g=0.2))]
    if middle:
        N.append(ED.Nest("middle", [MIDDLE], [COAST], h0=250, size=EF.SizeOptions(dis=0.2, max_el=1000)))
    return N + [ED.Nest("inner", [INNER], [COAST], h0=inner, size=EF.SizeOptions(dis=0.1, max_el=100), transition=t)]


def built(N):
    D = ED.Domain(N)
    S = EF.build_size(D)
    return D, S, lambda P: S(P) / D.data[0].grid.scale_factor(P)


def steepest(size, D, k, n=80, seed=0):
    """The fastest growth met between places two of nest k's cells apart, on lines across its edge at many angles."""
    rng, e, dx, worst = np.random.default_rng(seed), Edge(D, k, D.data[k].grid.dx), D.data[k].grid.dx, 0
    for i in rng.integers(0, len(e.Y), n):
        t, u = rng.uniform(-1.2, 1.2), e.normal[i]
        u = u * np.cos(t) + np.array([-u[1], u[0]]) * np.sin(t)
        for far in (40 * dx, 5 * D.data[0].nest.h0):
            s = np.linspace(-0.4 * far, far, 1200)
            h = size(e.Y[i] + s[:, None] * u)
            m = max(1, int(np.ceil(2 * dx / (s[1] - s[0]))))
            worst = max(worst, (np.abs(h[m:] - h[:-m]) / (s[m] - s[0])).max())
    return worst


# (nests, the fastest growth allowed anywhere)
DESIGNS = {
    "30 m in 1 km": (lambda: nests(), 0.2),
    "slower": (lambda: nests({"rate": 0.08}), 0.2),
    "faster": (lambda: nests({"rate": 0.35}), 0.35),
    "one inside the other": (lambda: nests({"rate": 0.1}, middle=True), 0.2),
    "the finer sizes outside": (lambda: [ED.Nest("o", [OUTER], [COAST], h0=300, size=EF.SizeOptions(dis=0.1, max_el=400)),
                                         ED.Nest("i", [MIDDLE], [COAST], h0=1500, size=EF.SizeOptions(dis=0.2, max_el=4000))], 0.2),
    "neighbours": (lambda: nests() + [ED.Nest("next", [box(-74.84, 38.45, -74.7, 38.55)], [COAST], h0=300, size=EF.SizeOptions(dis=0.1, max_el=900))], 0.2),
}


@pytest.mark.parametrize("name", DESIGNS)
def test_no_size_grows_faster_than_allowed(name):
    make, limit = DESIGNS[name]
    N = make()
    D, S, size = built(N)
    B = [EF.build_nest_size(D, k) for k in range(len(N))]
    J = EF.join(D, B)
    for k in range(1, len(N)):
        assert steepest(J, D, k) < limit * 1.03                     # as defined (the nests' own gradation is held within 2%)
        assert steepest(size, D, k) < limit * 1.10                  # as held on the grids and tiles


def test_no_step_at_the_edge_and_nothing_finer_than_needed():
    N = nests()
    D, S, size = built(N)
    e = Edge(D, 1, 200.0)
    eps = 0.02 * D.data[1].grid.dx
    a, b = size(e.Y - eps * e.normal), size(e.Y + eps * e.normal)
    assert np.abs(b / a - 1).max() < 0.005
    P = D.data[0].grid.points()
    P = P[ED.inpoly(P, D.data[0].outline_edges)][::7]
    own = EF.build_nest_size(D, 0)
    assert (size(P) <= np.maximum(own.grid.interp(own.H, P), 0) * 1.03)[~ED.inpoly(P, D.data[1].outline_edges)].all()
    d = np.array([np.hypot(*(e.Y - p).T).min() for p in P])           # far from the nest the coarse sizes are as asked for
    far = 30 + 0.2 * d > 5000 * 1.05
    assert far.any() and np.allclose(size(P[far]), own.grid.interp(own.H, P[far]), rtol=1e-3)


def test_cones_are_exact():
    rng = np.random.default_rng(3)
    A = rng.uniform(0, 1e4, (400, 2))
    B = A + rng.uniform(-300, 300, (400, 2))
    va = rng.uniform(10, 300, 400)
    vb = va + rng.uniform(-0.14, 0.14, 400) * np.hypot(*(B - A).T)
    P = np.vstack([rng.uniform(-2e3, 1.2e4, (1500, 2)), 0.3 * A + 0.7 * B])
    f = np.linspace(0, 1, 801)[:, None, None]
    Y, v = (A + f * (B - A)).reshape(-1, 2), (va + f[:, 0] * (vb - va)).ravel()
    want = np.array([(v + 0.15 * np.hypot(*(Y - p).T)).min() for p in P])
    got = Cones(A, B, va, vb, 0.15, 100.0).below(P, np.full(len(P), 1e9))
    assert (got <= want + 1e-9).all() and np.allclose(got, want, atol=0.05)
    assert np.allclose(Cones(A, B, va, vb, 0.15, 100.0).below(P, np.full(len(P), 60.0)), np.minimum(got, 60))


def test_a_distance_sets_the_growth():
    D, S, size = built(nests({"width": 8000}, largest=1000))
    r = S.rates[1]
    assert 0.1 < r < 0.13                                             # about 970 m in 8 km
    e = Edge(D, 1, 500.0)
    P = e.Y + 8000 * e.normal
    P = P[D.sdf(P) < 0]
    assert (size(P) > 900).mean() > 0.85
    assert built(nests({"width": 16000}, largest=1000))[1].rates[1] == pytest.approx(r / 2, rel=0.05)


def against_the_build(N, view):
    D, S, size = built(N)
    L = view.line()
    full = size(D.from_lonlat(view.domain.to_lonlat(L["points"])))
    return np.abs(L["h"] - full) / full


@pytest.mark.parametrize("middle", [False, True])
@pytest.mark.parametrize("t", [None, {"rate": 0.1}, {"rate": 0.35}, {"width": 10000}])
def test_preview_agrees_with_the_size_function(t, middle):
    N = nests(t, middle)
    assert against_the_build(N, TransitionPreview(N).pair(len(N) - 1)).max() < 0.08


def test_preview_agrees_when_the_grids_are_much_larger_than_its_own():
    N = nests({"rate": 0.15}, h0=200, inner=10, largest=3000)
    p = TransitionPreview(N, cells=100_000)
    assert p.domain.data[0].grid.dx > 5 * 100 and p.domain.data[1].grid.dx > 5 * 5
    assert against_the_build(N, p.pair(1)).max() < 0.10


def test_slower_growth_reaches_further_and_flags_go():
    p = TransitionPreview(nests(largest=1000))
    quick, slow = p.pair(1, [None, {"width": 2000}]), p.pair(1, [None, {"width": 10000}])
    assert quick.rate > 4 * slow.rate and quick.flagged and not slow.flagged and not p.pair(1, [None, None]).flagged
    a, b = quick.line(), slow.line()
    assert a["steepest"] > 3 * b["steepest"] and b["reach"] > 3 * a["reach"] and b["steepest"] <= slow.rate * 1.03


def test_line_goes_out_across_the_edge_where_asked():
    v = TransitionPreview(nests()).pair(1)
    D = v.domain
    L = v.line(D.from_lonlat(np.array([[-74.80, 38.5]]))[0])         # east of the inner nest
    ll = D.to_lonlat(L["points"])
    assert ll[0, 0] < -74.85 < ll[-1, 0] and np.ptp(ll[:, 1]) < 0.01 and L["s"][0] < 0 < L["s"][-1]
    assert np.isclose(D.to_lonlat(L["edge"][None])[0], [-74.85, 38.5], atol=0.01).all()
    assert (np.diff(L["h"][L["s"] > 1000]) > -1).all() and (L["before"] >= L["h"] - 1e-3)[L["s"] > 0].all()


def test_contours_and_region():
    v = TransitionPreview(nests()).pair(1)
    levels, edge, zone = v.map_lines()
    assert 3 <= len(levels) <= 9 and all(lines for _, lines in levels) and edge and zone.any()
    for h, lines in levels:
        assert np.median(np.abs(v.sizes(np.vstack(lines)) / h - 1)) < 0.06
    assert nice_levels(30, 1000) and nice_levels(5, 5) == [] and len(nice_levels(1, 1e5)) <= 9


def test_each_nest_keeps_its_own_setting():
    N = nests({"rate": 0.05}, middle=True)
    N[1].transition = {"rate": 0.12}
    D, S, size = built(N)
    assert S.rates == [None, 0.12, 0.05] and any("around nest 3 sizes grow by at most 0.05 m per metre" in n for n in S.notes)
    s = np.linspace(100, 2000, 50)
    x = D.from_lonlat(np.array([[-74.85, 38.5]])) + np.c_[s, 0 * s]
    assert np.median(np.gradient(size(x), s)) == pytest.approx(0.05, rel=0.03)
    D, S, _ = built(nests({"rate": 0.5}, True))
    assert any("faster than nest 2's gradation" in n for n in EF.check_nests(D, S))


def test_settings_that_make_no_sense():
    for t in ({"width": -5}, {"rate": 0}, {"rate": float("nan")}):
        with pytest.raises(ValueError):
            EF.transition_of(ED.Nest("n", transition=t))
    assert EF.transition_of(ED.Nest("n", transition={"width": "", "rate": None}), width=3) == {"rate": None, "width": 3}
    apart = nests()
    apart[1].outline = [box(-60, 30, -59, 31)]
    for N in (apart, nests()[::-1]):                                  # elsewhere; and the larger one second
        with pytest.raises(ValueError, match="nothing lies around"):
            TransitionPreview(N).pair(1)


def test_state_preview_updates_quickly_and_the_build_uses_it():
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    ring = lambda r: st._register_layer(LineLayer("o", "", CRS.geographic(), [r], [True]), role="domain")["id"]
    sh = st._register_layer(COAST, role="shoreline")["id"]
    base = {"shorelines": [sh], "size": {"dis": 0.2, "max_el": 1000, "g": 0.2}}
    N = [{"name": "a", "outline": ring(OUTER), "h0": 1000, **base}, {"name": "b", "outline": ring(INNER), "h0": 30, **base, "size": {"dis": 0.1, "max_el": 100}}]
    req = lambda t, **kw: {"nests": [N[0], {**N[1], "transition": t}], "k": 1, **kw}
    r = st.transition(req({"width": 2000}))
    assert r["ok"] and r["flag"] and "need about" in r["flag"] and r["shade"] and r["levels"] and r["edge"] and r["parent"] == 0
    kept = st._transition[1]
    t0 = time.time()
    w = st.transition(req({"width": 10000}))
    assert time.time() - t0 < (2 if os.environ.get("CI") is None else 10) and st._transition[1] is kept                 # only the transition was worked out again
    assert w["flag"] is None and w["rate"] < r["rate"] and w["line"]["reach"] > r["line"]["reach"]
    assert st.transition(req(None, at=w["line"]["ends"][1]))["ok"]
    N[1]["h0"] = 60
    st.transition(req(None))
    assert st._transition[1] is not kept
    assert not st.transition({"nests": [N[0]], "k": 1})["ok"]
    q = req({"rate": 0.07})
    assert st.build_domain(q)["ok"]
    assert any("at most 0.07 m per metre" in n for n in st.build_edgefx(q)["notes"])
    assert any("complete within 9,000 m" in n for n in st.build_edgefx(req({"width": 9000}))["notes"])
