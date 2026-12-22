"""How sizes pass between nests: settings per nest, and the preview made before the size function is built (change
improve-boundaries-..., part I)."""
import time

import numpy as np
import pytest

from oceanmeshstudio import domain as ED
from oceanmeshstudio import edgefx as EF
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


def against_the_build(N, view):
    D = ED.Domain(N)
    S = EF.build_size(D)
    L = view.line()
    P = D.from_lonlat(view.domain.to_lonlat(L["points"]))
    full = S(P) / D.data[0].grid.scale_factor(P)
    return np.abs(L["h"] - full) / full


CASES = [None, {"rate": 0.1}, {"rate": 0.35}, {"mode": "blend"}, {"mode": "blend", "width": 2000}, {"mode": "blend", "width": 10000, "power": 2}]


@pytest.mark.parametrize("middle", [False, True])
@pytest.mark.parametrize("t", CASES)
def test_preview_agrees_with_the_size_function(t, middle):
    N = nests(t, middle)
    assert against_the_build(N, TransitionPreview(N).pair(len(N) - 1)).max() < 0.03


def test_preview_agrees_when_the_grids_are_much_larger_than_its_own():
    N = nests({"mode": "blend", "width": 5000}, h0=200, inner=10, largest=3000)
    p = TransitionPreview(N, cells=100_000)
    assert p.domain.data[0].grid.dx > 5 * 100 and p.domain.data[1].grid.dx > 5 * 5
    assert against_the_build(N, p.pair(1)).max() < 0.10


def test_a_wider_blend_is_smoother_and_flags_go():
    N = nests(largest=1000)                                         # 30 m in 1 km
    p = TransitionPreview(N)
    blend = lambda w: p.pair(1, [None, {"mode": "blend", "width": w}])
    narrow, wide = blend(2000), blend(10000)
    assert narrow.steepest() > 1.5 * wide.steepest() and narrow.line()["steepest"] > 1.5 * wide.line()["steepest"]
    assert narrow.flagged(narrow.steepest()) and not wide.flagged(wide.steepest())
    assert wide.line()["reach"] > 2 * narrow.line()["reach"]
    for t in (None, {"mode": "blend"}, {"rate": 0.1}):
        v = p.pair(1, [None, t])
        assert not v.flagged(max(v.steepest(), v.line()["steepest"])), t
    fast = p.pair(1, [None, {"rate": 0.4}])
    assert fast.flagged(fast.steepest())


def test_line_goes_out_across_the_edge_where_asked():
    N = nests()
    v = TransitionPreview(N).pair(1)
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
    for h, lines in [q for q in levels if q[0] >= 250]:              # smaller ones lie within a cell of the nest's edge
        assert np.abs(v.sizes(np.vstack(lines)) / h - 1).max() < 0.05
    assert nice_levels(30, 1000) and nice_levels(5, 5) == [] and len(nice_levels(1, 1e5)) <= 9


def test_each_nest_keeps_its_own_setting():
    N = nests({"rate": 0.05}, middle=True)
    N[1].transition = {"mode": "blend", "width": 8000}
    S = EF.build_size(ED.Domain(N))
    assert any("nest 3 blended into the coarser nests by gradation at a growth rate of 0.05" in n for n in S.notes)
    assert any("nest 2 blended into the coarser nests by blend over 8,000 m" in n for n in S.notes)
    G = S.nests[1].grid
    g = np.hypot(*np.gradient(S.nests[1].H.astype(float), G.dx))
    P = G.points()
    ll = S.domain.to_lonlat(P)
    near = ((ll[:, 0] > -74.84) & (ll[:, 0] < -74.80) & (ll[:, 1] > 38.46) & (ll[:, 1] < 38.54)).reshape(G.shape)
    assert np.median(g[near]) == pytest.approx(0.05, rel=0.1)
    assert any("faster than nest 2's gradation" in n for n in EF.check_nests(ED.Domain(nests({"rate": 0.5}, True))))


def test_settings_that_make_no_sense():
    for t in ({"mode": "jump"}, {"mode": "blend", "width": -5}, {"rate": 0}):
        with pytest.raises(ValueError):
            EF.transition_of(ED.Nest("n", transition=t))
    assert EF.transition_of(ED.Nest("n", transition={"mode": "blend", "width": "", "power": None}), width=3)["width"] == 3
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
    r = st.transition(req({"mode": "blend", "width": 2000}))
    assert r["ok"] and r["flag"] and "widen the blend" in r["flag"] and r["shade"] and r["levels"] and r["edge"] and r["parent"] == 0
    kept = st._transition[1]
    t0 = time.time()
    w = st.transition(req({"mode": "blend", "width": 10000}))
    assert time.time() - t0 < 2 and st._transition[1] is kept                 # only the transition was worked out again
    assert w["flag"] is None and w["steepest"] < r["steepest"] and w["line"]["reach"] > r["line"]["reach"]
    assert st.transition(req(None, at=w["line"]["ends"][1]))["ok"]
    N[1]["h0"] = 60
    st.transition(req(None))
    assert st._transition[1] is not kept
    assert not st.transition({"nests": [N[0]], "k": 1})["ok"]
    q = req({"rate": 0.07})
    assert st.build_domain(q)["ok"]
    assert any("growth rate of 0.07" in n for n in st.build_edgefx(q)["notes"])
    assert any("by blend" in n for n in st.build_edgefx(req({"mode": "blend"}))["notes"])


def test_the_step_at_the_edge_is_reported():
    """The coarser grid's cells are h0/2 wide: right outside the nest its sizes are already larger (as built, too)."""
    a = TransitionPreview(nests()).pair(1).line()
    b = TransitionPreview([nests()[0], ED.Nest("m", [INNER], [COAST], h0=600, size=EF.SizeOptions(dis=0.1, max_el=900))]).pair(1).line()
    assert a["step"][1] > 1.4 * a["step"][0] and b["step"][1] < 1.3 * b["step"][0]
