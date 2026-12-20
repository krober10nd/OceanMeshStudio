"""Shorelines per nest, constraint fates and the Build stage defaults (change fix-nest-shorelines-and-build-clarity)."""
import numpy as np
import pytest

from oceanmeshstudio import geodata as G
from oceanmeshstudio.crs import CRS


def box(x0, y0, x1, y1):
    return np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]], float)


def lines(name, *rings):
    return G.LineLayer(name, "", CRS.geographic(), [np.asarray(r, float) for r in rings], [True] * len(rings))


OUTER = box(-76.0, 38.0, -75.0, 39.0)
INNER = box(-75.5, 38.3, -75.1, 38.7)
COARSE = lines("coarse", box(-75.30, 37.9, -74.9, 39.1))       # land east of -75.30
FINE = lines("fine", box(-75.25, 38.2, -74.9, 38.8))           # land east of -75.25 (inside the nest)


def _boundary_x_inside_inner(nests):
    from oceanmeshstudio.domain import Domain
    D = Domain(nests)
    ll = D.to_lonlat(0.5 * (D.A + D.B))
    inside = (ll[:, 0] > -75.45) & (ll[:, 0] < -75.15) & (ll[:, 1] > 38.35) & (ll[:, 1] < 38.65)
    return ll[inside, 0]


def test_a_nest_uses_only_its_own_shoreline():
    from oceanmeshstudio.domain import Nest
    outer = lambda: Nest("outer", outline=[OUTER], shorelines=[COARSE], h0=2000.0, window=0)
    x = _boundary_x_inside_inner([outer(), Nest("inner", outline=[INNER], shorelines=[FINE], h0=500.0, window=0)])
    assert len(x) > 5 and np.allclose(x, -75.25, atol=2e-3)           # the nest's own shoreline only
    both = _boundary_x_inside_inner([outer(), Nest("inner", outline=[INNER], shorelines=[COARSE, FINE], h0=500.0, window=0)])
    # the old behaviour (every shoreline in every nest): land filled even-odd, so the overlap of the two shorelines
    # became water and both lines were boundary inside the nest
    assert (np.abs(both + 75.30) < 2e-3).any() and (np.abs(both + 75.25) < 2e-3).any()


def test_smoothing_off_keeps_the_shoreline():
    from oceanmeshstudio.domain import Nest
    from oceanmeshstudio.domain import Domain
    jag = lines("jagged", np.array([[-75.25, 38.2], [-75.20, 38.35], [-75.25, 38.5], [-75.20, 38.65], [-75.25, 38.8],
                                     [-74.9, 38.8], [-74.9, 38.2], [-75.25, 38.2]]))
    def dev(window):
        D = Domain([Nest("outer", outline=[OUTER], shorelines=[COARSE], h0=2000.0), Nest("inner", outline=[INNER], shorelines=[jag], h0=300.0, window=window)])
        ll = D.to_lonlat(D.A)
        sel = (ll[:, 1] > 38.36) & (ll[:, 1] < 38.64) & (ll[:, 0] > -75.3) & (ll[:, 0] < -75.15)
        return ll[sel, 0].max() - ll[sel, 0].min()
    assert dev(0) > 0.045 and dev(9) < dev(0)                          # 0: the 0.05 degree teeth stay; smoothing flattens them


def test_display_mask_hides_a_shoreline_inside_other_nests():
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    o = st._register_layer(lines("outline", INNER[:-1]), role="domain")["id"]
    c = st._register_layer(COARSE, role="shoreline")["id"]
    full = len(st.layers[c]._payload)
    r = st.display_mask({"id": c, "nests": [{"outline": "extent", "uses": True}, {"outline": o, "uses": False}]})
    assert r["ok"] and r["changed"] and r["hidden"] > 0 and len(st.layers[c]._payload) < full
    mid = st.layers[c]._seg_mid
    pay = np.frombuffer(st.layers[c]._payload, np.float32).reshape(-1, 4)
    assert len(pay) == r["shown"] == len(mid) - r["hidden"]
    assert not st.display_mask({"id": c, "nests": [{"outline": "extent", "uses": True}, {"outline": o, "uses": False}]})["changed"]
    st.display_mask({"id": c, "nests": [{"outline": "extent", "uses": True}, {"outline": o, "uses": True}]})
    assert len(st.layers[c]._payload) == full


def test_server_builds_nests_with_their_own_shorelines():
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    o = st._register_layer(lines("nest outline", INNER[:-1]), role="domain")["id"]
    w = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    c = st._register_layer(COARSE, role="shoreline")["id"]
    f = st._register_layer(FINE, role="shoreline")["id"]
    nests = st._nests_from_specs([{"name": "outer", "outline": w, "h0": 2000, "shorelines": [c], "window": 5},
                                  {"name": "inner", "outline": o, "h0": 500, "shorelines": [f], "window": 0}])
    assert [L.name for L in nests[0].shorelines] == ["coarse"] and [L.name for L in nests[1].shorelines] == ["fine"]
    assert nests[1].window == 0
