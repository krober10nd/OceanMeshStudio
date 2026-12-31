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



def test_smoothing_off_by_default_everywhere():
    """Shoreline smoothing is off by default in every nest (it moves the meshing boundary off the shoreline); a
    value given explicitly, as an older project holds, is kept."""
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.gui.server import State
    assert Nest("n").window == 0
    st = State(None, None)
    w = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    c = st._register_layer(COARSE, role="shoreline")["id"]
    nests = st._nests_from_specs([{"name": "outer", "outline": w, "h0": 2000, "shorelines": [c]},
                                  {"name": "old", "outline": w, "h0": 2000, "shorelines": [c], "window": 5}])
    assert nests[0].window == 0 and nests[1].window == 5
    # with the default, the meshing boundary passes through the resampled shoreline points: no moving average
    notes = lambda **kw: [t for d in Domain([Nest("outer", outline=[OUTER], shorelines=[COARSE], h0=2000.0, **kw)]).data
                          for t in d.notes]
    assert not any("smoothed over" in t for t in notes())
    assert any("smoothed over 5 points" in t for t in notes(window=5))

# ----------------------------------------------------------------------------- B: constraints kept and dropped
def test_constraint_fates_and_per_layer_counts():
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    from oceanmeshstudio.constraints import FATES, build_constraints, fate_pieces
    t = np.linspace(0, 1, 60)
    road = np.c_[-75.9 + 0.8 * t, np.full(60, 38.5)]                   # crosses the coast at -75.30: its east end dropped
    levee = np.c_[-75.7 + 0.0 * t, 38.3 + 0.4 * t]                     # crosses the road: a conflict
    speck = np.array([[-75.85, 38.2], [-75.849, 38.2]])                  # far shorter than a size: too short
    roads = G.LineLayer("roads", "", CRS.geographic(), [road, speck], [False, False])
    levees = G.LineLayer("levees", "", CRS.geographic(), [levee], [False])
    D = Domain([Nest("n", [OUTER], [COARSE], h0=1000.0, size=SizeOptions(h0=1000.0, dis=0.2, max_el=3000.0), constraints=[roads, levees])])
    S = build_size(D)
    both = build_constraints(D, S)                                      # by default the levee and the road share a node
    assert both.stats["conflicts"] == 0 and both.stats["shared"] > 0 and {f for f, _, _ in fate_pieces(both)} >= {0, 1, FATES.index("shared")}
    cs = build_constraints(D, S, meeting="apart")
    assert len(cs.fate) == len(cs.all_points) == cs.stats["points_in"]
    assert cs.stats["near_boundary"] > 0 and cs.stats["conflicts"] > 0
    ll = D.to_lonlat(cs.all_points)
    assert (cs.fate[ll[:, 0] > -75.30] == 1).all()                      # on land or at the coast: near the boundary
    rows = {r["layer"]: r for r in cs.per_layer}
    assert set(rows) == {"roads", "levees"}
    for r in rows.values():
        assert r["points"] == sum(r[f] for f in FATES)
    assert rows["roads"]["kept"] + rows["levees"]["kept"] == cs.stats["points"]
    assert rows["roads"]["near_boundary"] > 0
    pieces = fate_pieces(cs)
    kinds = {f for f, _, _ in pieces}
    assert 0 in kinds and 1 in kinds and 2 in kinds
    # a dropped piece reaches the kept point next to it, so the two join on the map
    kept = {tuple(np.round(p, 6)) for p in cs.points}
    drop_ends = [tuple(np.round(Q[0], 6)) for f, _, Q in pieces if f == 1] + [tuple(np.round(Q[-1], 6)) for f, _, Q in pieces if f == 1]
    assert any(e in kept for e in drop_ends)


def test_state_constraint_preview_has_pieces_and_table(tmp_path):
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    dom = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    sh = st._register_layer(COARSE, role="shoreline")["id"]
    t = np.linspace(0, 1, 40)
    cid = st._register_layer(G.LineLayer("roads", "", CRS.geographic(), [np.c_[-75.9 + 0.8 * t, np.full(40, 38.5)]], [False]), role="constraint")["id"]
    req = {"nests": [{"name": "n", "outline": dom, "h0": 1000, "shorelines": [sh], "window": 0, "size": {"dis": 0.2, "max_el": 3000}}],
           "constraints": [cid]}
    assert st.build_domain(req)["ok"]
    assert st.build_edgefx(req)["ok"]
    r = st.constraints_preview({"collar": 0.5, "clean": True})
    assert r["ok"] and r["per_layer"][0]["layer"] == "roads" and r["dropped"]
    assert {d["reason"] for d in r["dropped"]} <= {"near_boundary", "conflict", "short"}


# ----------------------------------------------------------------------------- C: Build stage defaults
def test_stop_target_default_is_0_85():
    import inspect
    from oceanmeshstudio.meshgen import generate
    from oceanmeshstudio.gui.server import HERE
    assert inspect.signature(generate).parameters["qual_tol"].default == 0.85
    assert 'id="gqual" value="0.85"' in (HERE / "index.html").read_text()


# ----------------------------------------------------------------------------- constraints only in their nest
def test_constraint_enforced_only_in_its_nest_and_clipped_first():
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    from oceanmeshstudio.constraints import build_constraints
    t = np.linspace(0, 1, 400)
    long_line = G.LineLayer("national", "", CRS.geographic(), [np.c_[-75.95 + 0.6 * t, 38.5 + 0.0 * t]], [False])
    def dom(inner_cons, outer_cons):
        return Domain([Nest("outer", [OUTER], [COARSE], h0=1000.0, window=0, size=SizeOptions(h0=1000.0, dis=0.2, max_el=3000.0), constraints=outer_cons),
                       Nest("inner", [INNER], [COARSE], h0=200.0, window=0, size=SizeOptions(h0=200.0, dis=0.2, max_el=1000.0), constraints=inner_cons)])
    D = dom([long_line], [])
    S = build_size(D)
    cs = build_constraints(D, S)
    assert cs.stats["points"] > 0
    assert (D.nest_of(cs.points) == 1).all()                       # every kept point where nest 2 decides
    assert cs.per_layer[0]["nests"] == [2]
    # cut to nest 2's surroundings before resampling: far fewer points than resampling the whole line at its h0
    whole = int(np.hypot(*np.diff(D.from_lonlat(long_line.parts[0]), axis=0).T).sum() / 200.0)
    assert cs.stats["points_in"] < 0.8 * whole
    # in both nests: kept on either side of nest 2's outline
    D2 = dom([long_line], [long_line])
    cs2 = build_constraints(D2, build_size(D2))
    k = D2.nest_of(cs2.points)
    assert set(np.unique(k)) == {0, 1} and cs2.per_layer[0]["nests"] == [1, 2]


def test_server_old_requests_keep_the_finest_nest_rule():
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    o = st._register_layer(lines("nest outline", INNER[:-1]), role="domain")["id"]
    w = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    t = np.linspace(0, 1, 20)
    c = st._register_layer(G.LineLayer("levee", "", CRS.geographic(), [np.c_[-75.4 + 0.1 * t, np.full(20, 38.5)]], [False]), role="constraint")["id"]
    specs = [{"name": "outer", "outline": w, "h0": 2000}, {"name": "inner", "outline": o, "h0": 500}]
    old = st._nests_from(specs, {"constraints": [c]})
    assert [len(n.constraints) for n in old] == [0, 1]              # no per-nest lists: the finest nest holding it
    new = st._nests_from([{**specs[0], "constraints": [c]}, {**specs[1], "constraints": []}], {"constraints": [c]})
    assert [len(n.constraints) for n in new] == [1, 0]              # per-nest lists are followed
