"""Size settings checked against each other; distance and feature size as one choice (change
rework-inputs-layers-and-constraints, part D).

Author: Keith Roberts.
"""
import math
import sys
from pathlib import Path

import numpy as np

from oceanmeshstudio import edgefx as EF
from oceanmeshstudio.edgefx import SizeOptions, check_options, size_range

sys.path.insert(0, str(Path(__file__).resolve().parent))


def _fields(issues, level=None):
    return {i["field"] for i in issues if level is None or i["level"] == level}


def test_maximum_below_h0_is_an_error():
    iss = check_options(30, SizeOptions(max_el=20))
    assert _fields(iss, "error") == {"max_el"}
    assert "below this nest's smallest size (h0 = 30 m)" in iss[0]["message"]
    iss = check_options(30, SizeOptions(max_el=[[20, -10, 0], [500, 0, 50]]))
    assert _fields(iss, "error") == {"max_el"} and "elevations -10 to 0 m" in iss[0]["message"]


def test_nearshore_limits():
    assert _fields(check_options(30, SizeOptions(max_el_ns=10)), "error") == {"max_el_ns"}
    iss = check_options(30, SizeOptions(max_el=2000, max_el_ns=5000))
    assert _fields(iss, "warning") == {"max_el_ns"} and "never take effect" in iss[0]["message"]
    assert check_options(30, SizeOptions(max_el=2000, max_el_ns=500)) == []


def test_bounds_channels_overlaps_and_attractors():
    iss = check_options(30, SizeOptions(bounds=[[10, 400, -50, 0], [500, 100, 0, 10], [40, 20, 10, 20]]))
    msgs = {(i["level"], i["message"]) for i in iss}
    assert ("warning", "size bounds for elevations -50 to 0 m: the lower bound 10 m is below this nest's smallest size "
                       "(h0 = 30 m) and is raised to h0") in msgs
    assert ("error", "size bounds for elevations 0 to 10 m: the upper bound 100 m is below the lower 500 m") in msgs
    assert ("error", "size bounds for elevations 10 to 20 m: the upper bound 20 m is below the lower 40 m") in msgs
    assert _fields(check_options(30, SizeOptions(ch=0.5, min_el_ch=10)), "warning") == {"min_el_ch"}
    assert check_options(30, SizeOptions(ch=0.5, min_el_ch=10, max_el=math.inf))[0]["message"].startswith("smallest channel size 10 m")
    assert _fields(check_options(30, SizeOptions(max_el=[[500, -10, 5], [800, 0, 50]])), "warning") == {"max_el"}
    assert _fields(check_options(30, SizeOptions(g=[[0.2, -10, 5], [0.3, 0, 50]])), "warning") == {"g"}
    o = SizeOptions(lines=[(None, 10, 0.1, 500), (None, 100, 0.1, 50)])
    iss = check_options(30, o)
    assert ("warning", "attractor") in {(i["level"], i["field"]) for i in iss}
    assert ("error", "attractor") in {(i["level"], i["field"]) for i in iss}


def test_size_range():
    assert size_range(30, SizeOptions()) == (30.0, math.inf)
    assert size_range(30, SizeOptions(max_el=5000)) == (30.0, 5000.0)
    assert size_range(30, SizeOptions(max_el=[[500, -10, 0], [3000, 0, 50]])) == (30.0, 3000.0)


def test_distance_and_feature_size_are_one_choice():
    from oceanmeshstudio.gui.server import size_options
    o = size_options({"use_dis": True, "dis": 0.15, "use_fs": True, "fs": 3})
    assert o.dis == 0 and o.fs == 3 and o.both_shore
    assert _fields(check_options(1000, o, o.both_shore), "warning") == {"shore"}
    o = size_options({"use_dis": True, "dis": 0.15, "use_fs": False})
    assert o.dis == 0.15 and o.fs == 0 and not o.both_shore


def test_checks_across_nests():
    from oceanmeshstudio.domain import Domain, Nest
    from test_nest_shorelines import COARSE, INNER, OUTER
    D = Domain([Nest("outer", outline=[OUTER], shorelines=[COARSE], h0=2000.0, size=SizeOptions(max_el=400)),
                Nest("inner", outline=[INNER], shorelines=[COARSE], h0=500.0, size=SizeOptions(g=0.2), transition={"rate": 0.4})])
    notes = EF.check_nests(D, None)
    assert any("nest 1's largest size (400 m) is below nest 2's smallest size (h0 = 500 m)" in n for n in notes)
    assert any("around nest 2 sizes grow by 0.4 m per metre, faster than nest 1's gradation (0.2)" in n for n in notes)
    D.data[0].z = np.full((4, 4), -4000.0)             # deep water and a long time step: the Courant limit
    D.data[0].nest.size.dt = 60.0
    notes = EF.check_nests(D, None)
    assert any("needs elements of at least" in n and "more than h0" in n for n in notes)
    assert any("cannot be met there" in n for n in notes)


def _state():
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, OUTER, lines
    st = State(None, None)
    dom = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    sh = st._register_layer(COARSE, role="shoreline")["id"]
    return st, dom, sh


def test_state_size_check_and_build_refusal():
    st, dom, sh = _state()
    req = {"nests": [{"name": "n", "outline": dom, "h0": 1500, "shorelines": [sh], "window": 0,
                      "size": {"use_dis": True, "dis": 0.2, "max_el": 1000}}]}
    r = st.size_check(req)
    c = r["nests"][0]
    assert c["h0"] == 1500 and c["range"] == [1500, 1000] and _fields(c["issues"], "error") == {"max_el"}
    assert st.build_domain(req)["ok"]
    b = st.build_edgefx(req)
    assert not b["ok"] and b["message"].startswith("Size settings to fix first: nest 1: largest size 1,000 m")
    req["nests"][0]["size"]["max_el"] = 5000
    req["nests"][0]["size"]["max_el_ns"] = 8000
    b = st.build_edgefx(req)
    assert b["ok"] and any(n.startswith("check: nest 1: nearshore largest size 8,000 m can never take effect") for n in b["notes"])
    assert st.size_check(req)["nests"][0]["range"] == [1500, 5000]
