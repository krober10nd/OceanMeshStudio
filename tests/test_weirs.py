"""Weirs as internal boundaries (part C): no elements inside at any width, faces kept as edges, checks and repair."""
import numpy as np
import pytest

from oceanmeshstudio import geodata as G
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.domain import Domain, Nest
from oceanmeshstudio.edgefx import SizeOptions, build_size
from oceanmeshstudio.meshgen import generate, weir_report
from oceanmeshstudio.weirs import check_weirs, crest_points, cut_back, make_weir

BOX = np.array([[-75, 38], [-74.8, 38], [-74.8, 38.2], [-75, 38.2]], float)
STRAIGHT = [[-74.95, 38.1], [-74.85, 38.1]]
UP = [[-74.9, 38.05], [-74.9, 38.15]]


def layer(name, parts, closed=False):
    return G.LineLayer(name, "", CRS.geographic(), [np.array(p, float) for p in parts], [closed] * len(parts))


def domain(lines, width=None, spacing=None, h0=500, shore=(), constraints=(), names=None):
    W = [(layer(names[i] if names else f"weir {i + 1}", [q]), 3.0, width, spacing) for i, q in enumerate(lines)]
    return Domain([Nest("bay", [BOX], list(shore), h0=h0, size=SizeOptions(max_el=2000), weirs=W, constraints=list(constraints))])


def check_mesh(m, D):
    for r in weir_report(m, D):
        assert r["inside"] == 0 and r["faces"] == r["of"]
    a, b, c = (m.xy[m.tri[:, i]] for i in range(3))
    assert ((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0] > 0).all()


@pytest.mark.parametrize("width", [None, 100, 30, 5, 1])
def test_no_elements_inside_at_any_width(width):
    D = domain([STRAIGHT], width)
    m = generate(D, build_size(D), itmax=40)
    check_mesh(m, D)
    w = [b for b in m.boundaries if b.ibtype == 24][0]
    assert len(w.nodes) == len(w.back) == 17 and m.boundary_nodes[np.r_[w.nodes, w.back]].all()
    P = D.from_lonlat(m.xy)
    assert np.allclose(np.hypot(*(P[w.nodes] - P[w.back]).T), width or 250, rtol=1e-6)      # true pairs
    assert w.extra[0].split()[:2] == [str(w.back[0] + 1), "3"]


@pytest.mark.parametrize("line", [[[-74.95, 38.08], [-74.9, 38.13], [-74.85, 38.08]], [[-74.95, 38.1], [-74.9, 38.1], [-74.9, 38.15]]])
@pytest.mark.parametrize("width", [250, 25])
def test_bent_weirs_survive_cleaning_and_improvement(line, width):
    from oceanmeshstudio.pipeline import improve
    D = domain([line], width)
    m = generate(D, build_size(D), itmax=40)
    check_mesh(m, D)
    n = improve(m).mesh
    check_mesh(n, D)
    a, b = ([s for s in x.boundaries if s.ibtype == 24][0] for x in (m, n))
    assert np.array_equal(m.xy[a.nodes], n.xy[b.nodes]) and np.array_equal(m.xy[a.back], n.xy[b.back])


def test_signed_distance_sees_a_weir_thinner_than_a_cell():
    D = domain([STRAIGHT], 10)
    c = D.all_weirs()[0].crest[3:-3]
    n = np.array([0.0, 1.0])
    assert np.allclose(D.sdf(c), 5, atol=0.05)                              # inside the weir: outside the water
    for d in (6, 50, 400, 2000):
        assert np.allclose(D.sdf(c + d * n), -(d - 5), rtol=0.02, atol=0.6)


def test_weir_cut_from_a_shoreline_taken_from_elevation():
    z = np.full((120, 120), -10, np.float32)
    dem = G.RasterLayer("dem", "", CRS.geographic(), 120, 120, -75.1, 38.3, 1 / 300, -1 / 300, lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])
    D = Domain([Nest("bay", [BOX], [], dems=[dem], source="dem", h0=500, size=SizeOptions(max_el=2000), weirs=[(layer("w", [STRAIGHT]), 2.0, 30)])])
    check_mesh(generate(D, build_size(D), itmax=30), D)


def test_spacing_and_sizes_near_the_weir():
    D = domain([STRAIGHT], 10, spacing=100)
    S = build_size(D)
    w = D.all_weirs()[0]
    assert abs(np.median(np.hypot(*np.diff(w.front, axis=0).T)) - 100) < 5
    assert S(w.crest[5:-5]).max() < 150
    check_mesh(generate(D, S, itmax=40), D)


def test_geometry():
    w = make_weir([[0, 0], [1000, 0], [1000, 1000]], 20, 2, 100)
    assert np.array_equal(w.crest[10], [1000, 0]) and len(w.crest) == 21
    assert np.allclose(w.front[9], [990, 10]) and np.allclose(w.back[9], [1010, -10])        # the mitre keeps the width
    assert len(crest_points(np.array([[0, 0], [250.0, 0]]), 100)) in (3, 4)
    assert not make_weir([[0, 0], [150, 0]], 20, 2, 100).ok


def test_no_island_string_from_the_tips_of_a_weir():
    from oceanmeshstudio.boundary import make_bc
    D = domain([STRAIGHT], 30)
    m, cnt = make_bc(generate(D, build_size(D), itmax=30), method="domain", domain=D)
    assert cnt["weir"] == 1 and sorted(b.ibtype for b in m.boundaries) == [0, 24]


def kinds(D):
    return [(p["severity"], p["kind"]) for p in check_weirs(D)]


def test_checks():
    assert kinds(domain([STRAIGHT], 30)) == []
    assert kinds(domain([STRAIGHT, UP], 30)) == [("error", "crossing")]
    assert kinds(domain([STRAIGHT, [[-74.95, 38.102], [-74.85, 38.102]]], 30)) == [("error", "close")]
    assert ("error", "self") in kinds(domain([[[-74.95, 38.05], [-74.85, 38.15], [-74.85, 38.05], [-74.95, 38.15]]], 30))
    assert kinds(domain([[[-74.95, 38.1], [-74.94, 38.1]]], 30)) == [("error", "short")]
    assert kinds(domain([[[-74.85, 38.1], [-74.75, 38.1]]], 30)) == [("error", "nest edge")]
    assert kinds(domain([STRAIGHT], 600)) == [("warning", "wide")]
    assert ("error", "bend") in kinds(domain([[[-74.95, 38.05], [-74.9, 38.15], [-74.899, 38.05]]], 3000))
    isl = layer("coast", [[[-74.92, 38.08], [-74.88, 38.08], [-74.88, 38.12], [-74.92, 38.12]]], True)
    assert ("error", "shoreline") in kinds(domain([STRAIGHT], 30, shore=[isl]))


@pytest.mark.parametrize("case", ["crossing", "shoreline", "nest edge"])
def test_suggested_repair_clears_the_problem(case):
    isl = layer("coast", [[[-74.92, 38.08], [-74.88, 38.08], [-74.88, 38.12], [-74.92, 38.12]]], True)
    lines, shore = {"crossing": ([STRAIGHT, UP], []), "shoreline": ([STRAIGHT], [isl]), "nest edge": ([[[-74.9, 38.1], [-74.75, 38.1]]], [])}[case]
    D = domain(lines, 30, shore=shore)
    p = check_weirs(D)[0]
    keep, gone = cut_back(D, p)
    assert len(keep) == (1 if case == "nest edge" else 2) and gone
    fixed = [q for i, q in enumerate(lines) if i != p["weir"]] + keep
    D = domain(fixed, 30, shore=shore)
    assert kinds(D) == []
    check_mesh(generate(D, build_size(D), itmax=30), D)


def test_constraint_line_across_a_weir_is_cut_not_the_weir():
    D = domain([STRAIGHT], 30, constraints=[layer("road", [UP])])
    m = generate(D, build_size(D), itmax=40)
    check_mesh(m, D)
    assert m.constraint_edges_present().all()


def test_state_blocks_generation_until_repaired(tmp_path):
    import time
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    o = st._register_layer(layer("outline", [BOX], True), role="domain")["id"]
    a = st._register_layer(layer("one", [STRAIGHT]), role="weir")["id"]
    b = st._register_layer(layer("two", [UP]), role="weir")["id"]
    req = {"nests": [{"name": "bay", "outline": o, "shorelines": [], "dems": [], "h0": 500, "size": {"max_el": 2000}}],
           "weirs": [{"id": a, "crest": 2, "width": 30}, {"id": b, "crest": 4, "width": 30, "spacing": 400}]}
    r = st.build_domain(req)
    assert r["ok"] and [w["pairs"] for w in r["weirs"]][0] == 17 and r["weirs"][1]["spacing"] == 400
    p = r["weir_issues"][0]
    assert p["severity"] == "error" and p["message"] == "two crosses one" and p["repair"]
    st.build_edgefx(req)
    g = st.build_generate({})
    assert not g["ok"] and "two crosses one" in g["message"]
    pre = st.weir_fix({"issue": 0})
    assert pre["ok"] and len(pre["keep"]) == 2 and len(st.layers[b].parts) == 1            # a preview changes nothing
    fix = st.weir_fix({"issue": 0, "apply": True})
    assert fix["ok"] and "domain" in fix["stale"] and len(st.layers[b].parts) == 2
    assert not st.weir_fix({"issue": 0, "apply": True})["ok"]                              # not twice on an old domain
    st.vector_edit({"id": b, "op": "undo"})
    assert len(st.layers[b].parts) == 1 and np.allclose(st.layers[b].parts[0], UP)
    st.weir_fix({"issue": 0, "apply": True})
    assert st.build_domain(req)["weir_issues"] == []
    st.build_edgefx(req)
    c = st.constraints_build({})
    assert "3 weirs are kept" in c["message"]
    assert st.build_generate({"itmax": 30, "bc": "none"})["ok"]
    for _ in range(600):
        if not st.job["running"]:
            break
        time.sleep(0.1)
    log = "\n".join(st.job["log"])
    assert st.job["error"] is None and "warning" not in log and log.count("0 elements inside") == 3
    row = next(x for x in st.bc_list({})["rows"] if x["type"] == "weir")
    assert row["crest"] in ([2.0, 2.0], [4.0, 4.0]) and abs(row["width"] - 30) < 0.5
    check_mesh(st.mesh, st.build["domain"])
