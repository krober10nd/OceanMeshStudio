"""Building a saved project without the viewer: the same mesh, settings changed for a run, and everything wrong said before the work."""
import json

import numpy as np
import pytest

from oceanmeshstudio import build_project, read_mesh, sample
from oceanmeshstudio.cli import main
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.headless import ProjectError, change

SIZE = {"use_dis": False, "dis": 0.15, "use_fs": True, "fs": 3, "use_wl": True, "wl": 30, "period": 12.42, "use_slp": False, "slp": 15, "fl": "none", "use_ch": False,
        "ch": 0.5, "angle": 60, "min_el_ch": 100, "max_el": "", "max_el_ns": "", "g": 0.2, "bounds": "", "dt": "auto", "cr_max": 0.5, "cr_min": ""}


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    """The sample harbor, coarse, saved as a project."""
    d = tmp_path_factory.mktemp("proj")
    f = sample.write(d / "data")
    st = State(None, None)
    shore, dem = st.add_layer(f["shoreline"])["id"], st.add_layer(f["elevation"])["id"]
    from oceanmeshstudio.crs import lonlat_to_merc
    nests = []
    for n in sample.plan():
        q = np.array(n["outline"])
        lid = st.layer_from_polygon({"coords": lonlat_to_merc(q[:, 0], q[:, 1]).tolist(), "role": "domain", "name": n["name"] + " outline"})["id"]
        nests.append({"name": n["name"], "outline": lid, "globe": False, "south": "", "h0": n["h0"] * 2, "source": "vector", "level": 0, "floodplain": "", "window": 0, "narrow": 0,
                      "min_area": "", "dems": [dem], "shorelines": [shore], "constraints": [], "enabled": True, "size": {**SIZE, "max_el": n["max_el"] * 2}, "transition": None})
    req = {"nests": nests, "features": [], "channels": [], "constraints": [], "weirs": [], "invert": False,
           "generate": {"itmax": 12, "qual_tol": 0.85, "clean": True, "even": False, "bc": "none", "collar": 0.5, "clean_constraints": True, "name": "harbor"}}
    p = d / "harbor.om2c"
    assert st.save_project({"path": str(p), "ui_layers": {}, "state": {"nests": nests, "dem_order": [dem], "build_request": req}})["ok"]
    return p


def quiet(*a, **k):
    said = []
    r = build_project(*a, say=said.append, **k)
    return r, "\n".join(said)


def test_builds_with_depths_and_boundaries(project, tmp_path):
    before = project.read_bytes()
    r, said = quiet(project, tmp_path / "a.14")
    m = read_mesh(tmp_path / "a.14")
    assert r["nodes"] == m.n_nodes > 800 and m.title == "a" and "domain:" in said and "wrote" in said
    assert (m.depth > 0).mean() > 0.8 and {b.kind for b in m.boundaries} == {"open", "land"}
    assert project.read_bytes() == before
    r2, _ = quiet(project, tmp_path / "b.14", depths=False, boundaries=False)
    m2 = read_mesh(tmp_path / "b.14")
    assert np.array_equal(m.xy, m2.xy) and np.array_equal(m.tri, m2.tri) and not m2.boundaries and not m2.depth.any()


def test_channels_are_matched_as_kept_in_the_project(project, tmp_path):
    from oceanmeshstudio import carry as CA
    from oceanmeshstudio import conveyance as CV
    from oceanmeshstudio import load_layer
    dem = load_layer(next((project.parent / "data").glob("*elevation*.tif")))
    r, _ = quiet(project, tmp_path / "a.14")
    C = CV.check(r["mesh"], [dem])
    n = len(CA.flagged(C))
    assert n > 1
    doc = json.loads(project.read_text())
    q = CA.regions(C, [dem])[0]
    one = {"outline": q.outline.tolist(), "axis": q.axis.tolist(), "width": q.width, "flow": 0.7, "deepest": 1.25, "add": True, "keep_step": False, "limit": 20.0, "level": 0.0, "pins": []}
    p = project.with_name("matched.om2c")
    for kept, again in (([one], None), ([], {"limit": 20, "keep_step": False})):
        p.write_text(json.dumps({**doc, "channels": {"cuts": [], "right": [], "kept": kept, "again": again}}))
        s, said = quiet(p, tmp_path / "b.14", overwrite=True)
        assert "channels: " in said and "after" in said and len(CA.flagged(CV.check(s["mesh"], [dem]))) < n and not np.array_equal(s["mesh"].depth[:r["nodes"]], r["mesh"].depth)


def test_settings_and_scale(project, tmp_path):
    e, said = quiet(project, estimate=True)
    fine, _ = quiet(project, settings={"harbor.h0": 50}, estimate=True)
    half, _ = quiet(project, scale=0.5, estimate=True)
    assert e["nodes"] < fine["nodes"] < half["nodes"] and 2.2 < half["nodes"] / e["nodes"] < 4.4 and "nodes" in said
    assert not list(project.parent.glob("*.14"))
    r, said = quiet(project, settings={"2.h0": "60", "all.g": 0.3, "itmax": 5})
    assert r["path"] == str(project.parent / "harbor.14") and "harbor: h0 = 60 (was 100" in said and "coast: g = 0.3 (was 0.2)" in said
    r2, _ = quiet(project, settings={"itmax": 5})
    assert r2["path"].endswith("harbor_2.14")                          # what is there is never replaced


def test_change():
    req = {"nests": [{"name": "a", "h0": 100, "size": dict(SIZE, max_el="500")}, {"name": "b", "h0": 20, "size": dict(SIZE)}], "features": [{"id": 1, "h": 10, "max": None}],
           "generate": {"itmax": 100}}
    r, _ = change(req, {"a.dis": 0.1, "b.slp": 20, "b.wl": 0, "quality": 0.9, "clean": "no", "a.enabled": "no"}, 2)
    a, b = r["nests"]
    assert (a["h0"], a["size"]["max_el"], b["h0"], r["features"][0]["h"]) == (200, 1000, 40, 20)
    assert a["size"]["use_dis"] and not a["size"]["use_fs"] and b["size"]["use_slp"] and not b["size"]["use_wl"] and a["enabled"] is False
    assert r["generate"] == {"itmax": 100, "qual_tol": 0.9, "clean": False} and req["nests"][0]["h0"] == 100
    for bad, word in (({"h0": 30}, "nests: 1 a, 2 b; or all"), ({"c.h0": 1}, "no nest 'c'"), ({"a.hO": 1}, "no setting 'hO'"), ({"a.h0": "x"}, "must be a number"), ({"a.h0": -1}, "more than 0")):
        with pytest.raises(ProjectError, match=word):
            change(req, bad)
    with pytest.raises(ProjectError, match="elevation"):
        change({**req, "nests": [{"name": "a", "h0": 1, "size": dict(SIZE, max_el="100 -10 0; 500 -50 -10")}]}, None, 2)


def test_said_before_the_work(project, tmp_path):
    there = tmp_path / "there.14"
    there.write_text("mine")
    for args, word in (((project, there), "is there already"), ((project, tmp_path / "x.txt"), "must end in"), ((project, tmp_path / "no" / "x.14"), "no folder"),
                       ((tmp_path / "none.om2c",), "could not be read")):
        with pytest.raises(ProjectError, match=word):
            quiet(*args)
    assert there.read_text() == "mine"
    doc = json.loads(project.read_text())
    (tmp_path / "old.om2c").write_text(json.dumps({**doc, "state": {"nests": doc["state"]["nests"]}}))
    with pytest.raises(ProjectError, match="earlier version"):
        quiet(tmp_path / "old.om2c")
    for L in doc["layers"]:
        if L["name"].startswith("harbor_elev"):
            L["path"], L["path_rel"] = str(tmp_path / "gone.tif"), "gone.tif"
    (tmp_path / "moved.om2c").write_text(json.dumps(doc))
    with pytest.raises(ProjectError, match="gone.tif"):
        quiet(tmp_path / "moved.om2c")


def test_command_line(project, tmp_path, capsys):
    assert main(["build", str(project), str(tmp_path / "c.2dm"), "--set", "itmax=5", "--no-boundaries"]) == 0
    assert read_mesh(tmp_path / "c.2dm").n_nodes > 800
    assert main(["build", str(project), str(tmp_path / "c.2dm")]) == 1 and "is there already" in capsys.readouterr().err
    assert main(["build", str(project), "--estimate"]) == 0


def new_narrow_places(before, after):
    """How many elements of after with all three nodes on the edge lie outside those of before.  (Matching a channel that was one element wide already may
    split one of them at the shore: one more element, but no new place.)"""
    from oceanmeshstudio.channels import narrow_elements
    old, at = before.xy[before.tri[narrow_elements(before)]], after.xy[after.tri[narrow_elements(after)]].mean(axis=1)
    cross = lambda a, b, p: (b[:, 0] - a[:, 0]) * (p[1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (p[0] - a[:, 0])
    inside = lambda p: np.any(np.all([cross(old[:, k], old[:, (k + 1) % 3], p) >= 0 for k in range(3)], axis=0))
    return sum(not inside(p) for p in at)


@pytest.mark.parametrize("itmax", [12, 11])            # with 11, a narrow element is split at the shore (with 12 too, on Debian 12); points in rows leave no such places here
def test_built_and_fixed(project, tmp_path, itmax):
    from oceanmeshstudio import changes, timestep
    said = []
    plain = build_project(project, tmp_path / "a.14", {"itmax": itmax, "start": "random"}, say=lambda m: None)
    r = build_project(project, tmp_path / "b.14", {"itmax": itmax, "start": "random"}, fix=True, target=round(timestep.steps(plain["mesh"]).now * 1.1, 3), say=said.append)
    c = changes.read(tmp_path / "b.14")
    assert not c.stale and [s["kind"] for s in c.runs[0]["steps"]] == ["quality", "timestep", "channel"] and any(s.startswith("Time step: ") for s in said)
    assert timestep.steps(r["mesh"]).now > timestep.steps(plain["mesh"]).now and "inverted" not in r["issues"]
    assert plain["issues"].get("bridge") and not new_narrow_places(plain["mesh"], r["mesh"])
    with pytest.raises(ProjectError, match="depths"):
        build_project(project, tmp_path / "c.14", fix=True, target=2, depths=False, say=lambda m: None)


def test_the_ways_to_start_and_to_join_lines(project):
    """start, lines and lost, as in Generate mesh; a project from before 2.0 says that its mesh will differ."""
    r, said = quiet(project, settings={"itmax": 5})
    assert "before version 2.0" in said
    r2, said = quiet(project, settings={"itmax": 5, "start": "random", "lines": "apart", "lost": 0.7})
    assert "before version 2.0" not in said and r2["nodes"] != r["nodes"]
    for bad in ({"start": "middle"}, {"lines": "both"}):
        with pytest.raises(ProjectError, match="must be"):
            quiet(project, settings=bad)
