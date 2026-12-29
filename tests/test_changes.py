"""Fixing the obvious ones on the command line, and what is written down for the viewer."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

import oceanmeshstudio as oms
from oceanmeshstudio import changes as CH
from oceanmeshstudio import conveyance as CV
from oceanmeshstudio import geodata as G
from oceanmeshstudio import obvious as OB
from oceanmeshstudio import timestep as TS
from oceanmeshstudio.cli import main
from oceanmeshstudio.issues import find_issues

sys.path.insert(0, str(Path(__file__).parent))
import test_carry as TC  # noqa: E402

TARGET = 4.8


def files(tmp_path):
    """The mesh of the channel tests, which knows nothing of its river, and the elevation model, in which a bridge closes it."""
    st, dem = TC.viewer(tmp_path)
    oms.write_mesh(tmp_path / "m.14", st.mesh)
    return tmp_path / "m.14", dem


def fixed_on_the_command_line(tmp_path):
    from oceanmeshstudio.gui.server import State
    m, dem = files(tmp_path)
    assert main(["fix", str(m), str(tmp_path / "n.14"), "--target", str(TARGET), "--dem", str(dem)]) == 0
    st = State(oms.read_mesh(tmp_path / "n.14"), tmp_path / "n.14", leaf=4000)
    st._register_layer(G.load_layer(dem))
    return st


def test_fix(tmp_path, capsys):
    m, dem = files(tmp_path)
    a, b = str(m), str(tmp_path / "n.14")
    assert main(["fix", a, "--dry-run", "--target", str(TARGET), "--dem", str(dem)]) == 0
    dry = capsys.readouterr().out
    assert "nothing written" in dry and "changed: " in dry and "left for you: " in dry and not list(tmp_path.glob("*.json")) and not Path(b).exists()
    assert main(["fix", a, b, "--target", str(TARGET), "--dem", str(dem)]) == 0
    out = capsys.readouterr().out
    was, now, L = oms.read_mesh(a).oriented(), oms.read_mesh(b).oriented(), [G.load_layer(dem)]
    assert sum(find_issues(now).counts().values()) < sum(find_issues(was).counts().values()) and TS.steps(now).now > TS.steps(was).now
    C, D = CV.check(was, L), CV.check(now, L)
    assert len(D.worst(20)) < len(C.worst(20)) and "wrote n.14.changes.json" in out
    # nothing that needs a look: the shoreline is where it was
    shore = lambda q: {tuple(sorted(map(tuple, q.xy[e].round(9)))) for e in q.boundary_edges}
    assert shore(was) == shore(now)
    c = CH.read(b)
    assert not c.stale and all(c.count(k, "done") for k in CH.KINDS) and all(c.count(k, "left") for k in CH.KINDS) and [s["kind"] for s in c.runs[0]["steps"]] == list(CH.KINDS)
    json.dumps(c.places, allow_nan=False)
    for q in c.of("quality"):
        assert q["old"] and q["after"]["Flagged elements"] <= q["before"]["Flagged elements"] and q["box"][0] <= q["at"][0] <= q["box"][2] and q["why"]
    # the edges written down were there, and are not now
    pairs = lambda q: {tuple(sorted(map(tuple, q.xy[e].round(8)))) for e in q.edges}
    A, B = pairs(was), pairs(now)
    old = [tuple(sorted([tuple(e[:2]), tuple(e[2:])])) for q in c.of("quality") for e in q["old"]]
    assert sum(e in A for e in old) > 0.95 * len(old) and not any(e in B for e in old)
    assert all(q["target"] == TARGET and q["after"]["Largest time step (s)"] > q["before"]["Largest time step (s)"] for q in c.of("timestep"))
    assert all("shoreline" in q["why"] or "elements" in q["why"] or "line" in q["why"] for q in c.of("timestep", "left"))
    assert any("elevation model seems wrong" in q["what"] and "dry ground" in q["why"] for q in c.of("channel", "left"))
    assert all(q["depths"] and abs(q["after"]["Flow against the elevation model (%)"]) < abs(q["before"]["Flow against the elevation model (%)"]) for q in c.of("channel"))


def test_only_what_is_asked_for(tmp_path, capsys):
    m, dem = files(tmp_path)
    b = str(tmp_path / "n.14")
    assert main(["fix", str(m), b]) == 0
    c = CH.read(b)
    assert {q["kind"] for q in c.places} == {"quality"} and "Time step" not in capsys.readouterr().out
    # what is asked for later is added to it, and what was left of a kind is looked at again
    assert main(["fix", b, str(tmp_path / "o.14"), "--target", str(TARGET)]) == 0
    d = CH.read(tmp_path / "o.14")
    assert len(d.runs) == 2 and d.count("quality", "done") >= c.count("quality", "done") and d.count("timestep", "done") and all(q["run"] == 1 for q in d.places if q["state"] == "left")
    with pytest.raises(SystemExit):
        main(["fix", str(m)])
    flat = oms.read_mesh(m)
    flat.node_attrs["depth"][:] = 0
    oms.write_mesh(tmp_path / "flat.14", flat)
    capsys.readouterr()
    assert main(["fix", str(tmp_path / "flat.14"), b, "--target", "2", "--overwrite"]) == 1 and "interpolate the depths" in capsys.readouterr().err


def test_a_time_step_out_of_reach_changes_nothing(tmp_path):
    m, _ = files(tmp_path)
    was = oms.read_mesh(m).oriented()
    said = []
    now, c = OB.fix(was, target=9.0, quality=False, say=said.append)
    assert now is was or np.array_equal(now.xy, was.xy)
    assert c.count("timestep", "done") == 0 and c.count("timestep", "left") and "nothing was changed" in said[0] and "larger elements" in said[0]


def test_the_commands_for_one_thing_write_it_down_too(tmp_path):
    m, dem = files(tmp_path)
    b, c = tmp_path / "step.14", tmp_path / "flow.14"
    assert main(["timestep", str(m), "--target", str(TARGET), "--fix", str(b)]) == 0
    assert CH.read(b).count("timestep", "done") and {q["kind"] for q in CH.read(b).places} == {"timestep"}
    assert main(["conveyance", str(b), "--dem", str(dem), "--fix", str(c)]) == 0
    r = CH.read(c)
    assert r.count("channel", "done") and r.count("timestep", "done") and len(r.runs) == 2 and "conveyance" in r.runs[1]["command"]


def test_the_file(tmp_path):
    m = TC.rough(200, TC.dem(TC.river(160, 5)))
    p = tmp_path / "a.14"
    oms.write_mesh(p, m)
    assert CH.read(p) is None and len(CH.before(p)) == 0
    c = CH.Changes().begin("x")
    assert c.save(p) is None and not CH.path_of(p).exists()                       # nothing to tell
    c.add("quality", "done", m.xy[0], "elements improved", old=[[0, 0, 1, 1]], before={"Worst quality": np.float64(0.2), "Smallest angle": np.nan})
    c.add("timestep", "left", m.xy[1], "allows 1 s, not 2 s", "both ends lie on the shoreline", target=2.0)
    c.save(p)
    d = CH.read(p)
    assert not d.stale and len(d) == 2 and d.places[0]["before"] == {"Worst quality": 0.2, "Smallest angle": None}
    c.begin("y")
    c.step("timestep", "again")
    assert c.count("timestep") == 0 and c.count("quality") == 1
    # the mesh was changed by something else
    p.write_text(p.read_text().replace("\n", " \n", 1))
    assert CH.read(p).stale and len(CH.before(p)) == 0
    # written anew: what was kept of the mesh before is gone
    oms.write_mesh(p, m, overwrite=True)
    assert CH.read(p) is None and not CH.path_of(p).exists()
    # no harm from a file that is not right
    for text in ("", "{", "[]", '{"format": "OceanMeshStudio changes"}', json.dumps({"format": CH.FORMAT, "mesh": {"print": ""}, "runs": [{}], "places": [{"kind": "quality"}, {"kind": "x"}, 3]})):
        CH.path_of(p).write_text(text)
        got = CH.read(p)
        assert got is None or len(got) == 0
    a = CH.edges_gone(m, m)
    assert a.shape == (0, 4)
    k = m.with_positions(np.where(np.arange(m.n_nodes)[:, None] == 40, m.xy + 1e-5, m.xy))
    assert len(CH.edges_gone(m, k)) == (m.edges == 40).any(axis=1).sum()


def test_in_the_viewer(tmp_path):
    st = fixed_on_the_command_line(tmp_path)
    i = st.meta()["done"]
    json.dumps(i, allow_nan=False)
    r = st.done_places()
    json.dumps(r, allow_nan=False)
    assert not i["stale"] and len(r["places"]) == len(st.done) == sum(i["count"].values()) and i["runs"][0]["command"].startswith("oceanmeshstudio fix")
    lo, hi = st.merc.min(axis=0), st.merc.max(axis=0)
    for q in r["places"]:
        one = st.done_one({"i": q["i"]})
        json.dumps(one, allow_nan=False)
        P = np.array([q["at"], *one["outline"], *np.reshape(one["old"], (-1, 2)), *(d[:2] for d in one["depths"])])
        assert one["ok"] and (P[1 + len(one["outline"]):] >= lo - 1e-9).all() and (P[1 + len(one["outline"]):] <= hi + 1e-9).all() and (np.array(q["at"]) >= lo).all() and (np.array(q["at"]) <= hi).all()
    left = lambda k: [q["i"] for q in st.done_places()["places"] if q["kind"] == k and q["state"] == "left"]
    n = len(left("timestep"))
    assert n
    # fixed in the viewer: settled; undone: left again
    a = st.step_all({"target": TARGET, "bed": True, "most": 60})
    assert a["changed"] and len(left("timestep")) < n
    st.undo_redo("undo")
    assert len(left("timestep")) == n
    # taken as fine, and saved: not left any more; what was done stays
    k = left("quality")[0]
    assert st.done_settle({"i": k})["ok"] and k not in left("quality") and not st.done_settle({"i": 10**6})["ok"] and not st.done_one({"i": -1})["ok"]
    assert st.save(tmp_path / "s.14")["ok"]
    c = CH.read(tmp_path / "s.14")
    assert not c.stale and c.count(state="left") == i_left(i) - 1 and c.count(state="done") == st.done.count(state="done")
    # another coordinate system: the same places on the map
    at = np.array([q["at"] for q in st.done_places()["places"]])
    assert st.project({"to": "EPSG:32631"})["ok"] and np.allclose(np.array([q["at"] for q in st.done_places()["places"]]), at)
    assert st.save(tmp_path / "u.14")["ok"]
    u = CH.read(tmp_path / "u.14")
    q = u.of("timestep")[0]
    assert abs(np.array(q["at"])).max() > 1000 and np.hypot(*(st.mesh.xy - q["at"]).T).min() < 60
    # another mesh knows nothing of it, a project does
    st.undo_redo("undo")
    assert st.save_project({"path": str(tmp_path / "p.om2c")})["ok"] and CH.read(tmp_path / "p_mesh.14") is not None
    oms.write_mesh(tmp_path / "plain.14", st.mesh)
    st.open_mesh(tmp_path / "plain.14")
    assert st.done is None and st.meta()["done"] is None and st.done_places()["places"] == []
    assert st.load_project({"path": str(tmp_path / "p.om2c")})["ok"] and st.done is not None


def i_left(i):
    return sum(v for k, v in i["count"].items() if k.endswith(".left"))
