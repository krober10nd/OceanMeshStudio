"""River discharge: shares over the nodes, reading series, fort.20 and NFFR, following the boundary (part D)."""
import json

import numpy as np
import pytest

from oceanmeshstudio import boundary as BC
from oceanmeshstudio import rivers as RV
from oceanmeshstudio.fort15 import make_f15, write_fort15
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.io import read_mesh, write_mesh
from oceanmeshstudio.mesh import Mesh

RUN = ("2026-01-01", "2026-01-02")


def bay():
    """A square with two rivers: 4 nodes on its south side, 6 on its north side; uneven depths; the rest land."""
    n = 13
    x, y = np.meshgrid(np.linspace(-75, -74.9, n), np.linspace(38, 38.1, n))
    k = (np.arange(n - 1)[:, None] * n + np.arange(n - 1)).ravel()
    tri = np.vstack([np.c_[k, k + 1, k + n + 1], np.c_[k, k + n + 1, k + n]])
    dep = 3 + 2 * np.sin(np.arange(n * n) * 1.7)
    m = Mesh(np.c_[x.ravel(), y.ravel()], tri, {"depth": dep}, geographic=True).oriented()
    m, _ = BC.assign_boundary(m, 0, 12, "ocean", True)
    m, _ = BC.assign_boundary(m, 4, 7, "river")
    m, _ = BC.assign_boundary(m, 158, 163, "river")
    return BC.fill_unlabelled(m)[0]


def idx(m):
    """(the 4-node river, the 6-node river) as indexes into mesh.boundaries."""
    return sorted(RV.river_boundaries(m), key=lambda i: len(m.boundaries[i].nodes))


def with_flows(m):
    a, b = idx(m)
    t = [f"2026-01-01 {h:02d}:00" for h in range(24)] + ["2026-01-02 00:00"]
    return RV.set_flow(m, {a: RV.make_flow(100 + 10 * np.arange(25), t, "Small"), b: RV.make_flow(1000.0, None, "Big")})


def oceanmesh2d_shares(z, dist):
    """Riverflux_distribution's loops, copied (depths and the lengths of the edges): (edgesize, percent)."""
    J = len(z)
    es, fa = np.zeros(J), np.zeros(J)
    for j in range(J):
        if j == 0:
            es[j] = 0.5 * dist[0]
            z1 = 0.5 * (z[0] + z[1]); fa[j] = 0.5 * (z[0] + z1) * (0.5 * dist[0])
        elif j == J - 1:
            es[j] = 0.5 * dist[j - 1]
            z1 = 0.5 * (z[j - 1] + z[j]); fa[j] = 0.5 * (z[j] + z1) * (0.5 * dist[j - 1])
        else:
            es[j] = 0.5 * dist[j - 1] + 0.5 * dist[j]
            z1, z2 = 0.5 * (z[j - 1] + z[j]), 0.5 * (z[j] + z[j + 1])
            fa[j] = 0.5 * (z[j] + z1) * (0.5 * dist[j - 1]) + 0.5 * (z[j] + z2) * (0.5 * dist[j])
    return es, fa / fa.sum()


def test_shares_as_oceanmesh2d_and_adding_up():
    m = bay()
    b = m.boundaries[idx(m)[1]]
    width, share, area = RV.node_shares(m, b)
    dist = BC._edge_m(m, b.nodes[:-1], b.nodes[1:])
    es, pc = oceanmesh2d_shares(m.depth[b.nodes], dist)
    assert np.allclose(width, es, rtol=1e-12) and np.allclose(share, pc, rtol=1e-12)
    m = with_flows(m)
    T = RV.flux_table(m, *RUN)
    k = 0
    for i in RV.river_boundaries(m):
        b = m.boundaries[i]
        w = RV.node_shares(m, b)[0]
        q = (T["values"][:, k:k + len(b.nodes)] * w).sum(1)
        k += len(b.nodes)
        want = 1000.0 if b.flow["times"] is None else np.r_[100 + 10 * np.arange(25), 340]
        assert np.allclose(q, want, rtol=1e-10)                      # to far better than 0.01 %


def test_fort20_and_fort15(tmp_path):
    m = with_flows(bay())
    T = RV.flux_table(m, *RUN)
    rows = [float(x) for x in RV.write_fort20(tmp_path / "fort.20", T).read_text().split()]
    assert rows[0] == 3600 and len(rows) == 1 + 26 * 10
    first = m.boundaries[RV.river_boundaries(m)[0]]
    w, s, _ = RV.node_shares(m, first)
    q0 = first.flow["q"][0]
    assert np.allclose(rows[1:1 + len(w)], q0 * s / w, atol=1e-8)            # fort.14's order, first river first
    lines = write_fort15(tmp_path / "fort.15", make_f15(m, *RUN, 2)).read_text().splitlines()
    k = next(i for i, ln in enumerate(lines) if "ANGINN" in ln)
    assert lines[k + 1].split()[0] == "0" and "NFFR" in lines[k + 1] and "NOUTE" in lines[k + 2]
    dry, _ = BC.delete_strings(m, "river")
    assert "NFFR" not in write_fort15(tmp_path / "b.15", make_f15(dry, *RUN, 2)).read_text()


def test_step_and_interpolation():
    m = with_flows(bay())
    T = RV.flux_table(m, *RUN, step=1800)
    assert len(T["times"]) == 50 and not any("warning" in n for n in T["notes"])
    assert any("peaks can be missed" in n for n in RV.flux_table(m, *RUN, step=21600)["notes"])
    a, b = idx(m)
    c = RV.set_flow(m, {a: RV.make_flow(5.0)})
    assert RV.flux_table(c, *RUN)["step"] == 86400                          # constants only: one step is the run


def test_refusals_name_the_river():
    m = with_flows(bay())
    a, b = idx(m)
    with pytest.raises(ValueError, match="Small has no discharge from 2026-01-02 00:00 to 2026-01-03 00:00"):
        RV.flux_table(m, "2026-01-01", "2026-01-03")
    with pytest.raises(ValueError, match="river [12] has no discharge .give 0"):
        RV.flux_table(RV.set_flow(m, {b: None}), *RUN)
    d = m.copy()
    d.node_attrs["depth"][m.boundaries[b].nodes[2]] = -0.5
    with pytest.raises(ValueError, match="Big has 1 node with a depth of zero or less"):
        RV.flux_table(d, *RUN)
    e = m.copy()
    e.boundaries[a].ibtype = 32
    with pytest.raises(ValueError, match="type 32"):
        RV.flux_table(e, *RUN)
    with pytest.raises(ValueError, match="two values"):
        RV.make_flow([1, 2, 3], ["2026-01-01", "2026-01-01", "2026-01-02"])


def test_reading_tables():
    om2d = "2005,1,30,22,0,0,1780,1960,534\n,,30,23,0,0,1960,1960,734\n,,31,0,0,0,1960,,794\n,,1,0,0,0,-1610,1960,872\n"
    r = RV.read_series(text=om2d)
    assert [RV.when(t) for t in r["times"]] == ["2005-01-30 22:00", "2005-01-30 23:00", "2005-01-31 00:00", "2005-02-01 00:00"]
    assert r["q"].shape == (4, 3) and np.isnan(r["q"][2, 1]) and r["q"][3, 0] == -1610
    r = RV.read_series(text="date;Hudson;East River\n2026-01-01T00:00Z;1;2\n2026-01-01T01:00:00-05:00;3;4\n")
    assert r["names"] == ["Hudson", "East River"] and RV.when(r["times"][1]) == "2026-01-01 06:00"
    r = RV.read_series(text="# from a gauge\n2026-01-01 00:00 5\n2026-01-01 12:30 6\n")
    assert r["q"].ravel().tolist() == [5, 6] and RV.when(r["times"][1]) == "2026-01-01 12:30"
    for bad, msg in (("", "empty"), ("1/19/2026,5\n", "2026-01-31"), ("2026-01-01,5\n2026-01-02,5,6\n", "line 2 has 3 columns"),
                     ("2026,1,1,0,0,0\n", "at least one discharge"), ("2026-01-01,abc\n", "line 1")):
        with pytest.raises(ValueError, match=msg):
            RV.read_series(text=bad)


def by_name(m):
    return {m.boundaries[i].flow["name"]: len(m.boundaries[i].nodes) for i in RV.river_boundaries(m) if m.boundaries[i].flow}


def test_discharge_follows_the_boundary():
    from oceanmeshstudio.meshops import extract
    from oceanmeshstudio.operators import renumber
    m = with_flows(bay())
    before = RV.flux_table(m, *RUN)["values"]
    r = renumber(m)[0]
    assert by_name(r) == {"Small": 4, "Big": 6} and np.allclose(RV.flux_table(r, *RUN)["values"], before)
    # relabelling part of another boundary, and part of a river
    outer = BC.ordered_loops(m)[0][0]
    n, _ = BC.assign_boundary(m, 13, 39, "island")
    assert by_name(n) == {"Small": 4, "Big": 6}
    big = m.boundaries[idx(m)[1]].nodes
    n, _ = BC.assign_boundary(m, int(big[0]), int(big[2]), "mainland")
    assert by_name(n) == {"Small": 4, "Big": 4} and len(outer)
    # cutting the north away
    south = np.array([[-75.01, 37.99], [-74.89, 37.99], [-74.89, 38.052], [-75.01, 38.052], [-75.01, 37.99]])
    assert by_name(extract(m, south).mesh) == {"Small": 4}


@pytest.mark.parametrize("where", ["away", "at the river"])
def test_discharge_after_remeshing_and_merging(where):
    from oceanmeshstudio.meshops import merge, remesh_patch
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(3000, seed=4, defects=False)
    m.node_attrs["depth"] = np.maximum(m.depth, 1.0)
    outer = BC.ordered_loops(m)[0][0]
    m, _ = BC.assign_boundary(m, int(outer[10]), int(outer[18]), "river")
    m = BC.fill_unlabelled(m)[0]
    i = RV.river_boundaries(m)[0]
    m = RV.set_flow(m, {i: RV.make_flow(500.0, None, "Hudson")})
    ends = {tuple(m.xy[k].round(9)) for k in m.boundaries[i].nodes[[0, -1]]}
    lo, hi = m.xy.min(0), m.xy.max(0)
    c = 0.5 * (lo + hi) if where == "away" else m.xy[m.boundaries[i].nodes[4]]
    w = 0.1 * (hi - lo)
    box = np.array([c + w * s for s in ([-1, -1], [1, -1], [1, 1], [-1, 1], [-1, -1])])
    inside = ((m.xy > c - w) & (m.xy < c + w)).all(1)
    assert inside[m.boundaries[i].nodes].any() == (where != "away")
    r = remesh_patch(m, box)
    assert r.changed, r.info
    nest = coastal_mesh(3000, seed=4, defects=False)
    for out in [r.mesh] + ([merge(m, _cut(nest, box)).mesh] if where == "away" else []):
        k = RV.river_boundaries(out)
        assert len(k) == 1 and out.boundaries[k[0]].flow["name"] == "Hudson"
        assert {tuple(out.xy[q].round(9)) for q in out.boundaries[k[0]].nodes[[0, -1]]} == ends          # neither longer nor shorter
        T = RV.flux_table(out, *RUN)
        assert abs((T["values"][0] * RV.node_shares(out, out.boundaries[k[0]])[0]).sum() - 500) < 1e-6


def _cut(m, box):
    from oceanmeshstudio.meshops import extract
    return extract(m, box, keep="inside").mesh


def test_state_set_undo_write_and_project(tmp_path):
    st = State(bay(), tmp_path / "bay.14")
    info = st.rivers_info({"start": RUN[0], "end": RUN[1]})
    assert [r["nodes"] for r in info["rivers"]] in ([4, 6], [6, 4]) and all(r["problems"] for r in info["rivers"])
    req = {"path": str(tmp_path / "fort.15"), "start": RUN[0], "end": RUN[1], "dt": 2}
    r = st.f15_write(req)
    assert not r["ok"] and "no discharge" in r["message"] and not (tmp_path / "fort.15").exists()
    a, b = idx(st.mesh)
    (tmp_path / "q.csv").write_text("date,Hudson,Raritan\n" + "\n".join(f"2026-01-0{d},{100 * d},{'' if d == 2 else 7 * d}" for d in (1, 2, 3)))
    t = st.rivers_read({"path": str(tmp_path / "q.csv")})
    assert t["ok"] and [c["name"] for c in t["columns"]] == ["Hudson", "Raritan"] and t["columns"][1]["missing"] == 1
    v = st.version
    r = st.rivers_assign({"path": str(tmp_path / "q.csv"), "match": {str(a): 1, str(b): 0}, "version": v})
    assert r["ok"] and "1 missing value" in r["message"]
    assert not st.river_set({"index": a, "q": 5, "version": v})["ok"]              # listed before the change
    st.undo_redo("undo")
    assert by_name(st.mesh) == {}
    st.undo_redo("redo")
    assert by_name(st.mesh) == {"Raritan": 4, "Hudson": 6}
    assert not st.river_set({"index": a, "text": "2026-01-01, x", "version": st.version})["ok"]
    r = st.river_set({"index": a, "text": "2026-01-01, 40\n2026-01-05, 80", "version": st.version})
    assert r["ok"] and st.rivers_info({"rows": a})["rivers"][RV.river_boundaries(st.mesh).index(a)]["flow"]["text"].startswith("2026-01-01 00:00, 40")
    w = st.f15_write({**req, "river_step": 3600})
    assert w["ok"] and "fort.20" in w["message"], w
    rows = (tmp_path / "fort.20").read_text().split()
    assert len(rows) == 1 + 26 * 10
    assert not st.f15_write({**req, "path": str(tmp_path / "x" / ".." / "other.15")})["ok"]      # fort.20 is there already
    assert not (tmp_path / "other.15").exists()
    p = st.save_project({"path": str(tmp_path / "p.om2c")})
    assert p["ok"]
    s2 = State(None, None)
    s2.load_project({"path": str(tmp_path / "p.om2c")})
    assert by_name(s2.mesh) == {"Raritan": 4, "Hudson": 6}
    assert s2.f15_write({**req, "river_step": 3600, "overwrite": True})["ok"] and np.allclose(np.array((tmp_path / "fort.20").read_text().split(), float), np.array(rows, float), atol=1e-6)      # depths are saved to 6 decimals
    json.dumps(st.rivers_info({}), allow_nan=False)
    assert "discharge replaced" in st.boundaries({"method": "depth", "depth": 100})["message"]


def test_saved_order_matches_fort14(tmp_path):
    m = with_flows(bay())
    st = State(m, tmp_path / "a.14")
    st.f15_write({"path": str(tmp_path / "fort.15"), "start": RUN[0], "end": RUN[1], "dt": 2})
    first = np.array((tmp_path / "fort.20").read_text().split()[1:11], float)
    st.save(tmp_path / "fort.14", renumber=True)
    back = read_mesh(tmp_path / "fort.14")
    k = 0
    for i in RV.river_boundaries(back):                                               # rebuild the discharge from the files alone
        w = RV.node_shares(back, back.boundaries[i])[0]
        q = float((first[k:k + len(w)] * w).sum())
        k += len(w)
        assert abs(q - {4: 100, 6: 1000}[len(w)]) < 0.01


def test_command_line(tmp_path, capsys):
    from oceanmeshstudio.cli import main
    write_mesh(tmp_path / "a.14", bay())
    main(["rivers", str(tmp_path / "a.14")])
    assert "2 rivers" in capsys.readouterr().out
    out = tmp_path / "fort.20"
    assert main(["rivers", str(tmp_path / "a.14"), str(out), "--flow", "100", "--start", RUN[0], "--end", RUN[1]]) == 2
    assert main(["rivers", str(tmp_path / "a.14"), str(out), "--flow", "100,200", "--start", RUN[0], "--end", RUN[1]]) == 0
    assert len(out.read_text().split()) == 1 + 3 * 10
