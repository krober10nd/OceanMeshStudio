"""Work on several cores: the same answers bit for bit whatever their number, how many are used, and errors and stops
(change use-several-cores)."""
import json
import threading
import time

import numpy as np
import pytest
from scipy.spatial import Delaunay

from oceanmeshstudio import cancel
from oceanmeshstudio import delaunay as DL
from oceanmeshstudio import geodata as G
from oceanmeshstudio import parallel as par
from oceanmeshstudio import speed
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.domain import Domain, Nest
from oceanmeshstudio.edgefx import SizeOptions, build_size
from oceanmeshstudio.meshgen import generate


@pytest.fixture(autouse=True)
def as_before(tmp_path, monkeypatch):
    monkeypatch.setattr(par, "_file", lambda: tmp_path / "cores.json")
    monkeypatch.delenv("OCEANMESHSTUDIO_CORES", raising=False)
    was = par._cores
    yield
    par._cores = was


def canon(t):
    return np.unique(np.sort(t, axis=1), axis=0)


def coast():
    t = np.linspace(0, 2 * np.pi, 6000, endpoint=False)
    k = np.arange(2, 150)
    r = 1.0 + ((0.2 / k)[:, None] * np.cos(k[:, None] * t + np.random.default_rng(1).uniform(0, 6.28, len(k))[:, None])).sum(0)
    return G.LineLayer("land", "", CRS.geographic(), [np.c_[-70 + r * np.cos(t), 38 + 0.8 * r * np.sin(t)]], [True])


def test_how_many(monkeypatch):
    par._cores = None
    assert par.cores() == par.available()
    assert par.set_cores(3, keep=True) == 3 and par.kept() == 3
    par._cores = None
    assert par.cores() == 3                                    # a later session
    par._cores = None
    monkeypatch.setenv("OCEANMESHSTUDIO_CORES", "5")
    assert par.cores() == 5
    assert par.set_cores(0, keep=True) == par.available() and par.kept() is None
    with par.using(2):
        assert par.cores() == 2
    assert par.cores() == par.available()
    for bad in (-1, "many", 0.2):
        with pytest.raises(ValueError):
            par.set_cores(bad)
    par._file().write_text("not json")
    assert par.kept() is None


def test_pieces_join_in_order_and_do_not_depend_on_the_cores():
    x = np.random.default_rng(0).normal(size=300_000)
    for c in (1, 2, 3, 7):
        with par.using(c):
            a, b = par.rows(lambda s: (np.sin(x[s]), np.c_[x[s], x[s] ** 2]), len(x))
            i = par.pick(lambda s: s.start + np.flatnonzero(x[s] > 1), len(x))
            seen = par.over(lambda k: (time.sleep(0.001 * (5 - k)), k)[1], range(5))
        assert np.array_equal(a, np.sin(x)) and np.array_equal(b, np.c_[x, x ** 2]) and np.array_equal(i, np.flatnonzero(x > 1)) and seen == [0, 1, 2, 3, 4]


def test_work_inside_work_shares_the_cores_and_ends():
    with par.using(4):
        got = par.over(lambda k: (par.cores(), par.rows(lambda s: np.arange(s.start, s.stop) + k, 100_000).sum()), range(2))
        assert [g[0] for g in got] == [2, 2] and got[1][1] - got[0][1] == 100_000
        assert par.cores() == 4


def test_an_error_or_a_stop_comes_through():
    def wrong(k):
        if k == 3:
            raise KeyError("three")
        return k
    with par.using(3):
        with pytest.raises(KeyError):
            par.over(wrong, range(50))
        threading.Timer(0.1, cancel.request).start()
        try:
            with pytest.raises(cancel.Cancelled):
                par.over(lambda k: time.sleep(0.02), range(500))
        finally:
            cancel.clear()


@pytest.mark.parametrize("kind", ["even", "clustered", "straight sides"])
def test_triangulation_in_tiles_is_the_whole_one(kind, monkeypatch):
    monkeypatch.setattr(DL, "TILE", 3000)
    rng = np.random.default_rng(4)
    p = rng.random((30_000, 2)) * [2.0, 1.0]
    if kind == "clustered":
        p = np.vstack([p[:15_000], 0.7 + 0.02 * rng.normal(size=(15_000, 2))])
    if kind == "straight sides":                               # many points on slanted straight sides: flat triangles there are rounding only
        a = np.array([[1e6, 2.7e6], [3.2e6, 2.3e6], [2.9e6, 5.1e6], [0.8e6, 4.9e6]])
        s = np.sort(rng.random(800))[:, None]
        rim = np.vstack([a[i] + s * (a[(i + 1) % 4] - a[i]) for i in range(4)])
        u, v = rng.uniform(0.002, 0.998, (2, 30_000, 1))
        p = np.vstack([rim, (1 - v) * (a[0] + u * (a[1] - a[0])) + v * (a[3] + u * (a[2] - a[3]))])
    tiles = DL._in_tiles(p, 3)
    assert tiles is not None                                   # (the parts fit: not done over as a whole)
    whole = Delaunay(p, qhull_options=DL._QHULL).simplices.astype(np.int64)
    if kind == "straight sides":                               # but for the flat ones on the outline, which are chance
        (tiles, a), (whole, b) = (DL._peel(p, DL._turned(p, t)) for t in (tiles, whole))
        assert len(a) and len(b)
    assert np.array_equal(canon(tiles), canon(whole)) and (DL._orient(p, tiles) > 0).all()
    got = [DL.triangulate(p) for c in (1, 3) for _ in [par.set_cores(c)]]
    assert np.array_equal(*got)


def test_the_mesh_is_the_same_on_any_number_of_cores(monkeypatch):
    monkeypatch.setattr(DL, "TILE", 3000)
    box = np.array([[-74, 34.5], [-66, 34.5], [-66, 41.5], [-74, 41.5]])
    inner = np.array([[-71.5, 37], [-69.8, 37], [-69.8, 38.4], [-71.5, 38.4]])
    L, got = coast(), []
    for c in (1, 2, 5):
        with par.using(c):
            D = Domain([Nest("a", outline=[box], shorelines=[L], h0=3000.0, size=SizeOptions(dis=0.1, max_el=15e3, g=0.15)),
                        Nest("b", outline=[inner], shorelines=[L], h0=1000.0, size=SizeOptions(dis=0.1, fs=3, max_el=6e3, g=0.15))])
            S = build_size(D)
            m = generate(D, S, itmax=15, init="lattice")
        got.append([d.sdf for d in D.data] + [n.H for n in S.nests] + [m.xy, m.tri])
    assert len(got[0][-2]) > 6_000
    for other in got[1:]:
        assert all(np.array_equal(a, b) for a, b in zip(got[0], other))


def test_compare_and_time_estimates_go_by_cores(tmp_path, monkeypatch):
    r = speed.compare([1, 2], nodes=6000, iterations=5)
    assert [x["cores"] for x in r] == [1, 2] and all(x["same"] and x["seconds"] > 0 for x in r)
    monkeypatch.setattr(speed, "_file", lambda: tmp_path / "speed.json")
    par.set_cores(2)
    speed.record(50_000, 20, 10.0, 1.0)
    assert speed.rates(50_000)[1] and json.loads((tmp_path / "speed.json").read_text())[0]["cores"] == 2
    par.set_cores(1)
    assert not speed.rates(50_000)[1]                          # nothing known yet about one core


def computer(monkeypatch, cores, memory):
    monkeypatch.setattr(par, "available", lambda: cores)
    monkeypatch.setattr(par, "memory", lambda: memory)


def test_the_larger_comparison_suits_the_computer(monkeypatch):
    for cores, memory, expect in ((2, 64e9, None), (3, 64e9, None), (8, None, None), (4, 2e9, None), (4, 16e9, 400_000), (8, 8e9, 800_000), (16, 64e9, 1_500_000), (64, 256e9, 1_500_000), (32, 8e9, 950_000)):
        computer(monkeypatch, cores, memory)
        b = speed.larger()
        assert (b and b["expect"]) == expect, (cores, memory, b)
        if b:
            assert b["cores"] == cores and b["expect"] * 2.5e3 <= 0.6 * memory and 30 < b["seconds"] < 900
    computer(monkeypatch, 4, 16e9)
    runs = [{"cores": c, "seconds": s, "nodes": 100_000} for c, s in ((1, 10.0), (2, 8.0), (4, 6.0))]
    assert speed.larger(runs)["seconds"] == pytest.approx(4 * (24 + 6)) and speed.larger(runs[:2])["seconds"] == speed.larger()["seconds"]


def test_the_viewer_sets_the_cores(monkeypatch):
    from oceanmeshstudio.gui.server import State
    was = speed.compare
    monkeypatch.setattr(speed, "compare", lambda **kw: was([1, 2], nodes=5000, iterations=3, **kw))
    s = State(None, None)
    r = s.cores({"compare": True})                             # before anything was generated
    assert r["ok"] and [q["same"] for q in r["runs"]] == [True, True]
    s.job = {"running": True}
    assert not s.cores({"compare": True})["ok"]
    s.job = None
    r = s.cores({"cores": 1})
    assert r["ok"] and r["cores"] == 1 == par.cores() == par.kept() and not r["all"] and r["available"] == par.available()
    assert s.cores({})["cores"] == 1 and s.build_time({"name": "x"})["ok"]
    assert not s.cores({"cores": -2})["ok"] and par.cores() == 1
    r = s.cores({"cores": 0})
    assert r["all"] and r["cores"] == par.available()


def test_larger_in_the_viewer_and_the_command_line(monkeypatch, capsys):
    from oceanmeshstudio import cli
    from oceanmeshstudio.gui.server import State
    asked = []

    def compare(nodes=None, progress=None):
        asked.append(nodes)
        return [{"cores": 1, "seconds": 20.0, "nodes": 100_000, "same": True}, {"cores": 2, "seconds": 15.0, "nodes": 100_000, "same": True},
                {"cores": 4, "seconds": 10.0, "nodes": 100_000, "same": True}]
    monkeypatch.setattr(speed, "compare", compare)
    computer(monkeypatch, 2, 64e9)
    s = State(None, None)
    assert s.cores({})["larger"] is None and "4 cores" in s.cores({"compare": True, "larger": True})["message"] and not asked
    assert cli.main(["cores"]) == 0 and "larger" not in capsys.readouterr().out
    assert cli.main(["cores", "--larger"]) == 0 and "This is the standard one" in capsys.readouterr().out and asked == [None, None]
    computer(monkeypatch, 4, 16e9)
    asked.clear()
    assert cli.main(["cores"]) == 0                            # the standard one, and a hint
    out = capsys.readouterr().out
    assert asked == [None] and "cores --larger" in out and "about 400,000 nodes, about 4 minutes" in out
    assert cli.main(["cores", "--larger"]) == 0 and asked[-1] == speed.larger()["nodes"] > 1e6
    out = capsys.readouterr().out
    assert "400,000 nodes, for 4 cores and 16 GB of memory" in out and "can do a larger" not in out
    r = s.cores({"compare": True})
    assert asked[-1] is None and r["larger"]["seconds"] == pytest.approx(4 * 55)
    assert s.cores({"compare": True, "larger": True})["ok"] and asked[-1] == speed.larger()["nodes"]


def test_command_line(capsys, monkeypatch):
    from oceanmeshstudio import cli
    monkeypatch.setattr(speed, "compare", lambda: [{"cores": 1, "seconds": 2.0, "same": True}, {"cores": 2, "seconds": 1.0, "same": True}])
    assert cli.main(["--cores", "2", "cores"]) == 0
    out = capsys.readouterr().out
    assert par.cores() == 2 and "2 of" in out and "2.00" in out
