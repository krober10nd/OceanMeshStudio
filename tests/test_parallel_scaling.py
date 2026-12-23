"""The scaling test of docs/tools: its shorelines, its order of runs, its summary, and all of it on a very small mesh."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

TOOL = Path(__file__).resolve().parents[1] / "docs" / "tools" / "parallel_scaling.py"


@pytest.fixture()
def ps(monkeypatch):
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):      # (the script sets them: undone afterwards)
        monkeypatch.setenv(k, "1")
    spec = importlib.util.spec_from_file_location("parallel_scaling", TOOL)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_shorelines_are_whole(ps):
    L = ps.shorelines()
    assert set(L) == {"world", "coast", "new_york"}
    for k in L.values():
        assert all(np.allclose(p[0], p[-1]) and len(p) > 3 for p in k.parts)
    w = np.vstack(L["world"].parts)
    assert w[:, 1].min() < -85 and w[:, 1].max() > 83 and abs(w[:, 0]).max() <= 180.001       # with Antarctica


def test_counts_and_order(ps):
    assert ps.counts({"cores": 10, "fast_cores": 4, "slow_cores": 6}) == [1, 2, 4, 6, 8, 10]
    assert ps.counts({"cores": 1}) == [1]
    assert ps.counts({"cores": 24}) == [1, 2, 4, 8, 16, 24]
    assert ps.plan([1, 2, 4]) == [(4, 1), (2, 1), (1, 1), (1, 2), (2, 2), (4, 2)]


def results(ps, **kw):
    pc = {"chip": "Test", "cores": 4, "memory_gb": 8, "system": "X", "python": "3", "numpy": "2", "code": "0"}
    r = lambda c, s, t: {"cores": c, "turn": t, "seconds": s, "steps": dict(zip(ps.STEPS, (0.1 * s, 0.1 * s, 0.4 * s, 0.1 * s, 0.3 * s))), "nodes": 1000, "elements": 1900,
                         "quality": 0.98, "mesh": "aa", "memory_gb": [1.0, 0.5], "limit": 1.5 if c > 1 else 1.0, "probe": [1.1, 1.0, 30],
                         "work": [(k, "iterations", 0.0, 0.2 * s) for k in range(c)] if c > 1 else []}
    return {"case": "full", "computer": pc, "cold": 1.0, "runs": [r(2, 60.0, 1), r(1, 100.0, 1), r(1, 110.0, 2), r(2, 65.0, 2)], **kw}


def test_summary(ps):
    R = results(ps)
    one, two = ps.table(R)
    assert one["speed"] == 1 and one["limit"] == 1 and one["seconds"] == 105
    assert two["speed"] == pytest.approx(105 / 62.5) and two["limit"] == 1.5
    assert two["busy"]["iterations"] == pytest.approx(0.5) and two["busy"]["connectivity"] == 0
    assert "the same in all runs" in ps.summary(R)
    R["runs"][0]["mesh"] = "bb"
    assert "NOT THE SAME" in ps.summary(R)
    assert ps.summary({**R, "runs": []}) == "no runs yet"
    ps.summary({**R, "runs": R["runs"][:1]})                                 # without a run on 1 core


def test_all_of_it_on_a_small_mesh(ps, tmp_path, monkeypatch, capsys):
    monkeypatch.setitem(ps.CASES, "full", {"world": 60_000.0, "coast": 8000.0, "new_york": 700.0, "harbor": 300.0, "iterations": 10, "rounds": 6})
    monkeypatch.setattr(ps, "REST", (0.1, 0.5))
    monkeypatch.setattr(ps, "WINDOW", 0.5)
    f = tmp_path / "r.json"
    ps.main(["--cores", "1,2", "--anyway", "--out", str(f)])
    R = json.loads(f.read_text())
    assert [(r["cores"], r["turn"]) for r in R["runs"]] == [(2, 1), (1, 1), (1, 2), (2, 2)]
    assert len({r["mesh"] for r in R["runs"]}) == 1 and R["runs"][0]["nodes"] > 5000
    assert all(r["limit"] > 0 and r["probe"][0] > 0 for r in R["runs"])
    assert "the same in all runs" in capsys.readouterr().out
    kept, R["runs"] = R["runs"], R["runs"][:3]                               # stopped after three runs: only the last is made again
    f.write_text(json.dumps(R))
    ps.main(["--cores", "1,2", "--anyway", "--out", str(f)])
    out = capsys.readouterr().out
    assert "1 runs with" in out and len(json.loads(f.read_text())["runs"]) == len(kept)
    R["computer"]["chip"] = "another"
    f.write_text(json.dumps(R))
    with pytest.raises(SystemExit, match="another computer"):
        ps.main(["--cores", "1,2", "--anyway", "--out", str(f)])
