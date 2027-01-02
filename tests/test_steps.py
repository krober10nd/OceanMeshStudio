"""The steps shown in the progress box: in order, with their times, a share that never goes back, and what is left."""
import time

from oceanmeshstudio import progress as P
from oceanmeshstudio.gui.steps import Plan


def states(p):
    return [s["state"] for s in p.view()["steps"]]


def test_a_plan_from_start_to_end(monkeypatch):
    now = [100.0]
    monkeypatch.setattr(time, "time", lambda: now[0])
    p = Plan([("a", "A", 4), ("b", "B", 2), ("c", "C", 2), ("d", "D", 2)])
    assert states(p) == ["next"] * 4 and p.view()["left"] is None and p.view()["share"] == 0
    p.begin("a")
    now[0] += 2
    p.part(0.5)
    v = p.view()
    assert states(p) == ["now", "next", "next", "next"] and abs(v["share"] - 0.2) < 1e-9 and abs(v["left"] - 8) < 1e-9 and v["steps"][0]["seconds"] == 2
    now[0] += 6                                              # twice as slow as expected: what is left of it goes by what it took
    p.part(0.8)
    assert abs(p.view()["left"] - (2 + 6)) < 1e-9
    p.begin("b")
    share = p.view()["share"]
    assert states(p)[0] == "done" and p.view()["steps"][0]["seconds"] == 8 and abs(share - 0.4) < 1e-9
    now[0] += 50                                             # no share known, and far over its time: it does not run away, and does not end
    assert share < p.view()["share"] < 0.6
    p.longer(100)
    assert p.view()["share"] >= share and p.view()["steps"][1]["weight"] == 100
    p.begin("d")                                             # c was left out
    assert states(p) == ["done", "done", "skipped", "now"]
    p.begin("nothing of the kind")
    p.end()
    v = p.view()
    assert states(p) == ["done", "done", "skipped", "done"] and v["share"] == 1 and v["left"] is None


def test_the_share_never_goes_back():
    p = Plan([("a", "A", 1), ("b", "B", 1)])
    p.begin("a")
    p.part(0.9)
    was = p.view()["share"]
    p.part(0.1)
    p.longer(50)
    assert p.view()["share"] >= was


def test_stages_an_action_has_been_through():
    t = P.start("x")
    P.stage("Reading the grid", 10)
    P.stage("Reading the grid", 20)                           # the same again is no new one
    P.note("Reading the grid: half")
    P.stage("Sizes")
    s = P.snapshot()
    assert [q["name"] for q in s["past"]] == ["Reading the grid"] and s["stage"] == "Sizes" and s["past"][0]["seconds"] >= 0
    for k in range(40):
        P.stage(f"part {k}")
    assert len(P.snapshot()["past"]) == P.PAST
    P.finish(t)
    assert P.snapshot()["past"] == []
