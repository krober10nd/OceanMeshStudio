"""Quit: nothing is lost without asking, what runs is stopped, and the program ends by itself."""
import json
import os
import subprocess
import sys
import threading
import time
import urllib.request
from pathlib import Path

import pytest

from oceanmeshstudio import recovery as RC
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.synthetic import coastal_mesh

ROOT = Path(__file__).parents[1]


@pytest.fixture(autouse=True)
def own_cache(tmp_path, monkeypatch):
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))


def page(**state):
    return {"layers": [], "ui_layers": {}, "state": {"nests": [], **state}}


def mesh():
    return coastal_mesh(1500, seed=2, defects=False)


def test_says_what_is_not_saved():
    st = State(mesh(), "a.14")
    st.autosave({**page(), "mark": "start"})
    assert st.unsaved(page()) == {"mesh": False, "work": False}
    nest = page(nests=[{"h0": 5}])
    assert st.unsaved(nest) == {"mesh": False, "work": True} and st.unsaved({**nest, "sample": True}) == {"mesh": False, "work": False}
    assert st.set_title({"title": "new"})["ok"]
    r = st.quit(page())
    assert not r["ok"] and r["unsaved"] == {"mesh": True, "work": False} and r["nodes"] == st.mesh.n_nodes and not getattr(st, "quitting", False)
    st.autosave({**page(), "mark": "mesh"})                  # the mesh was saved
    assert st.quit(page())["ok"] and st.quitting


def test_giving_up_removes_the_copy():
    st = State(mesh(), "a.14")
    st.autosave({**page(), "mark": "start"})
    assert st.autosave(page(nests=[{"h0": 5}]))["written"] and len(list(RC.folder().iterdir())) == 1
    assert not st.quit(page(nests=[{"h0": 5}]))["ok"] and len(list(RC.folder().iterdir())) == 1
    assert st.quit({**page(nests=[{"h0": 5}]), "discard": True})["ok"] and not list(RC.folder().iterdir())
    assert st.autosave(page(nests=[{"h0": 6}]))["busy"] and not list(RC.folder().iterdir())          # a late copy is not made


def test_what_runs_is_asked_about_and_stopped():
    from oceanmeshstudio import cancel
    st = State(None, None)
    st.job = {"running": True}

    def work():
        try:
            while True:
                cancel.check()
                time.sleep(0.01)
        except cancel.Cancelled:
            st.job["running"] = False
    t = threading.Thread(target=work, daemon=True)
    t.start()
    try:
        r = st.quit(page())
        assert not r["ok"] and "being made" in r["running"] and t.is_alive()
        assert st.quit({**page(), "discard": True})["ok"]
        t.join(5)
        assert not t.is_alive()
    finally:
        cancel.clear()


def test_the_program_ends_by_itself(tmp_path):
    """The real program: it ends with no error, by the page's last page or without it, and leaves nothing to restore."""
    for last in (True, False):
        p = subprocess.Popen([sys.executable, "-m", "oceanmeshstudio", "gui", "--no-browser", "--port", "18765"], cwd=ROOT, env={**os.environ, "PYTHONUNBUFFERED": "1"}, stdout=subprocess.PIPE, text=True)
        try:
            url = next(x for x in p.stdout if x.startswith("Viewer at")).split()[2]
            with urllib.request.urlopen(url + "ended", timeout=30) as f:          # asked for without Quit: only a page
                assert b"has ended" in f.read()
            time.sleep(0.5)
            assert p.poll() is None
            r = urllib.request.Request(url + "api/quit", json.dumps(page()).encode(), {"Content-Type": "application/json"})
            with urllib.request.urlopen(r, timeout=60) as f:
                assert json.loads(f.read())["ok"]
            if last:
                with urllib.request.urlopen(url + "ended", timeout=30) as f:
                    assert b"has ended" in f.read()
            assert p.wait(30) == 0 and "Ended from the page." in p.stdout.read()
        finally:
            if p.poll() is None:
                p.kill()
    assert RC.ended() == []
