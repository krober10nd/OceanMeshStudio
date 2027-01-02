"""The viewer as an app (app.py): one at a time, opened with a file, and ending by itself when no page is left."""
import json
import os
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pytest

from oceanmeshstudio import app, crew
from oceanmeshstudio import recovery as RC
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.io import write_mesh
from oceanmeshstudio.synthetic import coastal_mesh

ROOT = Path(__file__).parents[1]
CODE = "import sys; from oceanmeshstudio import app; sys.exit(app.start(sys.argv[1] if len(sys.argv) > 1 else None, port=18795, show=lambda a: print('SHOW', a, flush=True)))"


@pytest.fixture(autouse=True)
def own_cache(tmp_path, monkeypatch):
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    monkeypatch.setenv("PYTHONPATH", str(ROOT))


def page(**state):
    return {"layers": [], "ui_layers": {}, "state": {"nests": [], **state}}


def get(url):
    with urllib.request.urlopen(url, timeout=30) as f:
        return f.read()


def begin(*args, **env):
    return subprocess.Popen([sys.executable, "-c", CODE, *map(str, args)], env={**os.environ, **env}, stdout=subprocess.PIPE, text=True)


def shown(p):
    return next(x.split()[1] for x in p.stdout if x.startswith("SHOW"))


def test_when_it_ends_by_itself():
    st = State(coastal_mesh(1500, seed=2, defects=False), None)
    w = app.Watch(st, None, after=60, tick=5)
    st.pages = 1
    assert not any(w.step(5) for _ in range(50)) and w.alone == 0                      # a page is open
    st.pages = 0
    assert not w.step(3600) and w.alone == 10                                          # a computer that slept: one step
    st.job = {"running": True}
    assert not w.step(5) and w.alone == 0                                              # a mesh is being made
    st.job = None
    st.autosave({**page(), "mark": "start"})
    work = page(nests=[{"h0": 5}])
    assert [w.step(5) for _ in range(12)] == [False] * 11 + [True]                     # nothing unsaved
    st.autosave({**work, "off": True})                                                 # autosave is off: the work would be lost
    w.alone = 0
    assert not any(w.step(5) for _ in range(30))
    st.autosave({**work, "off": True, "sample": True})                                 # only the sample
    assert any(w.step(5) for _ in range(12))
    st.autosave(work)
    assert st.set_title({"title": "the last edit"})["ok"]
    w.alone = 0
    assert any(w.step(5) for _ in range(12))                                           # and what was done since the last copy is in it
    about = json.loads(next(RC.folder().glob("*/" + RC.ABOUT)).read_text())
    assert about["title"] == "the last edit"


def test_one_at_a_time_and_with_a_file(tmp_path):
    mesh = tmp_path / "a mesh & more.14"
    write_mesh(mesh, coastal_mesh(300, seed=1, defects=False))
    a = begin()
    try:
        url = shown(a)
        assert json.loads(get(url + "api/app")) == {"ok": True, "app": True, "pages": 0} and json.loads(get(url + "api/meta"))["app"] is True
        b = begin(mesh)                                          # a second start: the same viewer, with the file
        q = urllib.parse.urlparse(shown(b))
        assert b.wait(30) == 0 and url.startswith(f"http://{q.netloc}/")
        assert Path(urllib.parse.parse_qs(q.query)["open"][0]) == mesh.resolve()
        r = urllib.request.Request(url + "api/quit", json.dumps(page()).encode(), {"Content-Type": "application/json"})
        assert json.loads(urllib.request.urlopen(r, timeout=30).read())["ok"]
        c = begin()                                              # started while the first is ending: it waits, and is the next one
        try:
            get(url + "ended")
            assert a.wait(30) == 0
            assert shown(c) and c.poll() is None
        finally:
            c.kill(); c.wait(30)
    finally:
        if a.poll() is None:
            a.kill()
    d = begin()                                                  # after one that was killed
    try:
        assert shown(d)
    finally:
        d.kill(); d.wait(30)


def test_ends_after_its_last_page():
    p = begin(OCEANMESHSTUDIO_APP_AFTER="4")
    try:
        url = shown(p)
        here = urllib.request.urlopen(url + "api/here", timeout=30)
        assert here.readline().startswith(b": here")
        time.sleep(12)
        assert p.poll() is None                                  # a page is open
        here.close()
        assert p.wait(60) == 0
        assert not (app.folder() / "running.json").exists() and app.running() is None
    finally:
        if p.poll() is None:
            p.kill()


def test_without_a_console(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "stdout", None)
    monkeypatch.setattr(sys, "stderr", None)
    app._say_to_file()
    print("written down")
    f = sys.stdout
    assert sys.stderr is f
    f.close()
    assert "written down" in (tmp_path / "cache" / "logs" / "app.log").read_text()
    (tmp_path / "python.exe").write_text("")
    monkeypatch.setattr(sys, "executable", str(tmp_path / "pythonw.exe"))
    assert crew._python() == str(tmp_path / "python.exe")        # helpers need input and output
