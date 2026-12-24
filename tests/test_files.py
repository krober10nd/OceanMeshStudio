"""Recent files, and files dropped on the page: found where they are, copied only when they are not, and nothing else taken."""
import http.client
import io
import json
import os
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from oceanmeshstudio import write_mesh
from oceanmeshstudio.gui import files as F
from oceanmeshstudio.gui.server import State, make_handler
from oceanmeshstudio.synthetic import coastal_mesh


@pytest.fixture(autouse=True)
def own_cache(tmp_path, monkeypatch):
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    monkeypatch.chdir(tmp_path)


def told(p, **k):
    """What a browser says about a file."""
    st = Path(p).stat()
    return {"name": Path(p).name, "size": st.st_size, "modified": int(st.st_mtime * 1000), **k}


def make(p, text="x"):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)
    return p


def test_recent_files(tmp_path):
    st = State(None, None)
    for k in range(10):
        write_mesh(tmp_path / f"m{k}.14", coastal_mesh(800, seed=1, defects=False))
        st.open_mesh(str(tmp_path / f"m{k}.14"))
    st.open_mesh(str(tmp_path / "m5.14"))
    names = lambda: [Path(r["path"]).name for r in F.recent()]
    assert names() == ["m5.14", "m9.14", "m8.14", "m7.14", "m6.14", "m4.14", "m3.14", "m2.14"]
    (tmp_path / "m9.14").unlink()
    assert "m9.14" not in names()
    st.save_project({"path": str(tmp_path / "p.om2c"), "state": {}, "ui_layers": {}})
    assert F.recent()[0]["kind"] == "project" and names()[0] == "p.om2c"
    F.remember(tmp_path / "data.tif")                                    # neither a project nor a mesh
    F._recent_file().write_text("not json")
    assert F.recent() == []
    F.remember(tmp_path / "m5.14")
    assert names() == ["m5.14"]


def test_found_where_they_are(tmp_path):
    a, b = make(tmp_path / "work" / "coast.geojson", "{}"), make(tmp_path / "deep" / "er" / "dem.tif", "abc")
    make(tmp_path / "other" / "coast.geojson", "{ }")                      # the same name, another size
    st = State(None, None)
    r = st.dropped({"files": [told(a), told(b)], "folders": [str(tmp_path / "work"), None]})
    assert r["ok"] and [o["path"] for o in r["open"]] == [str(a), str(b)] and not r["copy"] and not r["problems"]
    assert not (Path.home() / F.FOLDER).exists()
    r = st.dropped({"files": [told(a, modified=1000)], "folders": []})        # another date: not that file
    assert r["copy"] == [{"name": "coast.geojson", "to": "coast.geojson"}] and r["open"][0]["path"] == str(Path.home() / F.FOLDER / "coast.geojson")


def test_shapefiles_and_other_kinds(tmp_path):
    st = State(None, None)
    f = lambda n: {"name": n, "size": 5, "modified": 1}
    r = st.dropped({"files": [f("coast.shp"), f("coast.prj")]})
    assert not r["open"] and "coast.shx, coast.dbf" in r["problems"][0]
    r = st.dropped({"files": [f(n) for n in ("coast.shp", "coast.shx", "coast.DBF", "coast.prj")]})
    assert len(r["open"]) == 1 and len(r["copy"]) == 4 and not r["problems"]
    make(Path.home() / F.FOLDER / "coast.dbf")                              # one of the names is taken: all of them move on
    r = st.dropped({"files": [f(n) for n in ("coast.shp", "coast.shx", "coast.dbf", "coast.prj")]})
    assert [c["to"] for c in r["copy"]] == ["coast_2.shp", "coast_2.shx", "coast_2.dbf", "coast_2.prj"] and r["open"][0]["path"].endswith("coast_2.shp")
    r = st.dropped({"files": [f("a.docx"), f("b.tif")]})
    assert len(r["open"]) == 1 and "a.docx" in r["problems"][0]
    assert "one mesh" in st.dropped({"files": [f("a.14"), f("b.14")]})["message"]
    assert "go with others" in st.dropped({"files": [f("a.prj")]})["problems"][0]
    r = st.dropped({"files": [f("d.tif"), f("m.14")]})
    assert [o["kind"] for o in r["open"]] == ["mesh", "data"]


def test_a_shapefile_that_is_found_needs_no_parts(tmp_path):
    p = make(tmp_path / "w" / "coast.shp")
    r = State(None, None).dropped({"files": [told(p)], "folders": [str(p.parent)]})
    assert r["open"] == [{"path": str(p), "kind": "data"}] and not r["problems"]


def test_take():
    p = State.take("a b.tif", io.BytesIO(b"12345"), 5)
    assert p.read_bytes() == b"12345" and p.parent == Path.home() / F.FOLDER
    for name, data, size, word in (("a b.tif", b"1", 1, "there already"), ("x.exe", b"1", 1, "not a file the viewer takes"), (".tif", b"1", 1, "not a file"), ("c.tif", b"123", 9, "arrive whole"),
                                   ("d.tif", b"", 10 ** 18, "not enough room")):
        with pytest.raises(ValueError, match=word):
            State.take(name, io.BytesIO(data), size)
    assert State.take("../../up.tif", io.BytesIO(b"1"), 1).parent == p.parent          # only ever in the folder
    assert sorted(q.name for q in p.parent.iterdir()) == ["a b.tif", "up.tif"]


def test_only_from_the_page():
    h = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(State(None, None)))
    threading.Thread(target=h.serve_forever, daemon=True).start()
    try:
        def send(head):
            c = http.client.HTTPConnection("127.0.0.1", h.server_address[1], timeout=20)
            c.request("POST", "/api/drop?name=z.tif", b"abc", head)
            r = c.getresponse()
            return r.status, json.loads(r.read())
        assert send({})[0] == 403 and not (Path.home() / F.FOLDER).exists()
        s, r = send({"X-OceanMeshStudio": "drop"})
        assert s == 200 and r["ok"] and Path(r["path"]).read_bytes() == b"abc"
        assert not send({"X-OceanMeshStudio": "drop"})[1]["ok"]
    finally:
        h.shutdown()
        h.server_close()


def test_looking_takes_a_moment_only(tmp_path):
    for k in range(30):
        make(tmp_path / f"d{k}" / "x.txt")
    import time
    t0 = time.time()
    assert F.look_for([{"name": "none.tif", "size": 1, "modified": 1}], [], seconds=0.2) == {"none.tif": None}
    assert time.time() - t0 < 3 and os.getcwd() == str(tmp_path)
