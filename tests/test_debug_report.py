"""Debug log and debug report (change add-debug-report).

Author: Keith Roberts.
"""
import json
import threading
import urllib.request
import zipfile
from http.server import ThreadingHTTPServer

import pytest

from oceanmeshstudio import debuglog


@pytest.fixture(autouse=True)
def _fresh(tmp_path, monkeypatch):
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    monkeypatch.setattr(debuglog, "_file", None)
    monkeypatch.setattr(debuglog, "_file_path", None)
    debuglog.clear()
    yield
    debuglog.clear()


def test_summarise_keeps_settings_short():
    s = debuglog.summarise({"h0": 30, "name": "x" * 400, "pts": [[0, 0]] * 50, "few": [1, 2, 3], "d": {"a": {"b": {"c": {"e": 1}}}}})
    assert s["h0"] == 30 and s["few"] == [1, 2, 3] and s["pts"] == "[50 items]"
    assert s["name"].endswith("(400 characters)") and len(s["name"]) < 340
    assert s["d"]["a"]["b"]["c"] == "{1 keys}"


def test_events_go_to_the_session_log_and_errors_keep_their_traceback():
    debuglog.record("action", path="/api/x", params={"h0": 30}, seconds=0.1, result="ok")
    try:
        raise ValueError("bad value")
    except ValueError as exc:
        debuglog.error("POST /api/x", exc)
    ev = debuglog.events()
    assert [e["kind"] for e in ev] == ["action", "error"]
    assert ev[1]["message"] == "ValueError: bad value" and "raise ValueError" in ev[1]["traceback"]
    log = debuglog.session_log()
    lines = [json.loads(x) for x in log.read_text().splitlines()]
    assert [x["kind"] for x in lines] == ["action", "error"]


def test_report_holds_the_story_the_system_and_the_state(tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    st = State(coastal_mesh(400, seed=1, defects=False), None)
    debuglog.record("action", path="/api/build/domain", params={"nests": [1]}, seconds=2.0, result="failed", message="no shoreline")
    try:
        {}["missing"]
    except KeyError as exc:
        debuglog.error("POST /api/build/edgefx", exc)
    p = debuglog.report(tmp_path / "r", st, note="built the sizes for nest 2", client={"events": [{"kind": "page error"}]})
    assert p.suffix == ".zip"
    with zipfile.ZipFile(p) as z:
        names = set(z.namelist())
        txt = z.read("report.txt").decode()
    assert {"report.txt", "events.jsonl", "page.json", "session.log"} <= names
    assert "built the sizes for nest 2" in txt and "numpy:" in txt and "Errors this session: 1" in txt
    assert "KeyError" in txt and "/api/build/domain" in txt and '"nodes":' in txt


def test_report_from_logs_when_the_viewer_is_not_running(tmp_path):
    try:
        raise RuntimeError("did not start")
    except RuntimeError as exc:
        debuglog.error("command line: gui mesh.14", exc)
    p = debuglog.report_from_logs(tmp_path / "out.zip", note="opening the viewer")
    with zipfile.ZipFile(p) as z:
        txt = z.read("report.txt").decode()
        assert any(n.startswith("session-") for n in z.namelist())
    assert "RuntimeError: did not start" in txt and "opening the viewer" in txt


def test_cli_report(tmp_path, capsys):
    from oceanmeshstudio.cli import main
    debuglog.record("note", message="x")
    assert main(["report", "--out", str(tmp_path / "c.zip")]) == 0
    assert "Debug report written to" in capsys.readouterr().out and (tmp_path / "c.zip").exists()


def test_server_records_actions_errors_and_page_events(tmp_path):
    from oceanmeshstudio.gui.server import State, make_handler
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(State(None, None)))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{httpd.server_address[1]}"

    def post(path, body):
        req = urllib.request.Request(url + path, json.dumps(body).encode(), {"Content-Type": "application/json"})
        try:
            return json.loads(urllib.request.urlopen(req).read())
        except urllib.error.HTTPError as e:
            return json.loads(e.read())
    try:
        r = post("/api/layer/fastcopy", {"id": "not a number"})            # raises inside: a 500 with error
        assert r["error"] and not r["ok"]
        post("/api/debug/client", {"events": [{"kind": "console error", "message": "draw failed"}]})
        rep = post("/api/debug/report", {"path": str(tmp_path / "rep.zip"), "note": "testing"})
    finally:
        httpd.shutdown(); httpd.server_close()
    errs = debuglog.events("error")
    assert errs and errs[-1]["where"] == "POST /api/layer/fastcopy" and "ValueError" in errs[-1]["message"]
    assert errs[-1]["params"] == {"id": "not a number"}
    acts = [e for e in debuglog.events("action") if e["path"] == "/api/layer/fastcopy"]
    assert acts and acts[-1]["result"] == "failed"
    assert debuglog.events("page")[-1]["message"] == "draw failed"
    assert rep["ok"] and rep["errors"] >= 2 and rep["path"].endswith("rep.zip")
