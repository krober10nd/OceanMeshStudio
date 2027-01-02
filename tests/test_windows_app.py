"""How the Windows app is made (packaging/windows), as far as it can be checked on any system; the app itself is tried by release.yml."""
import importlib.util
import json
import re
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest

import oceanmeshstudio

ROOT = Path(__file__).resolve().parents[1]
WIN = ROOT / "packaging" / "windows"
_spec = importlib.util.spec_from_file_location("windows_build", WIN / "build.py")
B = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(B)


def test_description_of_the_package():
    who = json.loads((WIN / "identity.json").read_text(encoding="utf-8"))
    r = ET.fromstring(B.manifest(oceanmeshstudio.__version__, {**who, "shown": 'A & "B"'}))
    me = r.find("{*}Identity").attrib
    assert me["Version"] == oceanmeshstudio.__version__ + ".0" and me["Name"] == who["name"] and me["Publisher"] == who["publisher"]
    assert r.find("{*}Properties/{*}PublisherDisplayName").text == 'A & "B"'
    kinds = {e.text for e in r.iter("{*}FileType")} | {e.text for e in r.iter() if e.tag.endswith("}FileType")}
    assert kinds == {".14", ".grd", ".gr3", ".2dm", ".om2c"}
    assert "OceanMeshStudio.exe" in (WIN / "build.py").read_text(encoding="utf-8") and r.find("{*}Applications/{*}Application").attrib["Executable"] == "OceanMeshStudio.exe"
    for bad in ("2.0.0rc1", "2.0", "2.0.0.1"):
        with pytest.raises(SystemExit, match="such as 2.0.0"):
            B.four(bad)
    assert who["store"] or "trial" in who["publisher"]                   # an app for the Store has the Store's own names
    assert re.fullmatch(r"[0-9a-f]{64}", B.PYTHON_SHA256)


def test_icons(tmp_path):
    Image = pytest.importorskip("PIL.Image")
    B.icons(tmp_path / "images")
    text = B.manifest("2.0.0", {"name": "a", "publisher": "CN=a", "shown": "a"})
    for name in set(re.findall(r"images\\(\w+\.png)", text)):
        assert (tmp_path / "images" / name).exists(), name
    for p in (tmp_path / "images").glob("*targetsize-*.png"):
        k = int(re.search(r"targetsize-(\d+)", p.name)[1])
        assert Image.open(p).size == (k, k)


def test_starting_it_runs_the_app_mode():
    c = (WIN / "launcher.c").read_text(encoding="utf-8")
    assert "-I -m oceanmeshstudio app %ls" in c and "pythonw.exe" in c
