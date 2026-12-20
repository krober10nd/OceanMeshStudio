"""Tests for the 1.5 workflows and viewer polish change (openspec/changes/add-workflows-and-viewer-polish)."""
import json

import numpy as np
import pytest

from oceanmeshstudio.synthetic import coastal_mesh


@pytest.fixture(scope="module")
def small():
    return coastal_mesh(3000, seed=5, defects=False)


# ----------------------------------------------------------------------------- A: version and commit, icons
def test_build_info_sources(tmp_path, monkeypatch):
    import oceanmeshstudio as O
    monkeypatch.setattr(O, "_BUILD", None)
    b = O.build_info()
    assert b["version"] == O.__version__ == "1.5.0"
    assert b["commit"] == "unknown" or len(b["commit"]) >= 7
    assert O.version_text().startswith("1.5.0 \u00b7 ")
    # a stamped _commit.txt (as git archive writes it) wins over git
    from pathlib import Path
    stamp = Path(O.__file__).with_name("_commit.txt")
    old = stamp.read_text()
    try:
        stamp.write_text("abc1234\n")
        monkeypatch.setattr(O, "_BUILD", None)
        assert O.build_info()["commit"] == "abc1234"
        assert O.version_text() == "1.5.0 \u00b7 abc1234"
    finally:
        stamp.write_text(old)
        monkeypatch.setattr(O, "_BUILD", None)
    assert old.startswith("$Format:")            # the checked-in file is the git archive template


def test_meta_and_project_carry_the_build(small, tmp_path):
    from oceanmeshstudio.gui.server import State
    st = State(small, None)
    b = st.meta()["build"]
    assert b["version"] == "1.5.0" and "text" in b
    r = st.save_project({"path": str(tmp_path / "p.om2c"), "state": {}})
    doc = json.loads((tmp_path / "p.om2c").read_text())
    assert doc["software"] == "OceanMeshStudio 1.5.0" and doc["commit"] == b["commit"]


def test_icon_files_exist():
    from oceanmeshstudio.gui.server import HERE, ICON_FILES
    for name in ICON_FILES:
        data = (HERE / "icons" / name).read_bytes()
        assert len(data) > 1000
    assert (HERE / "icons" / "favicon.ico").read_bytes()[:4] == b"\x00\x00\x01\x00"
    html = (HERE / "index.html").read_text()
    assert 'href="/favicon.ico"' in html and 'href="/apple-touch-icon.png"' in html


def test_version_flag(capsys):
    from oceanmeshstudio.cli import main
    with pytest.raises(SystemExit):
        main(["--version"])
    assert capsys.readouterr().out.startswith("OceanMeshStudio 1.5.0 \u00b7 ")
