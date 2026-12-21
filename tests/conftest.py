"""Tests never write to the user's home folder: the cache, the session log and generated meshes go to a temporary one."""
import os
import tempfile
from pathlib import Path

import pytest

_HOME = Path(tempfile.mkdtemp(prefix="oms_tests_"))
os.environ.setdefault("OCEANMESHSTUDIO_CACHE", str(_HOME / "cache"))


@pytest.fixture(autouse=True)
def _home(tmp_path_factory, monkeypatch):
    home = tmp_path_factory.mktemp("home")
    monkeypatch.setattr(Path, "home", lambda: home)
    from oceanmeshstudio import cancel
    cancel.clear()
    yield
    cancel.clear()
