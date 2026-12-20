"""Viewer checks in headless Chrome (Playwright): one script per part in tests/browser/.  Skipped where node,
Playwright or Chrome is missing (set PLAYWRIGHT and CHROME to point at them)."""
import os
import shutil
import subprocess
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
NODE = shutil.which("node")
PLAYWRIGHT = os.environ.get("PLAYWRIGHT") or "/opt/npm-tools/node_modules/playwright"
CHROME = os.environ.get("CHROME") or "/usr/bin/google-chrome"
READY = bool(NODE) and Path(PLAYWRIGHT).exists() and Path(CHROME).exists()
pytestmark = pytest.mark.skipif(not READY, reason="needs node, Playwright and Chrome")


def run_part(name, state):
    from oceanmeshstudio.gui.server import make_handler
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(state))
    th = threading.Thread(target=httpd.serve_forever, daemon=True)
    th.start()
    try:
        url = f"http://127.0.0.1:{httpd.server_address[1]}/"
        r = subprocess.run([NODE, str(HERE / "browser" / "harness.js"), url, str(HERE / "browser" / f"{name}.js")],
                           capture_output=True, text=True, timeout=600,
                           env={**os.environ, "PLAYWRIGHT": PLAYWRIGHT, "CHROME": CHROME})
        print(r.stdout)
        assert r.returncode == 0, r.stdout + r.stderr
    finally:
        httpd.shutdown()
        httpd.server_close()


@pytest.fixture
def mesh_state():
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(3000, seed=4, defects=False)
    return State(m, None)


def test_part_a_viewer_fixes(mesh_state):
    run_part("part_a", mesh_state)


@pytest.fixture
def state_with_layers(mesh_state):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    z = -np.linspace(0, 50, 100 * 100, dtype=np.float32).reshape(100, 100)
    R = G.RasterLayer("dem", "", CRS.geographic(), 100, 100, -76.2, 38.8, 1 / 240, -1 / 240,
                      lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])
    mesh_state._register_layer(R)
    L = G.LineLayer("coast", "", CRS.geographic(), [np.c_[np.linspace(-76.1, -75.6, 60), np.full(60, 38.6)]], [False])
    mesh_state._register_layer(L, role="shoreline")
    return mesh_state


def test_part_b_layers_and_mesh_layer(state_with_layers):
    run_part("part_b", state_with_layers)


def test_part_c_table_and_inspect(state_with_layers):
    run_part("part_c", state_with_layers)
