"""Focused tests for the browser's asynchronous vector editing."""
import shutil
import subprocess
from pathlib import Path

import pytest


NODE = shutil.which("node")
HTML = Path(__file__).resolve().parents[1] / "oceanmeshstudio" / "gui" / "index.html"

SCRIPT = r"""
const assert = require("node:assert/strict");
const fs = require("node:fs");
const [htmlPath, scenario, responseType] = process.argv.slice(1);
const source = fs.readFileSync(htmlPath, "utf8");
const match = source.match(/async function loadEditParts\(\) \{[\s\S]*?\r?\n\}(?=\r?\nfunction startVectorEdit)/);
assert.ok(match, "loadEditParts must be present");

const original = { id: "layer-a", parts: ["original"], warned: false };
const S = { vedit: scenario === "inactive" ? null : original };
const calls = [];
let resolveRequest;
const post = (url, body) => {
  calls.push([url, body]);
  return new Promise(resolve => { resolveRequest = resolve; });
};
let redraws = 0;
const warnings = [];
const loadEditParts = new Function("S", "post", "viewBox", "toast", "redrawOverlay",
  `${match[0]}; return loadEditParts;`)(
    S, post, () => [1, 2, 3, 4], (...args) => warnings.push(args), () => redraws++);

(async () => {
  const pending = loadEditParts();
  if (scenario === "inactive") {
    await pending;
    assert.equal(calls.length, 0);
    return;
  }
  assert.deepEqual(calls, [["/api/vector/parts",
    { id: "layer-a", bbox_merc: [1, 2, 3, 4], limit: 30000 }]]);
  if (scenario === "stopped") S.vedit = null;
  if (scenario === "switched") S.vedit = { id: "layer-b", parts: ["new"], warned: false };
  if (scenario === "restarted") S.vedit = { id: "layer-a", parts: ["new"], warned: false };
  const replacement = S.vedit;
  resolveRequest(responseType === "too-many" ? { too_many: 42 } : { parts: ["loaded"] });
  await pending;
  if (scenario === "active") {
    assert.deepEqual(original.parts, responseType === "too-many" ? [] : ["loaded"]);
    assert.equal(original.warned, responseType === "too-many");
    assert.equal(warnings.length, responseType === "too-many" ? 1 : 0);
    assert.equal(redraws, 1);
  } else {
    assert.deepEqual(original.parts, ["original"]);
    assert.equal(original.warned, false);
    if (replacement) {
      assert.deepEqual(replacement.parts, ["new"]);
      assert.equal(replacement.warned, false);
    }
    assert.equal(warnings.length, 0);
    assert.equal(redraws, 0);
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
"""


@pytest.mark.skipif(NODE is None, reason="Node.js is required to exercise browser JavaScript")
@pytest.mark.parametrize("scenario", ["inactive", "active", "stopped", "switched", "restarted"])
@pytest.mark.parametrize("response_type", ["parts", "too-many"])
def test_load_edit_parts_respects_edit_session(scenario, response_type):
    subprocess.run([NODE, "-e", SCRIPT, str(HTML), scenario, response_type], check=True)
