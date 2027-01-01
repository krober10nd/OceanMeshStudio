// Zooming and panning: the mesh is there all the time, not only once the view rests.
module.exports = async (page, h) => {
  const run = (how) => page.evaluate(async (how) => {
    const frame = () => new Promise(f => requestAnimationFrame(f)), rest = async () => { await new Promise(f => setTimeout(f, 700)); while (S.sceneSync) await new Promise(f => setTimeout(f, 20)); await frame(); await frame(); };
    S.costIs = how.cost; fitAll(); redraw(); await rest();
    draw(); const w0 = $("gl").width, h0 = $("gl").height, all = new Uint8Array(4 * w0 * h0), V = view(); gl.readPixels(0, 0, w0, h0, gl.RGBA, gl.UNSIGNED_BYTE, all);      // where there is mesh, from the whole of it
    const empty = (p, k) => p[k] === 237 && p[k + 1] === 237 && p[k + 2] === 232, inside = (m) => { const x = (m[0] - V.C[0]) * V.Z + S.W / 2, y = (m[1] - V.C[1]) * V.Z + S.H / 2; for (const [a, b] of [[0, 0], [-3, 0], [3, 0], [0, -3], [0, 3]]) { const X = Math.round((x + a) * S.dpr), Y = h0 - 1 - Math.round((y + b) * S.dpr); if (X < 0 || Y < 0 || X >= w0 || Y >= h0 || empty(all, 4 * (Y * w0 + X))) return false; } return true; };
    const whole = S.zoom, r = $("gl").getBoundingClientRect(), wheel = (dy) => $("map").dispatchEvent(new WheelEvent("wheel", { deltaY: dy, clientX: r.left + r.width / 2, clientY: r.top + r.height / 2, cancelable: true, bubbles: true }));
    S.scrollMode = "zoom"; while (S.zoom < whole + 3) { wheel(-240); await frame(); } await rest();
    const bareNow = () => { const q = (x, y) => inside(toMerc(x, y));      // places in the mesh where nothing is drawn
      draw(); const px = new Uint8Array(4); let n = 0, bad = 0;
      for (let i = 1; i < 12; i++) for (let j = 1; j < 8; j++) { const x = S.W * i / 12, y = S.H * j / 8; if (!q(x, y)) continue; n++; gl.readPixels(Math.round(x * S.dpr), $("gl").height - 1 - Math.round(y * S.dpr), 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, px); if (empty(px, 0)) bad++; }
      return n ? bad / n : 0; };
    let worst = 0, still = 0, drawn = 0, at = S.sceneAt;
    while (S.zoom > whole + 0.1) { wheel(60); await frame(); worst = Math.max(worst, bareNow()); still++; if (S.sceneAt !== at) { drawn++; at = S.sceneAt; } }
    S.costIs = null; return { worst, still, drawn, wide: !!S.wide, cost: S.sceneCost && S.sceneCost.ms };
  }, how);
  await page.evaluate(async () => { for (const k of ["showbase", "showgrat"]) { $(k).checked = false; } fitAll(); redraw(); return 1; });
  const a = await run({ cost: 5 }); h.ok(a.worst < 0.02 && a.drawn >= 0.9 * a.still, 'quick to draw: drawn in every frame ' + JSON.stringify(a));
  const b = await run({ cost: 60 }); h.ok(b.worst < 0.02 && b.drawn >= 2 && b.drawn < b.still, 'slower: now and then, and no gaps ' + JSON.stringify(b));
  const c = await run({ cost: 5000 }); h.ok(c.worst < 0.02 && c.drawn === 0 && c.wide, 'very slow: the wider picture fills in ' + JSON.stringify(c));
  // a change of the mesh's colours is not covered up by an old picture
  h.ok(await page.evaluate(() => { redraw(); return wideNow() === null; }), 'an old wide picture is not used after a change');
  await page.setViewportSize({ width: 1200, height: 800 }); await page.waitForTimeout(600); h.ok(await page.evaluate(() => S.cache.w === $("gl").width && gl.getError() === 0), 'another window size');
};
