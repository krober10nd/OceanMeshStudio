// Boxes and polygons: resize a tilted box, insert and delete corners, move, undo, lock; after it is a nest outline the
// built results leave and return; a project keeps the shape and the lock.
module.exports = async (page, h) => {
  const near = (a, b, tol = 1e-9) => Math.hypot(a[0] - b[0], a[1] - b[1]) < tol;
  const corners = () => page.evaluate(() => shapeCorners(S.shape).map(p => [...p]));
  const px = async (m) => { const p = await page.evaluate((m) => toScreen(m[0], m[1]), m); return h.mapXY(p[0], p[1]); };
  const drag = async (a, dx, dy, key) => { if (key) await page.keyboard.down(key); await page.mouse.move(a[0], a[1]); await page.mouse.down(); await page.mouse.move(a[0] + dx / 2, a[1] + dy / 2, { steps: 3 }); await page.mouse.move(a[0] + dx, a[1] + dy, { steps: 3 }); await page.mouse.up(); if (key) await page.keyboard.up(key); await page.waitForTimeout(50); };
  const lerp = (a, b, f) => [a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])];
  await page.evaluate(() => { setStage(1); S.nests = []; const a = llToMerc(-75.7, 38.75), b = llToMerc(-75.2, 38.25); fitTo([a[0] - 0.0006, a[1] - 0.0006, b[0] + 0.0006, b[1] + 0.0006]);
    startShapeEdit({ box: true, c: [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2], hw: (b[0] - a[0]) / 2, hh: (b[1] - a[1]) / 3, angle: 30 * Math.PI / 180 }); });
  await page.waitForTimeout(300);
  const c0 = await corners();

  // resize: a rectangle at 30 degrees, the opposite corner still, also when pulled past it
  await drag(await px(c0[2]), 45, 30);
  let c1 = await corners(); const dot = (c) => { const u = [c[1][0] - c[0][0], c[1][1] - c[0][1]], v = [c[3][0] - c[0][0], c[3][1] - c[0][1]]; return (u[0] * v[0] + u[1] * v[1]) / Math.hypot(...u) / Math.hypot(...v); };
  h.ok(near(c1[0], c0[0]) && !near(c1[2], c0[2], 1e-6) && Math.abs(dot(c1)) < 1e-9 && await page.evaluate(() => S.shape.box && Math.abs(shapeTiltDeg(S.shape) - 30) < 1e-9), 'resized: still a rectangle at 30 degrees, the opposite corner has not moved');
  await drag(await px(c1[2]), -900, -500); const cx = await corners(); h.ok(near(cx[0], c0[0], 1e-9), 'pulled past the opposite corner, that corner still holds');
  await page.keyboard.press('Control+z'); h.ok(near((await corners())[2], c1[2]), 'Ctrl+Z takes back one step');
  await page.keyboard.press('Control+z'); h.ok(near((await corners())[2], c0[2]), 'and the one before');
  await page.keyboard.press('Control+y'); h.ok(near((await corners())[2], c1[2]), 'Ctrl+Y repeats it');

  // insert a corner on a side and drag it out
  await page.click('#shadd'); const s = await px(lerp(c1[1], c1[2], 0.3)); await page.mouse.move(...s); await page.waitForTimeout(60);
  h.ok(await page.evaluate(() => !!S.shapeGhost), 'the place of the new corner is shown');
  await drag(s, 40, -10); const c2 = await corners();
  h.ok(c2.length === 5 && near(c2[0], c1[0]) && near(c2[1], c1[1]) && near(c2[3], c1[2]) && near(c2[4], c1[3]) && await page.evaluate(() => !S.shape.box && !S.shape.adding), 'five corners, the other four have not moved');
  if (process.env.SHOT) await page.screenshot({ path: process.env.SHOT + '/shape.png' });
  await page.keyboard.press('Control+z'); h.ok((await corners()).length === 4 && await page.evaluate(() => S.shape.box), 'one undo: a box again'); await page.keyboard.press('Control+y');
  await page.mouse.dblclick(...await px(lerp(c2[4], c2[0], 0.25))); await page.waitForTimeout(50); h.ok((await corners()).length === 6, 'a double-click on a side adds a corner');
  await page.keyboard.press('Delete'); h.ok((await corners()).length === 5, 'Delete deletes the chosen corner');

  // an arc keeps its curve when a corner is put on it
  const dev = await page.evaluate(() => { const sh = S.shape; sh.bulge[0] = 0.3; const q = shapeRing(sh), P = shapeCorners(sh), g = edgeGeom(P, 0, Math.sign(shapeArea2(P))); const s = 0.3 * g.L, R = (g.L * g.L / 4 + s * s) / (2 * s), C = [g.M[0] + g.n[0] * (s - R), g.M[1] + g.n[1] * (s - R)];
    const k = arcPoints(g, 0.3).length; insertCorner({ i: 0, f: 0.35 }); const r = shapeRing(sh), n = r.findIndex(p => p === shapeCorners(sh)[2]); const e = Math.max(...r.slice(0, n + 1).map(p => Math.abs(Math.hypot(p[0] - C[0], p[1] - C[1]) - R))) / R; shapeUndo(0); return [n > 6 && k > 4, e]; });
  h.ok(dev[0] && dev[1] < 1e-9, 'a corner put on an arc leaves the curve as it was');

  // move the whole outline by a side; Alt frees one corner of a box
  const c3 = await corners(); await drag(await px(lerp(c3[3], c3[4], 0.2)), 25, 15); const c4 = await corners(), v = [c4[0][0] - c3[0][0], c4[0][1] - c3[0][1]];
  h.ok(Math.hypot(...v) > 0 && c4.every((p, i) => near([p[0] - v[0], p[1] - v[1]], c3[i])), 'a side drags the whole outline');
  await page.evaluate(() => { while (S.shape.at) shapeUndo(-1); }); await drag(await px(c0[1]), 20, -20, 'Alt'); const c5 = await corners();
  h.ok(await page.evaluate(() => !S.shape.box) && [0, 2, 3].every(i => near(c5[i], c0[i])) && !near(c5[1], c0[1], 1e-6), 'Alt moves one corner alone');
  await page.evaluate(() => { deleteCorner(1); deleteCorner(0); }); h.ok((await corners()).length === 3, 'never fewer than three corners');
  await page.evaluate(() => { while (S.shape.at) shapeUndo(-1); });

  // locked: dragging pans
  await page.click('#shlock'); const view = await page.evaluate(() => S.cx); await drag(await px(lerp(c0[0], c0[1], 0.3)), 30, 10);
  h.ok(await page.evaluate((v) => S.cx !== v && S.lockFlash > performance.now(), view) && (await corners()).every((p, i) => near(p, c0[i])), 'locked: the map pans, the outline does not change, the padlock lights up');
  h.ok(await page.evaluate(() => $('shadd').disabled && $('shtilt').disabled), 'its tools are disabled'); await page.keyboard.press('Control+z'); await page.keyboard.press('Delete'); h.ok((await corners()).length === 4, 'keys change nothing');
  if (process.env.SHOT) await page.screenshot({ path: process.env.SHOT + '/locked.png' });
  await page.click('#shlock'); await page.keyboard.press('Enter'); await page.waitForFunction(() => S.nests.length === 1 && !S.shape && document.querySelector('.rsh'), null, { timeout: 5000 });

  // a built nest: reshaping puts the steps out of date, undoing it brings them back
  await page.evaluate(() => { S.nests[0].h0 = 1500; S.nests[0].window = 0; renderNests(); return buildDomain(); }); await h.idle();
  const id = await page.evaluate(() => S.nests[0].outline); h.ok(await page.evaluate(() => S.build.domain), 'the domain is built');
  await page.evaluate(() => { openSection('b-nests'); document.querySelector('.rsh').click(); }); await page.waitForTimeout(300);
  await drag(await px((await corners())[2]), 20, 20); await page.click('#shok'); await page.waitForFunction(() => !S.shape && document.querySelector('.rshu'), null, { timeout: 5000 });
  h.ok(await page.evaluate((id) => !S.build.domain && S.nests[0].outline === id && !/edited/.test(S.layerGL.get(id).info.name), id), 'reshaped: the same layer, and the domain is out of date');
  await page.click('.rshu'); await page.waitForFunction(() => S.build.domain, null, { timeout: 5000 }); h.ok(true, 'undoing the reshape brings the domain back');
  await page.click('.lck'); h.ok(await page.evaluate((id) => S.locked.has(id) && document.querySelector('.rsh').disabled && document.querySelector('.smt').disabled, id), 'locked on its card');
  await page.evaluate((id) => startVectorEdit(id), id); h.ok(await page.evaluate(() => !S.vedit), 'its points cannot be edited either');
  await page.evaluate((id) => { S.layerGL.get(id).visible = true; renderLayerList(); redraw(); }, id); await page.waitForTimeout(1000); await drag(await px(lerp(c0[0], c0[1], 0.3)), 15, 5); h.ok(await page.evaluate(() => S.lockFlash > performance.now()), 'dragging it on the map lights up the padlock');
  if (process.env.SHOT) await page.screenshot({ path: process.env.SHOT + '/card.png' });
  // reload and project
  await page.evaluate(() => buildDomain()); await h.idle(); await page.reload(); await page.waitForFunction(() => window.__ready === true, null, { timeout: 60000 });
  h.ok(await page.evaluate((id) => S.locked.has(id) && !!shapeOf(id), id), 'a page reload keeps the shape and the lock');
  await page.evaluate(async (p) => { const r = await post('/api/project/save', { path: p, overwrite: true, include_mesh: true, ...projectPayload() }); if (!r.ok) throw new Error(r.message); window.confirm = () => true; await openProject(p); }, process.env.PROJ); await h.idle(); await page.waitForTimeout(400);
  h.ok(await page.evaluate(() => { const o = S.nests[0].outline; return S.locked.has(+o) && !!shapeOf(o) && Math.abs(shapeTiltDeg(S.shapes[o]) - 30) < 1e-6; }), 'so does a project');
  // an outline that crosses itself is refused
  await page.evaluate(() => { setStage(1); startShapeEdit({ box: false, pts: [[0.29, 0.38], [0.3, 0.39], [0.3, 0.38], [0.29, 0.39]] }); }); await page.evaluate(() => applyShape());
  h.ok(await page.evaluate(() => !!S.shape && S.nests.length === 1), 'an outline that crosses itself is refused'); await page.evaluate(() => cancelShape());
};
