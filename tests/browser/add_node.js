// Edit by hand, Add node: preview, click, Undo; P and B in the Improve stage; bilinear by default with the note.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(2); openSection('i-hand'); fitAll(); }); await page.waitForTimeout(300);
  const meta = () => page.evaluate(() => [S.meta.nodes, S.meta.elements]);
  const [n0, e0] = await meta();
  await page.click('#addnodemode');
  h.ok(await page.evaluate(() => S.addMode && $('opt-addnode').style.display === 'block' && $('addflip').checked), 'the tool shows its options');
  const at = async (fx, fy) => { const p = await page.evaluate(([fx, fy]) => { const b = S.meta.bounds || null; const m = llToMerc(-75 + fx * 0.1, 38 + fy * 0.1); return toScreen(m[0], m[1]); }, [fx, fy]); return h.mapXY(p[0], p[1]); };
  let [x, y] = await at(0.55, 0.53);
  await page.mouse.move(x, y); await page.waitForFunction(() => S.addPlan && S.addPlan.ok, null, { timeout: 5000 });
  h.ok(await page.evaluate(() => /worst quality now/.test($('addinfo').textContent) && S.addPlan.tris.length >= 3), 'the preview shows the new elements and their quality');
  if (process.env.SHOT) { await page.waitForTimeout(500); await page.screenshot({ path: process.env.SHOT + '/add_node.png', clip: { x: 610, y: 330, width: 260, height: 200 } }); }
  await page.mouse.click(x, y); await page.waitForFunction((n) => S.meta.nodes === n + 1, n0, { timeout: 8000 });
  h.ok((await meta())[1] === e0 + 2, 'a click adds one node and two elements');
  await page.evaluate(() => $('undo').click()); await page.waitForFunction((n) => S.meta.nodes === n, n0, { timeout: 8000 });
  h.ok(true, 'one Undo takes it back');
  // on the open boundary along the south
  const b0 = await page.evaluate(async () => (await post('/api/bc/list', {})).rows.reduce((a, r) => a + r.nodes, 0));
  [x, y] = await at(0.125, 0.0); await page.mouse.move(x, y + 2); await page.waitForFunction(() => S.addPlan && S.addPlan.ok && S.addPlan.kind === 'mesh edge', null, { timeout: 5000 });
  await page.mouse.click(x, y + 2); await page.waitForFunction((n) => S.meta.nodes === n + 1, n0, { timeout: 8000 });
  h.ok(await page.evaluate(async () => (await post('/api/bc/list', {})).rows.reduce((a, r) => a + r.nodes, 0)) === b0 + 1, 'on the mesh edge the labelled boundary gains the node');
  await page.keyboard.press('Escape'); h.ok(await page.evaluate(() => !S.addMode && !S.addPlan), 'Esc ends the tool');

  // P and B
  const base = await page.evaluate(() => $('showbase').checked);
  await page.keyboard.press('b'); h.ok(await page.evaluate((b) => S.drawing && S.drawing.kind === 'box' && !S.drawing.purpose && $('showbase').checked === b, base), 'B starts a box; the basemap is unchanged');
  await page.keyboard.press('b'); h.ok(await page.evaluate(() => !S.drawing), 'B again cancels');
  await page.keyboard.press('p'); h.ok(await page.evaluate(() => S.drawing && S.drawing.kind === 'poly'), 'P starts a polygon');
  await page.keyboard.press('b'); h.ok(await page.evaluate(() => S.drawing && S.drawing.kind === 'box'), 'B changes to a box'); await page.keyboard.press('Escape');
  await page.keyboard.press('Shift+B'); h.ok(await page.evaluate((b) => !S.drawing && $('showbase').checked === !b, base), 'Shift+B toggles the basemap'); await page.keyboard.press('Shift+B');
  await page.click('#patchmode'); await page.keyboard.press('b'); h.ok(await page.evaluate(() => S.drawing && S.drawing.purpose === 'patch' && S.patchMode), 'with Patch on, B draws its area');
  await page.keyboard.press('Escape'); await page.evaluate(() => setMode(null));
  await page.evaluate(() => { toggleKeys(true); }); h.ok(await page.evaluate(() => /Draw a polygon \/ a box/.test($('keysbody').textContent)), 'the shortcuts panel lists them'); await page.evaluate(() => toggleKeys(false));

  // bathymetry
  await page.evaluate(() => { openSection('i-bathy'); });
  await page.waitForFunction(() => $('inote').style.display !== 'none', null, { timeout: 5000 });
  h.ok(await page.evaluate(() => $('im').value === 'linear' && $('iN').disabled && /much coarser/.test($('inote').textContent)), 'bilinear is the default, and the note says the mesh is coarse');
  if (process.env.SHOT) await page.screenshot({ path: process.env.SHOT + '/bathy.png' });
  await page.click('#iuseca'); h.ok(await page.evaluate(() => $('im').value === 'ca' && !$('iN').disabled && $('inote').style.display === 'none'), 'its button takes cell averaging');
  h.ok(await page.evaluate(() => projectPayload().state && JSON.stringify(projectPayload()).includes('"im":"ca"')), 'a project keeps the method');
};
