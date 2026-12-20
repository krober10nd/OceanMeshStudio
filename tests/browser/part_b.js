// Part B: layer coordinate system and resolution in Inputs; rename the mesh; the mesh's Show choices.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(1); openSection('b-inputs'); });
  const rows = await page.$$eval('#roles .lres', es => es.map(e => e.textContent));
  h.ok(rows.some(r => /geographic/.test(r) && /arc-second cells/.test(r)), 'raster row: ' + rows.find(r => /cells/.test(r)));
  h.ok(rows.some(r => /point spacing median/.test(r)), 'vector row: ' + rows.find(r => /spacing/.test(r)));
  // rename by double-clicking the mesh's name
  await page.dblclick('#meshname');
  h.ok(await page.evaluate(() => document.activeElement.id === 'meshtitle'), 'double-click opens the name field');
  await page.fill('#meshtitle', 'Delaware Bay v3'); await page.keyboard.press('Enter');
  await page.waitForFunction(() => $('meshname').textContent === 'Delaware Bay v3');
  h.ok(true, 'mesh renamed');
  await page.evaluate(() => $('undo').click()); await page.waitForFunction(() => $('meshname').textContent !== 'Delaware Bay v3');
  h.ok(await page.$eval('#meshtitle', e => e.value) !== 'Delaware Bay v3', 'undo restores the name');
  // Show choices
  const show = async (v) => { await page.selectOption('#meshshow', v); await page.waitForTimeout(150);
    return page.evaluate(() => [!!S.fillOff, $('wire').checked, $('edgelen').checked, $('labels').value, $('meshshow').value]); };
  let s = await show('edges'); h.ok(s[0] && s[1] && s[4] === 'edges', 'edges only ' + s);
  s = await show('lengths'); h.ok(s[0] && !s[1] && s[2] && s[3] === 'off' && s[4] === 'lengths', 'edge lengths only ' + s);
  s = await show('nothing'); h.ok(s[0] && !s[1] && !s[2] && s[3] === 'off' && s[4] === 'nothing', 'nothing ' + s);
  // still pickable with nothing shown
  await page.evaluate(() => setStage(2));
  const c = await page.evaluate(() => [S.W / 2, S.H / 2]); const [x, y] = await h.mapXY(c[0], c[1]);
  await page.mouse.click(x, y); await page.waitForFunction(() => $("info").style.display === "block");
  h.ok(true, 'mesh still pickable with nothing shown'); await page.click('#infoclose');
  s = await show('all'); h.ok(!s[0] && s[1] && s[4] === 'all', 'colour and edges ' + s);
  await page.click('#fill0'); await page.waitForTimeout(100);
  h.ok(await page.$eval('#meshshow', e => e.value) === 'edges', 'Fill Off in the task bar shows as edges only');
};
