// Part D: elevation model stack: default order coarsest to finest, the Elevation models window, bathymetry from the stack.
module.exports = async (page, h) => {
  const names = () => page.evaluate(() => demLayers().map(L => L.info.name));
  h.ok(JSON.stringify(await names()) === '["coarse","fine"]', 'loaded fine then coarse; stack is coarsest first: ' + await names());
  await page.evaluate(() => { setStage(1); openSection('b-inputs'); });
  await page.evaluate(() => [...document.querySelectorAll('#roles tr.rsec button')][0].click());
  await page.waitForFunction(() => $('demwin').style.display === 'block');
  const rows = await page.$$eval('#demrows .drow .dname b', es => es.map(e => e.textContent));
  h.ok(rows.join() === 'coarse,fine', 'window lists the stack: ' + rows);
  h.ok(/lowest row wins/.test(await page.$eval('#demsum', e => e.textContent)), 'window says which wins');
  // footprints drawn on the map while open
  h.ok(await page.evaluate(() => S.demWin === true), 'footprints shown');
  // move the fine model up (earlier): now the coarse wins
  await page.click('#demrows .drow:nth-child(2) .dup');
  h.ok(JSON.stringify(await names()) === '["fine","coarse"]', 'moved up: ' + await names());
  await page.waitForTimeout(300);
  // bathymetry from the stack
  await page.evaluate(() => { setStage(2); openSection('i-bathy'); renderDemList(); });
  h.ok(await page.$eval('#idem', e => e.value) === 'stack', 'bathymetry uses the stack by default');
  await page.selectOption('#im', 'linear');
  await page.evaluate(() => $('irun').click()); await h.idle(); await page.waitForTimeout(300);
  let d = await page.evaluate(async () => (await post('/api/inspect', { x: S.cx, y: S.cy, field: 'depth' })).node_values);
  h.ok(d.every(v => Math.abs(v - 100) < 1e-3), 'coarse last: depth 100 m ' + d);
  await page.click('#demsort');
  h.ok(JSON.stringify(await names()) === '["coarse","fine"]', 'sort coarsest to finest: ' + await names());
  await page.evaluate(() => $('irun').click()); await h.idle(); await page.waitForTimeout(300);
  d = await page.evaluate(async () => (await post('/api/inspect', { x: S.cx, y: S.cy, field: 'depth' })).node_values);
  h.ok(d.every(v => Math.abs(v - 5) < 1e-3), 'fine last: depth 5 m ' + d);
  // untick the fine model: the stack is the coarse one alone
  await page.click('#demrows .drow:nth-child(2) .din');
  h.ok(await page.evaluate(() => stackLayers().map(L => L.info.name).join()) === 'coarse', 'untick leaves it out');
  await page.click('#demwinclose');
  h.ok(await page.evaluate(() => !S.demWin), 'window closes');
};
