// Shorelines per nest: default assignment, card ticks, the build request, the outer shoreline hidden inside the nest,
// smoothing default and label.
module.exports = async (page, h) => {
  const ids = await page.evaluate(() => Object.fromEntries([...S.layerGL.values()].map(L => [L.info.name, +L.info.id])));
  await page.evaluate((ids) => { S.nests = []; newNest(ids["domain"], "outer"); newNest(ids["nest outline"], "inner"); setStage(1); openSection("b-nests"); renderNests(); }, ids);
  let sh = await page.evaluate(() => S.nests.map(n => nestShorelines(n)));
  h.ok(JSON.stringify(sh) === JSON.stringify([[ids.coarse], [ids.coarse]]), 'before the fine shoreline: both nests use the coarse one');
  h.ok(await page.evaluate(() => S.nests[0].window === 0 && S.nests[1].window === 0), 'smoothing off by default in every nest, the outer one included');
  h.ok(/moves the meshing boundary/.test(await page.$eval('#nestlist .win', e => e.previousElementSibling.title)), 'the tooltip says why it is off');
  h.ok(/0 = off/.test(await page.$eval('#nestlist', e => e.innerText)), 'smoothing label says how to turn it off');
  const fine = await page.evaluate(async (p) => (await addLayerPath(p, null, 'shoreline')).id, process.env.FINE);
  await h.idle(); await page.waitForTimeout(300);
  sh = await page.evaluate(() => S.nests.map(n => nestShorelines(n)));
  h.ok(JSON.stringify(sh) === JSON.stringify([[ids.coarse], [+fine]]), 'the fine shoreline (inside nest 2) replaces nest 2\'s: ' + JSON.stringify(sh));
  const req = await page.evaluate(() => buildRequest().nests.map(n => n.shorelines));
  h.ok(JSON.stringify(req) === JSON.stringify([[ids.coarse], [+fine]]), 'the build sends each nest its own shorelines');
  const ticks = await page.$$eval('#nestlist .opts', cs => cs.map(c => [...c.querySelectorAll('.sl')].filter(x => x.checked).map(x => x.parentElement.textContent.trim())));
  h.ok(JSON.stringify(ticks) === JSON.stringify([["coarse"], ["fine"]]), 'cards tick them: ' + JSON.stringify(ticks));
  await page.waitForFunction((c) => (S.layerGL.get(c).hiddenInNests || 0) > 0, ids.coarse, { timeout: 10000 });
  h.ok(true, 'coarse shoreline hidden inside nest 2 (' + await page.evaluate((c) => S.layerGL.get(c).hiddenInNests, ids.coarse) + ' segments)');
  // tick the coarse one in nest 2 too: it is drawn there again
  await page.evaluate(() => { const c = [...document.querySelectorAll('#nestlist .opts')[1].querySelectorAll('.sl')].find(x => !x.checked); c.checked = true; c.dispatchEvent(new Event('change')); });
  await page.waitForFunction((c) => (S.layerGL.get(c).hiddenInNests || 0) === 0, ids.coarse, { timeout: 10000 });
  h.ok(true, 'ticking it in nest 2 shows it there again');
  const rows = await page.$eval('#roles', e => e.textContent); h.ok(/used by nest 1, nest 2/.test(rows), 'Inputs row says which nests use it: ' + rows.replace(/\n/g, ' | ').slice(0, 300));
};
