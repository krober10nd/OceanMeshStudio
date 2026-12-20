// Removing a layer removes everything about it: the question names its uses, nests lose it (a nest goes with its
// outline), the domain step is marked out of date, and a page reload brings nothing back.
module.exports = async (page, h) => {
  const ids = await page.evaluate(() => Object.fromEntries([...S.layerGL.values()].map(L => [L.info.name, +L.info.id])));
  await page.evaluate((ids) => { setStage(1); S.nests = []; newNest(ids["domain"], "outer"); newNest(ids["nest outline"], "inner"); S.nests.forEach(n => n.window = 0); renderNests(); }, ids);
  await page.evaluate(async () => { await buildDomain(); });
  await h.idle();
  h.ok(await page.evaluate(() => S.build.domain === true), 'domain built');
  // the cross on the coarse shoreline: the question names both nests
  await page.evaluate(() => { window.__asked = []; window.confirm = (m) => { window.__asked.push(m); return true; }; });
  await page.evaluate((id) => removeLayer(id), ids.coarse);
  await page.waitForFunction((id) => !S.layerGL.has(id), ids.coarse);
  const asked = await page.evaluate(() => window.__asked[0] || "");
  h.ok(/nest 1 \(shoreline\)/.test(asked) && /nest 2 \(shoreline\)/.test(asked), 'the question names its uses: ' + asked.split("\n")[2]);
  h.ok(await page.evaluate((id) => S.nests.every(n => !(n.shorelines || []).map(Number).includes(id)), ids.coarse), 'no nest lists it');
  h.ok(await page.evaluate(() => $("st2").classList.contains("stale")), 'step 2 shows a red cross');
  // the inner nest's outline: the nest goes with it
  await page.evaluate((id) => removeLayer(id), ids["nest outline"]);
  await page.waitForFunction((id) => !S.layerGL.has(id), ids["nest outline"]);
  h.ok(await page.evaluate(() => S.nests.length === 1 && S.nests[0].name === "outer"), 'the nest it outlined is removed with it');
  // an unused layer goes without a question
  const n0 = await page.evaluate(() => window.__asked.length);
  const spare = await page.evaluate(async (p) => (await addLayerPath(p, null, null)).id, process.env.SPARE);
  await h.idle();
  await page.evaluate((id) => { S.layerGL.get(+id).role = null; }, spare);
  await page.evaluate((id) => removeLayer(+id), spare);
  await page.waitForFunction((id) => !S.layerGL.has(+id), spare);
  h.ok(await page.evaluate((n) => window.__asked.length === n, n0), 'an unused layer is removed without a question');
  // nothing comes back after a reload
  await page.reload(); await page.waitForFunction(() => window.__ready === true, null, { timeout: 60000 });
  const names = await page.evaluate(() => [...S.layerGL.values()].map(L => L.info.name));
  h.ok(!names.includes("coarse") && !names.includes("nest outline") && names.includes("domain"), 'after a reload: ' + names.join(", "));
};
