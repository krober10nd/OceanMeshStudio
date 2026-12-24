// A project saved in the viewer holds what `oceanmeshstudio build` needs; the viewer's own mesh is written for comparison.
module.exports = async (page, h) => {
  await page.evaluate(() => { window.confirm = () => true; });
  await page.click('#startsample'); await page.waitForFunction(() => S.tour, null, { timeout: 60000 });
  await page.evaluate(() => { endTour(); $("gitmax").value = 15; $("geven").checked = true; });
  await page.evaluate(async (p) => { const r = await saveProjectTo(p, true); if (!r.ok) throw new Error(r.message); }, process.env.PROJ);
  await page.evaluate(async (d) => { S.genDir = d; $("gname").value = "viewer"; await buildDomain(); await buildEdgefx(); await generateMesh(); }, process.env.DIR);
  await page.waitForFunction(() => S.meta.has_mesh && !S.build.running, null, { timeout: 240000 });
  h.ok(await page.evaluate(() => S.meta.nodes > 3000), 'the viewer made a mesh');
};
