// The sample harbor and its tour, from an empty viewer to a finished mesh; a step pressed by hand goes on too; closing leaves all in place.
module.exports = async (page, h) => {
  const step = () => page.evaluate(() => S.tour ? S.tour.k : -1), shot = async (n) => { if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/tour${n}.png` }); };
  await shot('start');
  await page.click('#startsample'); await page.waitForFunction(() => S.tour, null, { timeout: 60000 });
  h.ok(await page.evaluate(() => S.nests.length === 2 && S.nests[0].h0 === 200 && S.nests[1].h0 === 50 && S.nests.every(n => n.dems.length === 1 && n.shorelines.length === 1)), 'two nests with their shoreline and elevation model');
  h.ok(await page.evaluate(() => S.basemap === "none" && $("empty").style.display === "none"), 'no basemap under a made-up place');
  h.ok(await page.evaluate(() => /made up/.test($("tour").textContent) && $("roles").classList.contains("tourmark")), 'the first step says the place is made up and marks the inputs'); await page.waitForTimeout(400); await shot(1);
  await page.click('#tournext'); await shot(2); await page.click('#tournext');
  h.ok(await page.evaluate(() => $("bbuild").classList.contains("tourmark") && $("b-nests").open), 'Build domain is marked');
  await page.click('#bbuild'); await page.waitForFunction(() => S.tour.k === 3, null, { timeout: 60000 });
  h.ok(true, 'pressed by hand in the panel, the tour goes on'); await shot(4);
  await page.click('#tourback'); h.ok(await page.evaluate(() => S.tour.k === 2 && /Done/.test($("tour").textContent)), 'Back shows a finished step as done'); await page.waitForTimeout(600); h.ok(await step() === 2, 'and stays there'); await page.click('#tournext');
  await page.click('#tourpress'); await page.waitForFunction(() => S.tour.k === 4, null, { timeout: 60000 }); await shot(5);
  await page.click('#tourpress'); await page.waitForFunction(() => S.tour.k === 4 && !!$("tournext"), null, { timeout: 240000 }); await page.waitForTimeout(500); await shot('5b');
  h.ok(await page.evaluate((f) => S.meta.has_mesh && S.meta.nodes > 3000 && S.meta.nodes < 12000 && S.meta.path.endsWith("harbor.14"), 0), 'a mesh of ' + await page.evaluate(() => S.meta.nodes) + ' nodes, saved as harbor.14');
  await page.click('#tournext'); await page.waitForTimeout(200); await shot(6);
  await page.click('#tourpress'); await page.waitForFunction(() => S.meta.real_depth && !!$("tournext"), null, { timeout: 60000 }); await page.waitForTimeout(500); await shot('6b');
  await page.click('#tournext'); await page.click('#tourpress'); await page.waitForFunction(() => S.meta.has_boundaries && !!$("tournext"), null, { timeout: 60000 }); await page.waitForTimeout(400); await shot(7);
  await page.click('#tournext'); await page.waitForTimeout(200); await shot(8);
  const had = await page.evaluate(() => nIssues()); h.ok(had > 5, had + ' items for the last step to fix');
  await page.click('#tourpress'); await page.waitForFunction(() => !!$("tournext") && !S.batch, null, { timeout: 120000 }); await shot('8b');
  h.ok(await page.evaluate(() => nIssues()) < 0.5 * had, 'items left after the last step: ' + await page.evaluate(() => nIssues()));
  await page.click('#tournext'); h.ok(await page.evaluate(() => /whole path/.test($("tour").textContent)), 'the end of the tour'); await shot(9);
  await page.click('#tourx');
  h.ok(await page.evaluate(() => !S.tour && $("tour").style.display === "none" && !document.querySelector(".tourmark") && S.meta.has_mesh && S.nests.length === 2), 'closing it leaves everything built');
  await page.evaluate(async () => { await clearMesh(true, true); });
  h.ok(await page.evaluate(() => !S.sample && S.basemap === "osm" || S.basemap !== "none"), 'starting over brings the basemap back');
};
