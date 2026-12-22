// Part L: channels one element wide in the walkthrough: the suggestion, refine, delete, and all of them at once.
module.exports = async (page, h) => {
  const bridges = () => page.evaluate(() => S.meta.counts.bridge);
  await page.evaluate(() => { $("walkautokeep").value = "0"; $("walkpreview").checked = true; setStage(2); openSection("i-walk"); });
  const n0 = await bridges();
  h.ok(n0 > 20 && await page.isVisible('#chanrow'), `the walkthrough offers to mend narrow channels (${n0} elements)`);
  await page.evaluate(async () => { for (const k of Object.keys(S.meta.categories)) if (k !== "bridge") setCatOn(k, false); await loadClusters(true); });
  const did = { Refine: 0, Delete: 0 };
  for (let i = 0; i < 2; i++) {
    const want = i ? 'refine' : 'delete';
    for (let k = 0; k < 8; k++) {
      await page.waitForSelector('#walkchan .primary', { timeout: 20000 });
      const t = await page.$eval('#walkchan', e => e.innerText);
      if (new RegExp('Suggested: ' + want).test(t)) break;
      await page.evaluate(async () => { await goCluster(S.walk.k + 1); }); await page.waitForTimeout(400);
    }
    const label = await page.$eval('#walkchan .primary', e => e.innerText);
    if (process.env.SHOT && !i) await (await page.$('#i-walk')).screenshot({ path: process.env.SHOT });
    const before = await bridges();
    await page.click('#walkchan .primary');
    await page.waitForFunction(() => S.walkPreview, null, { timeout: 30000 });
    h.ok(await bridges() < before, `${label}: ${before} to ${await bridges()} left, shown for review`);
    did[label.split(' ')[0]]++;
    await page.evaluate(() => walkKeep(true)); await h.idle();
  }
  h.ok(did.Refine === 1 && did.Delete === 1, 'one was refined and one deleted, as suggested');
  await page.click('#chanfix');
  await page.waitForFunction(() => S.meta.counts.bridge === 0, null, { timeout: 60000 }); await h.idle();
  h.ok(await page.evaluate(() => /^Narrow channels: /.test($("chaninfo").textContent)), 'it says what was done');
  h.ok(!await page.isVisible('#chanrow'), 'Fix narrow channels clears the rest, and the row goes');
  h.ok(await page.evaluate(() => S.meta.counts.disconnected === 0 && S.meta.counts.pinched_boundary === 0), 'nothing is cut off or pinched');
  const left = await page.evaluate(() => S.meta.elements);
  await page.evaluate(() => $("undo").onclick()); await h.idle();
  h.ok(await bridges() > 0 && await page.evaluate(() => S.meta.elements) !== left, 'one Undo takes it back');
};
