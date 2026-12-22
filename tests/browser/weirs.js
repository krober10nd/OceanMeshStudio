// Weirs: a crossing stops generation; the suggested fix is shown, applied, and the mesh then has the weirs.
module.exports = async (page, h) => {
  await page.evaluate(async () => { ensureNest(); S.nests[0].h0 = 500; S.nests[0].size.max_el = 2000; for (const L of S.layerGL.values()) if (L.role === 'weir') L.weirWidth = 30; renderNests(); await buildDomain(); });
  await h.idle();
  h.ok(await page.evaluate(() => S.weirs.weirs.length === 2 && S.weirs.weir_issues.length === 1 && /one crosses two/.test($('weirbox').innerText)), 'the crossing is listed');
  await page.evaluate(() => buildEdgefx()); await h.idle();
  h.ok(await page.evaluate(() => $('bgen').disabled && /1 weir problem/.test($('genwhy').textContent)), 'Generate is disabled and says why');
  await page.evaluate(() => { openSection('b-nests'); document.querySelector('.wfix').click(); });
  await page.waitForFunction(() => S.weirFix && document.querySelector('.wapply'), null, { timeout: 5000 });
  h.ok(await page.evaluate(() => S.weirFix.keep.length === 2 && [...S.layerGL.values()].find(L => L.info.name === 'one').info.parts === 1), 'the fix is shown, nothing is changed yet');
  await page.click('.wapply'); await page.waitForFunction(() => [...S.layerGL.values()].some(L => /^one/.test(L.info.name) && L.info.parts === 2) && !S.build.domain, null, { timeout: 5000 });
  h.ok(await page.evaluate(() => !S.build.domain), 'applied: the weir is two pieces and the domain is out of date');
  await page.evaluate(() => buildDomain()); await h.idle();
  await page.evaluate(() => buildEdgefx()); await h.idle();
  h.ok(await page.evaluate(() => S.weirs.weirs.length === 3 && !S.weirs.weir_issues.length && !$('bgen').disabled && /3 weirs/.test($('hfweirs').textContent)), 'no problems left; Constraints lists the weirs');
  await page.evaluate(() => { $('gitmax').value = 30; return generateMesh(); });
  await page.waitForFunction(() => S.meta.has_mesh && !S.build.running, null, { timeout: 90000 }); await h.idle();
  await page.waitForFunction(() => [...S.layerGL.values()].some(L => L.info.name === 'weirs'), null, { timeout: 10000 });
  await page.evaluate(() => { setStage(2); openSection('i-bc'); });
  await page.waitForFunction(() => /crest 1 m/.test($('bclist').innerText), null, { timeout: 5000 });
  h.ok(true, 'the mesh has the weirs, listed with their width and crest');
};
