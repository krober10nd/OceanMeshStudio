// Generating: the time and file shown before, the strip while it runs (also in the other stage), stopping after an
// iteration, the saved name, a bad name, and Stop now.
module.exports = async (page, h) => {
  await page.evaluate(async () => { ensureNest(); S.nests[0].h0 = 230; S.nests[0].size.use_dis = true; S.nests[0].size.dis = 0.004; renderNests(); await buildDomain(); await buildEdgefx(); });
  await h.idle();
  await page.evaluate((d) => { openSection('b-gen'); S.genDir = d; $('gname').value = 'Delaware Bay v3'; $('gname').dispatchEvent(new Event('input')); $('gitmax').value = 400; $('gqual').value = 0.999; $('gstart').value = 'random'; }, process.env.OUT);
  await page.waitForFunction(() => /Delaware Bay v3\.14/.test($('gfile').textContent) && /nodes.*at most.*on this computer/.test($('gtime').textContent), null, { timeout: 15000 });
  h.ok(true, 'file and time shown before: ' + await page.$eval('#gtime', e => e.textContent));
  await page.fill('#gname', 'a/b'); await page.waitForFunction(() => $('bgen').disabled && /cannot hold/.test($('gfile').textContent), null, { timeout: 5000 });
  h.ok(true, 'a name that is no file name is refused as it is typed');
  await page.fill('#gname', 'Delaware Bay v3'); await page.waitForFunction(() => !$('bgen').disabled, null, { timeout: 5000 });
  await page.click('#bgen');
  await page.waitForFunction(() => S.build.running && S.build.job && S.build.job.live && S.build.job.live.iteration > 3 && document.body.classList.contains('striped'), null, { timeout: 30000 });
  await page.evaluate(() => { setStage(2); $('right').scrollTop = 400; }); await page.waitForTimeout(700);
  h.ok(await page.evaluate(() => { const r = $('strip').getBoundingClientRect(), q = $('right').getBoundingClientRect(); return /Iteration \d+ of at most 400.* elapsed .* about .* left/s.test($('strip').textContent) && r.height > 30 && Math.abs(r.bottom - q.top) < 2; }), 'the strip stays in view in stage 2, scrolled, and covers nothing');
  await page.evaluate(() => setStage(1));
  await page.click('#strip .after');
  h.ok(await page.evaluate(() => /^Stopping after this iteration/.test($('strip').querySelector('.stxt').textContent) && $('genafter').disabled && !$('genstop').disabled), 'the request is acknowledged at once');
  await page.waitForFunction(() => S.meta.has_mesh && !S.build.running, null, { timeout: 60000 });
  await page.waitForFunction(() => S.save && /Delaware Bay v3\.14$/.test(S.save.path), null, { timeout: 10000 });
  h.ok(await page.evaluate(() => /Stopped after iteration \d+/.test($('strip').textContent) && $('meshname').textContent === 'Delaware Bay v3' && !$('unsaved').classList.contains('on')), 'kept, named and saved');
  h.ok(await page.evaluate(() => $('gendet') && !$('gendet').open && /stopped after iteration/.test($('genlog').querySelector('.gm.done').textContent)), 'the closing message, with the rest under Details');
  const n = await page.evaluate(() => S.meta.nodes);
  await page.waitForFunction(() => $('b-next').open && !$('b-gen').open, null, { timeout: 10000 }); await page.waitForTimeout(150);      // the run has ended and moved on
  await page.evaluate(() => { openSection('b-gen'); }); await page.waitForFunction(() => /Delaware Bay v3_2\.14/.test($('gfile').textContent), null, { timeout: 5000 });
  h.ok(true, 'the next one will not replace it');
  await page.click('#bgen'); await page.waitForFunction(() => S.build.running && S.build.job && S.build.job.live && S.build.job.live.iteration > 2, null, { timeout: 30000 });
  await page.evaluate(() => { window.confirm = () => false; }); await page.keyboard.press('Escape');
  h.ok(await page.evaluate(() => S.build.running && !S.build.stopping), 'Esc asks first');
  const t = Date.now(); await page.click('#genstop'); await page.waitForFunction(() => !S.build.running, null, { timeout: 10000 });
  h.ok(await page.evaluate((n) => S.meta.nodes === n && /earlier mesh is unchanged/.test($('strip').textContent), n), `Stop now changes nothing (${Date.now() - t} ms)`);
};
