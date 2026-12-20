// The size form shows the nest's h0 and allowed range, flags conflicting settings beside them, keeps Build size
// function off while an error stands, and offers distance or feature size as one choice.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(1); S.nests = []; ensureNest(); S.nests[0].window = 0; S.nests[0].h0 = 2000; renderNests(); });
  await page.evaluate(async () => { await buildDomain(); }); await h.idle();
  await page.evaluate(() => { openSection('b-efx'); renderEfxForm(); });
  await page.waitForFunction(() => /2,000 m/.test(($('efxrange') || {}).textContent || ''), null, { timeout: 10000 });
  h.ok(/Smallest size in this nest \(h0\): 2,000 m · sizes allowed: 2,000 m to no limit/.test(await page.$eval('#efxrange', e => e.textContent)), 'h0 and range shown');
  h.ok(await page.evaluate(() => !$('bedgefx').disabled), 'build allowed with no conflicts');
  const setField = (k, v) => page.evaluate(([k, v]) => { const el = document.querySelector(`#efxform [data-k="${k}"]`); el.value = v; el.dispatchEvent(new Event('input')); el.dispatchEvent(new Event('change')); }, [k, v]);
  await setField('max_el', '1000');
  await page.waitForFunction(() => $('bedgefx').disabled, null, { timeout: 10000 });
  const flag = await page.$eval('#efxform .flag[data-flag="max_el"]', e => e.textContent);
  h.ok(/below this nest's smallest size \(h0 = 2,000 m\)/.test(flag), 'maximum below h0 flagged beside the field: ' + flag);
  h.ok(await page.evaluate(() => document.querySelector('#efxform [data-k="max_el"]').classList.contains('bad')), 'field marked');
  await setField('max_el', '20000'); await setField('max_el_ns', '30000');
  await page.waitForFunction(() => !$('bedgefx').disabled, null, { timeout: 10000 });
  h.ok(/never take effect/.test(await page.$eval('#efxform .flag[data-flag="max_el_ns"]', e => e.textContent)), 'ineffective nearshore limit is a warning');
  h.ok(/20,000 m/.test(await page.$eval('#efxrange', e => e.textContent)), 'range follows the maximum');
  // one shoreline function
  await page.evaluate(() => { const s = document.querySelector('#efxform [data-k="shore"]'); s.value = 'fs'; s.dispatchEvent(new Event('change')); });
  await page.waitForTimeout(300);
  const st = await page.evaluate(() => ({ dis: document.querySelector('#efxform [data-k="dis"]').disabled, fs: document.querySelector('#efxform [data-k="fs"]').disabled,
    use_dis: S.nests[0].size.use_dis, use_fs: S.nests[0].size.use_fs }));
  h.ok(st.dis && !st.fs && !st.use_dis && st.use_fs, 'feature size chosen: distance off and greyed out');
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle();
  const info = await page.$eval('#befxinfo', e => e.textContent);
  h.ok(/functions used: feature size/.test(info) && !/distance/.test(info.split('functions used:')[1].split(';')[0]), 'size function has no distance part: ' + info.slice(0, 160));
  h.ok(/check: nest 1: nearshore largest size 30,000 m can never take effect/.test(info), 'warnings listed with the size function');
};
