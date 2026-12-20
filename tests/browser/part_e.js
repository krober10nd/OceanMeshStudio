// Part E: wind forcing in Run control: NWS 8 with a best track drawn on the map, checks, fort.15 and fort.22 written.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(2); openSection('i-f15'); });
  await page.fill('#f15s', '2026-08-25T00:00'); await page.fill('#f15e', '2026-08-26T00:00');
  await page.selectOption('#f15nws', '8');
  h.ok(await page.$eval('#f15trk', e => e.style.display) === 'block', 'best-track fields shown for NWS 8');
  await page.fill('#f15track', process.env.TRACK); await page.dispatchEvent('#f15track', 'change');
  await page.waitForFunction(() => S.track && S.track.points.length === 13);
  const note = await page.$eval('#f15wnote', e => e.innerText);
  h.ok(/TESTSTORM/.test(note) && /covers the run/.test(note), 'track summary: ' + note.replace(/\n/g, ' | '));
  h.ok(await page.$eval('#f15storm', e => e.value) === '99', 'storm number from the track');
  await page.fill('#f15s', '2026-08-23T12:00'); await page.dispatchEvent('#f15s', 'change');
  await page.waitForFunction(() => /starts 12 hours after/.test($('f15wnote').innerText));
  h.ok(true, 'warns when the track does not cover the run');
  await page.fill('#f15s', '2026-08-25T00:00'); await page.dispatchEvent('#f15s', 'change');
  await page.selectOption('#f15nws', '20');
  h.ok(await page.$eval('#f15aswip', e => e.style.display) === 'block', 'NWS 20 explains aswip');
  await page.selectOption('#f15nws', '8');
  await page.fill('#f15ramp', '0.5');
  // write fort.15 through the file dialog
  await page.click('#f15go'); await page.waitForFunction(() => $('fdlg').style.display === 'block');
  await page.waitForFunction(() => document.activeElement === $('fname'));   // the dialog focuses the name field first
  await page.fill('#fdir', process.env.OUTDIR); await page.press('#fdir', 'Enter'); await page.waitForTimeout(300);
  await page.fill('#fname', 'fort.15'); await page.click('#fok'); await h.idle(); await page.waitForTimeout(300);
  await page.waitForFunction(() => document.body.innerText.includes('fort.22: 7 best-track times'), null, { timeout: 20000 });
  h.ok(true, 'fort.15 and fort.22 written');
  // the track is drawn on the map: zoom to it and check overlay pixels are purple somewhere
  await page.evaluate(() => { const p = S.track.points; const a = llToMerc(-95, 24), b = llToMerc(-89, 32); fitTo([a[0], b[1], b[0], a[1]]); });
  await page.waitForTimeout(400);
  const purple = await page.evaluate(() => { const c = $('ov'), x = c.getContext('2d').getImageData(0, 0, c.width, c.height).data; let n = 0; for (let i = 0; i < x.length; i += 4) if (x[i] > 100 && x[i] < 140 && x[i + 1] < 50 && x[i + 2] > 140 && x[i + 3] > 200) n++; return n; });
  h.ok(purple > 50, 'track drawn on the map (' + purple + ' px)');
};
