// When something goes wrong the error message offers a debug report; the report holds the page's own errors, the
// failed action and the user's note. Also in File and Messages.
module.exports = async (page, h) => {
  await page.evaluate(async () => { await addLayerPath('/no/such/file.shp'); });
  await page.waitForFunction(() => $('toast').style.display === 'block' && $('toast').querySelector('.toastrep'));
  h.ok(/Could not load file\.shp/.test(await page.$eval('#toast', e => e.textContent)), 'error message shown with its button');
  await page.evaluate(() => { console.error('test: a drawing call failed'); });
  await page.click('#toast .toastrep');
  await page.waitForFunction(() => $('fdlg').style.display === 'block');
  const dlg = await page.evaluate(() => ({ title: $('ftitle').textContent, name: $('fname').value, extra: $('fextra').textContent }));
  h.ok(dlg.title === 'Save a debug report' && /^oceanmeshstudio-report-\d{8}-\d{4}\.zip$/.test(dlg.name) && /No data files and no mesh/.test(dlg.extra), 'report dialog: ' + dlg.name);
  h.ok(/Last problem: Could not load file\.shp/.test(dlg.extra), 'it names the last problem');
  await page.fill('#dbgnote', 'added a shapefile that is not there');
  await page.evaluate((p) => { FB.onOk(p); closeBrowser(); }, process.env.REPORT);
  await page.waitForFunction(() => /Debug report saved/.test($('toast').textContent), null, { timeout: 10000 });
  h.ok(true, 'saved: ' + await page.$eval('#toast', e => e.textContent));
  h.ok(await page.evaluate(() => !!$('pjdebug') && !!$('msgdebug')), 'also in Settings and help and in Messages');
};
