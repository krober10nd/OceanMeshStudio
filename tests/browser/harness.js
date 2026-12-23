// Shared set-up for the viewer checks run by tests/test_gui_browser.py: opens the page, waits until it is
// ready, collects page errors, and exposes helpers.  Each part's script exports async (page, h) => {...}.
const path = require('path');
const { chromium } = require(process.env.PLAYWRIGHT || 'playwright');
const CHROME = process.env.CHROME || '/usr/bin/google-chrome';
(async () => {
  const [url, script] = process.argv.slice(2);
  const browser = await chromium.launch({ executablePath: CHROME, args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: 1500, height: 900 }, reducedMotion: 'reduce' });   // (look_motion.js turns motion on)
  const errs = [];
  page.on('pageerror', e => errs.push('PAGEERROR ' + e.stack));
  page.on('dialog', d => { errs.push('DIALOG ' + d.message().slice(0, 100)); d.accept(); });
  const h = {
    idle: () => page.waitForFunction(() => $("busy").style.display === "none", null, { timeout: 120000 }),
    mapXY: async (sx, sy) => { const r = await page.$eval('#map', e => { const b = e.getBoundingClientRect(); return { x: b.left, y: b.top }; }); return [r.x + sx, r.y + sy]; },
    ok: (cond, msg) => { if (!cond) throw new Error('check failed: ' + msg); console.log('ok', msg); },
  };
  let code = 0;
  try {
    await page.goto(url); await page.waitForFunction(() => window.__ready === true, null, { timeout: +(process.env.READY_MS || 60000) });
    await page.evaluate(() => { $("showbase").checked = false; $("showbase").dispatchEvent(new Event("change")); });
    await require(path.resolve(script))(page, h);
  } catch (e) {
    console.error(String(e && e.stack || e)); code = 1;
    if (process.env.FAIL_SHOT) await page.screenshot({ path: process.env.FAIL_SHOT }).catch(() => {});
  }
  if (errs.length) { console.error(errs.join('\n')); code = 1; }
  await browser.close();
  process.exit(code);
})();
