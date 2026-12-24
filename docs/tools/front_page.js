// Retakes the front page's pictures of the viewer: one change under review, the end of the automatic run, and the finished mesh.  The
// region is the ECGC example (OceanMesh2D Example 3) with its New York inset; nothing is touched up by hand.  Start a viewer first:
//   oceanmeshstudio gui --port 8790 --no-browser
// then: ECGC_SHORE=GSHHS_f_L1.shp ECGC_DEM=etopo2.tif OUT=docs/ node front_page.js     (needs Playwright and Chrome)
const { chromium } = require(process.env.PLAYWRIGHT || 'playwright');
const SHORE = process.env.ECGC_SHORE, DEM = process.env.ECGC_DEM, D = process.env.OUT || '/tmp/front/';
if (!SHORE || !DEM) { console.error('Set ECGC_SHORE (GSHHS full resolution, level 1) and ECGC_DEM (a global elevation model)'); process.exit(2); }
(async () => {
  require('fs').mkdirSync(D, { recursive: true });
  const browser = await chromium.launch({ executablePath: process.env.CHROME || '/usr/bin/google-chrome', args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: 1500, height: 900 }, deviceScaleFactor: 1.5, reducedMotion: 'reduce' });
  const errs = []; page.on('pageerror', e => errs.push(e.stack)); page.on('dialog', d => d.accept());
  const t0 = Date.now(), say = (...a) => console.log(((Date.now() - t0) / 1000).toFixed(0) + ' s', ...a);
  const idle = () => page.waitForFunction(() => $("busy").style.display === "none", null, { timeout: 1200000 });
  const fit = (w, s, e, n) => page.evaluate(([w, s, e, n]) => { const a = llToMerc(w, s), b = llToMerc(e, n); fitTo([a[0], b[1], b[0], a[1]]); }, [w, s, e, n]);
  const shot = async (n) => { const bad = await page.evaluate(() => Object.entries(S.meta.counts).filter(([k, v]) => v && S.meta.categories[k].severity === "error")); if (bad.length) throw new Error(`no picture ${n} of a mesh with errors: ` + bad); await page.evaluate(() => { strip(); $("toast").style.display = "none"; }); await page.waitForTimeout(1500); await page.screenshot({ path: D + n + '.png' }); say('shot', n, await page.$eval('#tbready', e => e.innerText)); };
  await page.addInitScript(() => { try { localStorage.setItem('look', 'glass'); } catch (e) {} });     // (without a graphics processor the viewer starts solid)
  await page.goto(process.env.VIEWER || 'http://127.0.0.1:8790/'); await page.waitForFunction(() => window.__ready === true, null, { timeout: 60000 });
  await page.evaluate(() => { $("showbase").checked = false; $("labels").value = "off"; $("edgelen").checked = false; $('pjecgc').click(); }); await page.waitForTimeout(2500);
  await page.fill('#excoast', SHORE); await page.fill('#exdem', DEM);
  await page.evaluate(() => { $('exny').checked = true; $('exok').click(); }); await page.waitForTimeout(1500); await idle();
  await page.waitForFunction(() => S.nests.length === 2, null, { timeout: 300000 }); await idle();
  await page.evaluate(() => { S.nests[0].narrow = 1; S.nests[1].narrow = 0.6; for (const n of S.nests) n.size.g = 0.2; renderNests(); staleDomain(); });
  await page.evaluate(() => buildDomain(true)); await idle(); say('domain'); await page.evaluate(() => buildEdgefx()); await idle(); say('sizes', await page.$eval('#befxinfo', e => e.innerText.slice(0, 120)));
  const make = async (finish) => {
    await page.evaluate((f) => { setStage(1); openSection('b-gen'); $("geven").checked = f; $("gclean").checked = f; S.meta.can_undo = false; }, finish); await page.waitForTimeout(500); const was = await page.evaluate(() => S.meta.version); await page.click('#bgen');
    await page.waitForFunction((v) => S.meta && S.meta.has_mesh && S.meta.version !== v && !S.build.running, was, { timeout: 1800000 }); await page.waitForTimeout(2000); await idle(); say('generated', await page.$eval('#meshinfo', e => e.innerText), await page.$eval('#tbready', e => e.innerText));
    await page.evaluate(() => { for (const L of S.layerGL.values()) if (['domain', 'shoreline', 'prepared', 'dem', 'edgefx', 'region'].includes(L.role)) L.visible = false; renderLayerList(); setStage(2); openSection('i-bathy'); });
    await page.fill('#imin', '1'); await page.click('#irun'); await page.waitForFunction(() => S.meta.has_depth, null, { timeout: 300000 }); await idle();
    await page.evaluate(() => { $("dt").value = "0.5"; $("applydt").click(); }); await page.waitForTimeout(1500); await idle();
    await page.evaluate(() => { openSection('i-walk'); setFill('quality'); $('chanfix').click(); }); await page.waitForTimeout(500); await idle(); say('with depths, time step and channels', await page.$eval('#tbready', e => e.innerText));
  };
  const run = async (thr) => { await page.evaluate(async (t) => { openSection('i-walk'); await loadClusters(true); const o = $('walkautokeep'); if (![...o.options].some(x => +x.value === t)) o.add(new Option("up to " + 100 * t + "%", t)); o.value = String(t); $('walkbatchskip').checked = true; window.__t = performance.now(); window.__n = $('walkpos') ? $('walkpos').innerText : ''; await walkBatch(); window.__t = (performance.now() - window.__t) / 1000; }, thr); await idle(); say('run', await page.evaluate(() => window.__t.toFixed(1) + ' s for ' + window.__n), await page.$eval('#walkbatchinfo', e => e.innerText.slice(0, 300)), await page.$eval('#tbready', e => e.innerText)); };
  // the walkthrough, on a mesh just as the iterations leave it: one change under review, then the automatic run
  await make(false);
  await page.evaluate(() => { $('walkautokeep').value = '0'; }); await page.keyboard.press('n'); await page.waitForTimeout(1500);
  for (let i = 0; i < 30; i++) {                    // the first area where the change clears everything flagged, inside the domain
    const r = await page.evaluate(async (k) => { await goCluster(k); return await walkImprove(); }, i); if (r !== 'review') continue;
    const card = await page.$eval('#walkcard', e => e.innerText.replace(/\s+/g, ' ')), m = card.match(/flagged elements (\d+) . (\d+)/), all = card.match(/elements (\d+) . \d+ Likely/); say(i, card.slice(60, 230));
    if (m && +m[1] >= 6 && +m[2] === 0 && all && +all[1] < 160) {                          // moved clear of the quality box
      await page.evaluate(() => { const b = $("island").getBoundingClientRect(), a = $("map").getBoundingClientRect(), q = toMerc(S.W / 2 - (b.right - a.left) / 2, S.H / 2); S.cx = q[0]; S.cy = q[1]; redraw(); }); await page.waitForTimeout(1000);
      await shot('walk_review'); break; }
    await page.evaluate(() => walkUndoChange()); await idle();
  }
  await page.evaluate(() => S.walkPreview && walkKeep(true)); await run(0.3);
  await fit(-74.30, 40.56, -73.96, 40.74); await shot('walk_auto');
  // the finished mesh: as generation leaves it by itself, then what is left
  await make(true); await run(0.3);
  if (await page.evaluate(() => Object.values(S.meta.counts).reduce((a, b) => a + b, 0) > 10)) { await page.evaluate(async () => { $("target").value = "all"; await runEdit({ mode: "op", op: "regularize", params: { rounds: 60 } }, "Even out"); }); await idle(); await run(0.3); }
  // the finished mesh by its depths
  await page.evaluate(async () => { await setFill('elevation'); $("alpha").value = 1; $("alpha").oninput(); $("showmarks").checked = false; S.walkTris = null; S.flash = null; redraw(); for (const d of document.querySelectorAll('#pane2 > details.acc')) d.open = false; $('pane2').scrollTop = 0; });
  await fit(-77.9, 37.8, -70.8, 41.5); await shot('hero');
  if (errs.length) say('ERRORS', errs.join('\n').slice(0, 1500)); await browser.close();
})().catch(e => { console.error(e); process.exit(1); });
