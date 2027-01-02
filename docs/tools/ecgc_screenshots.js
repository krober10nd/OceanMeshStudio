// Retakes the guide's pictures on the ECGC example (OceanMesh2D Example 3).  Start a viewer first:
//   oceanmeshstudio gui --port 8790 --no-browser
// then: node ecgc_screenshots.js [build|all]   (needs Playwright and Chrome)
// Data: GSHHS full-resolution level 1 shoreline, an SRTM15+ window as GeoTIFF, OceanMesh's EastCoast.nc.
const { chromium } = require(process.env.PLAYWRIGHT || 'playwright');
const SHORE = process.env.ECGC_SHORE, DEM = process.env.ECGC_DEM, NYDEM = process.env.ECGC_NYDEM;
const missing = [['ECGC_SHORE', SHORE, 'the GSHHS full-resolution level 1 shoreline (.shp)'], ['ECGC_DEM', DEM, 'an SRTM15+ window (GeoTIFF)'],
                 ['ECGC_NYDEM', NYDEM, 'the New York inset elevation model']].filter(([, v]) => !v);
if (missing.length) {
  console.error('Set these first:\n' + missing.map(([k, , what]) => `  ${k}: ${what}`).join('\n'));
  process.exit(2);
}
const CHROME = process.env.CHROME || '/usr/bin/google-chrome';
const URL = process.env.VIEWER || 'http://127.0.0.1:8790/';
const D = process.env.OUT || '/tmp/ecshots/';
const ONLY_TO = process.argv[2] || 'all';
(async () => {
  require('fs').mkdirSync(D, { recursive: true });
  const browser = await chromium.launch({ executablePath: CHROME, args: ['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: 1500, height: 900 }, reducedMotion: 'reduce' });
  const errs = []; page.on('pageerror', e => errs.push('PAGEERROR ' + e.stack)); page.on('dialog', d => { errs.push('DIALOG ' + d.message().slice(0, 100)); d.accept(); });
  const shot = async (n) => { await page.evaluate(() => { strip(); $("toast").style.display = "none"; }); await page.waitForTimeout(300); await page.screenshot({ path: D + n + '.png' }); console.log('shot', n); };
  const idle = async () => page.waitForFunction(() => $("busy").style.display === "none", null, { timeout: 900000 });
  const fit = (w, s, e, n) => page.evaluate(([w, s, e, n]) => { const a = llToMerc(w, s), b = llToMerc(e, n); fitTo([a[0], b[1], b[0], a[1]]); }, [w, s, e, n]);
  const T = () => Date.now(); let t;
  await page.addInitScript(() => { try { localStorage.setItem('look', 'glass'); } catch (e) {} });     // (without a graphics processor the viewer starts solid)
  await page.goto(URL); await page.waitForFunction(() => window.__ready === true, null, { timeout: 60000 });
  await page.evaluate(() => { $("showbase").checked = false; });
  // ---- 1. the example dialog
  await page.evaluate(() => $('pjecgc').click()); await page.waitForTimeout(2500);
  await page.fill('#excoast', SHORE);
  await page.fill('#exdem', DEM);
  await page.evaluate(() => { $('exny').checked = true; $('exny').onchange(); });
  await shot('ecgc_example');
  await page.evaluate(() => $('exok').click()); await page.waitForTimeout(1500); await idle(); await page.waitForTimeout(800);
  // finer elevation model for the New York inset (the stack puts it after SRTM15+, so it takes precedence)
  await page.evaluate(async (ny) => { const i = await addLayerPath(ny, null, 'auto'); S.nests[1].dems = [...S.nests[1].dems, +i.id]; renderNests(); staleDomain(); afterLayersChanged(); }, NYDEM);
  await idle();
  // ---- 2. nests and domain
  t = T(); await page.evaluate(async () => { await buildDomain(); }); console.log('domain', (T() - t) / 1000);
  await page.evaluate(() => { openSection('b-nests'); $('island').classList.add('min'); });
  await fit(-87, 23.5, -62, 43.5); await page.waitForTimeout(1500);
  await shot('build_nests');
  // ---- 3. size function
  t = T(); await page.evaluate(async () => { await buildEdgefx(); }); console.log('efx', (T() - t) / 1000, await page.$eval('#befxinfo', e => e.innerText.slice(0, 120)));
  await page.evaluate(() => { openSection('b-efx'); $('right').scrollTop = 0; });
  await page.waitForTimeout(1500); await shot('build_edgefx');
  await fit(-74.6, 40.25, -73.4, 41.15); await page.waitForTimeout(1500); await shot('build_edgefx_ny');
  // ---- 4. shape editor: a rotated, arced box over Chesapeake Bay
  await fit(-79.5, 35.8, -73.5, 40.4); await page.waitForTimeout(500);
  const map = await page.$eval('#map', e => { const r = e.getBoundingClientRect(); return { x: r.left, y: r.top }; });
  const p1 = await page.evaluate(() => toScreen(...llToMerc(-77.4, 39.4))), p2 = await page.evaluate(() => toScreen(...llToMerc(-75.6, 36.9)));
  await page.evaluate(() => $('nestbox').click());
  await page.mouse.move(map.x + p1[0], map.y + p1[1]); await page.mouse.down(); await page.mouse.move(map.x + p2[0], map.y + p2[1], { steps: 8 }); await page.mouse.up();
  await page.waitForTimeout(300);
  const rot = await page.evaluate(() => { const h = shapeHandles(S.shape).find(h => h.kind === 'rotate'); return toScreen(h.m[0], h.m[1]); });
  const ctr = await page.evaluate(() => toScreen(S.shape.c[0], S.shape.c[1]));
  const R = Math.hypot(rot[0] - ctr[0], rot[1] - ctr[1]);
  await page.mouse.move(map.x + rot[0], map.y + rot[1]); await page.mouse.down();
  for (let k = 1; k <= 10; k++) { const a = (90 + 2.4 * k) * Math.PI / 180; await page.mouse.move(map.x + ctr[0] + R * Math.cos(a), map.y + ctr[1] - R * Math.sin(a)); }
  await page.mouse.up(); await page.waitForTimeout(200);
  const eh = await page.evaluate(() => { const h = shapeHandles(S.shape).find(h => h.kind === 'edge' && h.i === 1); return [toScreen(h.m[0], h.m[1]), h.g.n]; });
  await page.mouse.click(map.x + eh[0][0], map.y + eh[0][1]); await page.waitForTimeout(100);
  const eh2 = await page.evaluate(() => { const h = shapeHandles(S.shape).find(h => h.kind === 'edge' && h.i === 1); return [toScreen(h.m[0], h.m[1]), h.g.n]; });
  await page.mouse.move(map.x + eh2[0][0], map.y + eh2[0][1]); await page.mouse.down();
  for (let k = 1; k <= 5; k++) await page.mouse.move(map.x + eh2[0][0] + eh2[1][0] * 7 * k, map.y + eh2[0][1] + eh2[1][1] * 7 * k);
  await page.mouse.up(); await page.waitForTimeout(300);
  // hover the rotate handle so the dial shows
  const rot2 = await page.evaluate(() => { const h = shapeHandles(S.shape).find(h => h.kind === 'rotate'); return toScreen(h.m[0], h.m[1]); });
  await page.mouse.move(map.x + rot2[0], map.y + rot2[1]); await page.mouse.down(); await page.mouse.move(map.x + rot2[0] - 2, map.y + rot2[1] - 1); await page.waitForTimeout(200);
  await shot('shape_editor');
  await page.mouse.up(); await page.keyboard.press('Escape'); await page.waitForTimeout(500);
  console.log('nests after cancel', await page.evaluate(() => S.nests.length));
  if (ONLY_TO === 'build') { console.log('ERRORS', JSON.stringify(errs).slice(0, 1500)); await browser.close(); return; }
  // ---- 5. generate
  await page.evaluate(() => openSection('b-gen'));
  t = T(); await page.click('#bgen');
  await page.waitForFunction(() => S.meta && S.meta.has_mesh && !S.build.running, null, { timeout: 1800000 }); await page.waitForTimeout(2000); await idle();
  console.log('generate', (T() - t) / 1000, await page.evaluate(() => $('meshinfo').innerText));
  await page.evaluate(() => { for (const L of S.layerGL.values()) if (['domain', 'shoreline', 'prepared', 'dem', 'edgefx', 'region'].includes(L.role)) L.visible = false; renderLayerList(); $('island').classList.remove('min'); openSection('b-gen'); });
  await fit(-87, 23.5, -62, 43.5); await page.waitForTimeout(2500); await shot('build_generated');
  // ---- 6. bathymetry and the improve stage
  await page.evaluate(() => openSection('b-next')); await page.click('#gobathy'); await page.click('#irun'); await page.waitForFunction(() => S.meta.has_depth, null, { timeout: 300000 }); await idle(); await page.waitForTimeout(800);
  await page.evaluate(() => setFill('elevation')); await page.waitForTimeout(800);
  await page.evaluate(() => { $('island').classList.add('min'); }); await fit(-87, 23.5, -62, 43.5); await page.waitForTimeout(2500); await shot('hero_topobathy');
  await fit(-74.45, 40.35, -73.55, 41.05); await page.waitForTimeout(2500); await shot('ny_topobathy');
  await page.evaluate(() => { $('island').classList.remove('min'); openSection('i-step'); }); await page.waitForFunction(() => S.dtPlaces && S.dtPlaces.version === S.meta.version, null, { timeout: 120000 }); await page.click('#stepuse'); await idle(); await page.evaluate(() => { const R = $('right'), d = $('i-step').previousElementSibling; R.scrollTop += d.getBoundingClientRect().top - R.getBoundingClientRect().top; }); await page.waitForTimeout(1500); await shot('improve_sections'); await page.fill('#dt', ''); await page.press('#dt', 'Enter'); await idle();
  // ---- hero: coarse-to-fine mesh over topobathymetry, New Jersey to Long Island
  await page.evaluate(() => { for (const L of S.layerGL.values()) if (L.role === 'dem') L.visible = true; renderLayerList(); $('island').classList.add('min'); });
  await page.keyboard.press('i'); await page.waitForTimeout(400);
  await fit(-77.6, 36.4, -71.0, 41.6); await page.waitForTimeout(3000); await shot('hero');
  await page.keyboard.press('i'); await page.evaluate(() => { for (const L of S.layerGL.values()) if (L.role === 'dem') L.visible = false; renderLayerList(); $('island').classList.remove('min'); }); await page.waitForTimeout(400);
  // ---- 7. walkthrough: review one change, then keep the obvious ones automatically
  await page.evaluate(() => { setStage(2); openSection('i-walk'); $('walkautokeep').value = '0'; setFill('quality'); });
  await page.keyboard.press('n'); await page.waitForTimeout(2000);
  await shot('walk_area');
  for (let i = 0; i < 6; i++) {
    const res = await page.evaluate(async () => await walkImprove());
    if (res === 'review') { await page.waitForTimeout(1200); await shot('walk_review'); break; }
    console.log('area', i, res);
  }
  await page.evaluate(async () => { if (S.walkPreview) await walkKeep(true); });
  await page.evaluate(() => { $('walkautokeep').value = '0.3'; $('walkbatchskip').checked = true; window.__run = walkBatch(); });
  await page.waitForTimeout(150000); await page.keyboard.press('Escape'); await page.evaluate(() => window.__run); await idle(); await page.waitForTimeout(1000);
  console.log('batch', await page.$eval('#walkbatchinfo', e => e.innerText.slice(0, 900))); console.log('badge', await page.$eval('#tbready', e => e.innerText));
  await shot('walk_auto');
  console.log('ERRORS', JSON.stringify(errs).slice(0, 1500)); await browser.close();
})();
