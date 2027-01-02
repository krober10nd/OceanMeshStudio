// oceanmeshstudio/data/harbor.om2c: the sample harbor's project, as the viewer saves it, without what belongs to one computer or moment.
// node docs/tools/sample_project.js http://127.0.0.1:8765/ oceanmeshstudio/data/harbor.om2c   (a viewer with an empty cache and home folder)
const { chromium } = require(process.env.PLAYWRIGHT || 'playwright'), fs = require('fs'), os = require('os'), path = require('path');
(async () => {
  const [url, out] = process.argv.slice(2), browser = await chromium.launch({ executablePath: process.env.CHROME || '/usr/bin/google-chrome', args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: 1400, height: 800 } }); page.on('dialog', d => d.accept());
  await page.goto(url); await page.waitForFunction(() => window.__ready === true); await page.click('#startsample'); await page.waitForFunction(() => S.tour, null, { timeout: 60000 }); await page.waitForTimeout(500);
  const tmp = path.join(fs.mkdtempSync(path.join(os.tmpdir(), 'sample')), 'harbor.om2c');
  const r = await page.evaluate(async (p) => { endTour(); return saveProjectTo(p, true); }, tmp); if (!r || !r.ok) throw new Error(r && r.message); await browser.close();
  const d = JSON.parse(fs.readFileSync(tmp, 'utf8')); for (const k of ['commit', 'saved']) delete d[k]; d.software = 'OceanMeshStudio';
  for (const L of d.layers) if (L.path) { L.path_rel = path.basename(L.path); delete L.path; }
  fs.writeFileSync(out, JSON.stringify(d, null, 1) + '\n'); console.log(fs.statSync(out).size, 'bytes', Object.keys(d).join(' '));
})();
