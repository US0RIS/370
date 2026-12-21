// Playwright smoke test for the UI (Node; chromium is preinstalled with the global playwright package).
// Usage: node tests/ui/smoke.mjs <base_url> <screenshot_dir> [--fixture]
// Exit code 0 = pass. Prints one JSON line with the checks.
import { createRequire } from 'module';
const require = createRequire(import.meta.url);
let pw;
try { pw = require('playwright'); } catch { pw = require(require('child_process').execSync('npm root -g').toString().trim() + '/playwright'); }

const base = process.argv[2] || 'http://127.0.0.1:8370';
const outDir = process.argv[3] || 'tests/ui/screenshots';
const fixture = process.argv.includes('--fixture');
const fs = require('fs'); fs.mkdirSync(outDir, { recursive: true });
const checks = {}; const errors = [];
const ok = (k, v) => { checks[k] = !!v; if (!v) errors.push(k); };

const browser = await pw.chromium.launch();
const page = await browser.newPage({ viewport: { width: 1600, height: 950 }, deviceScaleFactor: 1 });
const consoleErrors = [];
page.on('console', (m) => { if (m.type() === 'error') consoleErrors.push(m.text()); });
page.on('pageerror', (e) => consoleErrors.push(String(e)));
try {
  await page.goto(base, { waitUntil: 'load' });
  await page.waitForFunction(() => document.body.dataset.ready, null, { timeout: 60000 });
  ok('ready', await page.evaluate(() => document.body.dataset.ready === '1'));
  await page.waitForTimeout(2500); // tiles / geojson rendering
  ok('map_canvas', await page.locator('#map canvas').count() > 0);
  ok('layer_list', await page.locator('.layer').count() >= 10);
  ok('arcs_loaded', await page.evaluate(() => !!window.__mh370.loaded.bto_arcs));
  if (fixture) ok('fixture_banner_visible', await page.locator('#fixture-banner').isVisible());
  await page.screenshot({ path: `${outDir}/01_initial.png` });

  // toggle layers: debris on, confirmed coverage off then on, search gaps on
  for (const id of ['debris', 'search_gaps', 'cov_nominal']) await page.locator(`.layer[data-id="${id}"] input[type=checkbox]`).check();
  await page.locator('.layer[data-id="cov_confirmed"] input[type=checkbox]').uncheck();
  await page.waitForTimeout(800);
  ok('toggle_hidden', await page.evaluate(() => window.__mh370 && document.querySelector('.layer[data-id="cov_confirmed"] input').checked === false));
  await page.locator('.layer[data-id="cov_confirmed"] input[type=checkbox]').check();
  await page.locator('.layer[data-id="cov_traced"] input[type=range]').fill('40');
  await page.waitForTimeout(1500);
  await page.screenshot({ path: `${outDir}/02_layers_toggled.png` });

  // zoom to search area + density
  if (fixture) {
    await page.locator('.layer[data-id="density"] input[type=checkbox]').check();
    await page.waitForTimeout(1500);
  }
  // measuring tool
  await page.click('#btn-measure');
  const box = await page.locator('#map').boundingBox();
  await page.mouse.click(box.x + 500, box.y + 300); await page.mouse.click(box.x + 700, box.y + 500);
  await page.waitForTimeout(300);
  ok('measure', /km/.test(await page.locator('#measure-out').textContent()));
  await page.keyboard.press('Escape'); await page.click('#btn-measure'); await page.keyboard.press('Escape');

  if (fixture) {
    // open a trajectory via the inspector API path used by map clicks
    await page.waitForFunction(() => window.__mh370.runId, null, { timeout: 15000 });
    const tid = await page.evaluate(async () => {
      const r = await fetch(`/api/runs/${window.__mh370.runId}/trajectories.geojson`).then((x) => x.json());
      return r.features[0].properties.traj_id;
    });
    // click on the trajectory on the map: find its pixel position from the map instance
    const clicked = await page.evaluate(async (tid) => {
      const r = await fetch(`/api/runs/${window.__mh370.runId}/trajectories.geojson`).then((x) => x.json());
      const f = r.features.find((x) => x.properties.traj_id === tid);
      return f.geometry.coordinates[Math.floor(f.geometry.coordinates.length * 0.6)];
    }, tid);
    const px = await page.evaluate((c) => { const m = document.querySelector('#map'); return window.__mh370_map ? window.__mh370_map.project(c) : null; }, clicked);
    if (px) await page.mouse.click(box.x + px.x, box.y + px.y);
    await page.waitForTimeout(800);
    let opened = await page.locator('#traj-body').isVisible();
    if (!opened) { // fallback: open by id through the same code path as a map click
      await page.evaluate((tid) => window.__mh370_open(tid), tid);
      await page.waitForTimeout(1200);
      opened = await page.locator('#traj-body').isVisible();
    }
    ok('trajectory_opened', opened);
    ok('traj_plots', await page.locator('#traj-plots .uplot').count() >= 6);
    await page.locator('#tl-slider').fill('600');
    await page.waitForTimeout(400);
    ok('playhead_time', /\d\d:\d\d:\d\d/.test(await page.locator('#tl-time').textContent()));
    await page.screenshot({ path: `${outDir}/03_trajectory.png` });
    await page.evaluate(() => { const t = document.getElementById('tab-traj'); t.scrollTop = t.scrollHeight; });
    await page.waitForTimeout(300);
    await page.screenshot({ path: `${outDir}/03b_trajectory_plots.png` });
    await page.click('#tl-play'); await page.waitForTimeout(1200); await page.click('#tl-play');
    await page.click('.tabs button[data-tab="run"]');
    await page.waitForTimeout(1500);
    ok('run_plots', await page.locator('#run-plots .uplot').count() >= 3);
    await page.screenshot({ path: `${outDir}/04_run_diagnostics.png` });
    await page.click('.tabs button[data-tab="events"]');
    await page.waitForTimeout(1500);
    ok('live_events', await page.locator('#event-log li').count() > 0);
    await page.click('#btn-config');
    await page.waitForTimeout(800);
    ok('config_form', await page.locator('#cfg-form fieldset').count() >= 3);
    await page.click('#cfg-validate'); await page.waitForTimeout(500);
    await page.screenshot({ path: `${outDir}/05_config.png` });
    await page.keyboard.press('Escape');
  }
} catch (e) {
  errors.push('exception: ' + e.message);
  await page.screenshot({ path: `${outDir}/99_failure.png` }).catch(() => {});
}
const relevantConsole = consoleErrors.filter((t) => !/favicon/.test(t));
ok('no_console_errors', relevantConsole.length === 0);
console.log(JSON.stringify({ checks, errors, console: relevantConsole.slice(0, 10) }));
await browser.close();
process.exit(errors.length ? 1 : 0);
