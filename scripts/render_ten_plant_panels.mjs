/** Export the ten-plant manuscript panels through a running prepared Explorer. */
import {deepStrictEqual, ok} from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath} from 'node:url';
import {parseArgs} from 'node:util';

const evidence = fileURLToPath(new URL('../docs/evidence/ten-plant-manuscript/', import.meta.url));
const panels = [
  {name: 'petc.svg', genes: ['SEVIR.1G016600'], plot: 'dots'},
  {name: 'john-abundances.svg', genes: ['SEVIR.4G143500', 'SEVIR.3G276100'], plot: 'abundance_dots'},
  {name: 'majeran-ndhh.svg', genes: ['ZemaCp092'], plot: 'dots'},
];
const digest = bytes => createHash('sha256').update(bytes).digest('hex');

function panelMarks(xml) {
  const doc = new DOMParser().parseFromString(xml, 'image/svg+xml');
  if (doc.documentElement.localName !== 'svg' || doc.querySelector('parsererror')) throw Error('Invalid SVG export');
  const metadata = doc.querySelector('metadata');
  if (!metadata) throw Error('SVG selection metadata is missing');
  const measurements = [...doc.querySelectorAll('[data-measurement]')].map(e => e.getAttribute('data-measurement')).sort();
  const observations = [...doc.querySelectorAll('[data-observation]')].map(e => [
    e.getAttribute('data-observation'), e.getAttribute('data-contributes-to-summary'),
  ]).sort(([x], [y]) => x.localeCompare(y));
  if (!measurements.length && !observations.length) throw Error('SVG has no manuscript markers');
  return {selection: JSON.parse(metadata.textContent), measurements, observations};
}

function panelUrl(origin, genes) {
  const url = new URL('/', origin);
  url.searchParams.set('genes', genes.join(','));
  return url;
}

async function exportPlot(page, origin, panel, original, filename, releaseId) {
  const expected = await page.evaluate(panelMarks, original.toString('utf8'));
  if (releaseId) expected.selection.release_id = releaseId;
  const url = panelUrl(origin, panel.genes);
  if (expected.selection.selection_mode === 'explicit') {
    url.searchParams.set('selection', JSON.stringify({selection_provenance: expected.selection, release_id: expected.selection.release_id}));
  }
  await page.goto(url.href);
  await page.locator('#panels:not([aria-busy="true"]) .panel > svg').first().waitFor();
  await page.locator('#plot-tab-' + panel.plot).click();
  const marker = panel.plot === 'abundance_dots' ? '[data-measurement]' : '[data-observation]';
  await page.locator('#panels:not([aria-busy="true"]) ' + marker).first().waitFor();
  await page.locator('#download-figure').click();
  const download = page.waitForEvent('download');
  await page.locator('[data-format="svg"]').click();
  await (await download).saveAs(filename);
  const actual = await page.evaluate(panelMarks, await readFile(filename, 'utf8'));
  deepStrictEqual(actual, expected, panel.name + ' selection or measurement/contributor markers differ');
  return actual;
}

async function exportAlignment(page, origin, ortholog, filename) {
  const url = panelUrl(origin, [ortholog.gene_id]);
  await page.goto(url.href);
  await page.locator('#plot-tab-homologs').click();
  const group = ortholog.group_id.split(':')[1];
  const section = page.locator('.homolog-workspace[data-orthogroup="' + group + '"]');
  await section.locator('.msa-viewer [data-testid="msa_canvas"] canvas').first().waitFor();
  const anchorIds = await section.getByLabel('Anchor', {exact: true}).locator('option').evaluateAll(
    options => options.map(option => option.textContent),
  );
  for (const gene of [ortholog.gene_id, ortholog.related_gene_id]) ok(anchorIds.includes(gene), 'Missing alignment member ' + gene);
  const anchor = await section.getByLabel('Anchor', {exact: true}).evaluate(select => select.selectedOptions[0].textContent);
  deepStrictEqual(anchor, ortholog.gene_id, 'Unexpected alignment anchor');
  const range = section.locator('.msa-range');
  await range.filter({hasText: /Columns? \d+/}).waitFor();
  const columns = await range.innerText();
  await page.evaluate(() => document.fonts.ready);
  const clip = await section.evaluate(async section => {
    await new Promise(done => requestAnimationFrame(() => requestAnimationFrame(done)));
    const bar = section.querySelector('.msa-toolbar').getBoundingClientRect();
    const guide = section.querySelector('.msa-guide').getBoundingClientRect();
    const left = Math.floor(Math.min(bar.left, guide.left) + scrollX), top = Math.floor(bar.top + scrollY);
    return {x: left, y: top, width: Math.ceil(Math.max(bar.right, guide.right) + scrollX) - left,
      height: Math.ceil(guide.bottom + scrollY) - top};
  });
  await page.screenshot({path: filename, clip, fullPage: true, animations: 'disabled'});
  return {gene_id: ortholog.gene_id, related_gene_id: ortholog.related_gene_id, orthogroup: group, anchors: anchorIds, columns, clip};
}

async function main() {
  const {values} = parseArgs({options: {origin: {type: 'string'}, output: {type: 'string'}, manifest: {type: 'string'}, 'manifest-sha256': {type: 'string'}, help: {type: 'boolean', short: 'h'}}});
  const usage = 'Usage: node scripts/render_ten_plant_panels.mjs --origin http://127.0.0.1:8022 --output NEW_DIRECTORY';
  if (values.help) { console.log(usage); return; }
  if (!values.origin || !values.output) throw Error(usage);
  const origin = new URL(values.origin);
  ok(['http:', 'https:'].includes(origin.protocol) && ['127.0.0.1', 'localhost', '[::1]'].includes(origin.hostname)
     && origin.href === origin.origin + '/', 'Supply a loopback HTTP(S) origin');
  const {chromium} = await import('../web/node_modules/playwright/index.mjs');
  const panelValues = JSON.parse(await readFile(join(evidence, 'panel-values.json'), 'utf8'));
  const run = JSON.parse(await readFile(join(evidence, 'run.json'), 'utf8'));
  const output = resolve(values.output);
  await mkdir(dirname(output), {recursive: true});
  await mkdir(output);
  const browser = await chromium.launch();
  try {
    const page = await browser.newPage({viewport: {width: 1440, height: 1000}, deviceScaleFactor: 1});
    const response = await page.request.get(new URL('/api/v2/release', origin).href);
    ok(response.ok(), 'Release metadata HTTP ' + response.status());
    const metadata = await response.json();
    let expectedRelease = panelValues.release_id;
    let expectedFiles = panelValues.archive_files;
    if (values.manifest || values['manifest-sha256']) {
      ok(values.manifest && values['manifest-sha256'], 'Supply both manifest and its expected SHA-256');
      const bytes = await readFile(values.manifest);
      deepStrictEqual(digest(bytes), values['manifest-sha256'], 'Candidate manifest digest');
      const manifest = JSON.parse(bytes);
      expectedRelease = manifest.release_id;
      expectedFiles = manifest.files;
    }
    deepStrictEqual(metadata.release_id, expectedRelease);
    for (const [file, sha] of Object.entries(expectedFiles)) deepStrictEqual(metadata.files[file], sha, file);
    const files = {};
    for (const name of [...panels.map(p => p.name), 'og0017354.png']) {
      const original = await readFile(join(evidence, 'panels', name));
      const receipt = run.evidence_files['rendered-panels/' + name];
      deepStrictEqual({bytes: original.length, sha256: digest(original)}, receipt, 'Archived panel ' + name);
      const filename = join(output, name);
      const panel = panels.find(p => p.name === name);
      const checked = panel ? await exportPlot(page, origin, panel, original, filename, expectedRelease)
        : await exportAlignment(page, origin, panelValues.ortholog, filename);
      const fresh = await readFile(filename);
      const sha = digest(fresh);
      files[name] = {checked, bytes: fresh.length, sha256: sha, matches_original_bytes: sha === receipt.sha256};
    }
    const report = {release_id: metadata.release_id, origin: origin.origin, browser: browser.version(), files, passed: true};
    await writeFile(join(output, 'render.json'), JSON.stringify(report, null, 2) + '\n', {flag: 'wx'});
    console.log('Verified exported panel markers and alignment in ' + output);
  } finally {
    await browser.close();
  }
}
await main();
