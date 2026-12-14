import { chromium } from 'playwright';
import { readdir, rename, unlink, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { createHash } from 'node:crypto';
import { gzipSync } from 'node:zlib';
import assert from 'node:assert/strict';
import landingGenes from '../../config/landing-genes.json' with { type: 'json' };

const [base, site] = process.argv.slice(2);
const metadata = await (await fetch(base + '/api/v2/release')).json();
if (!metadata.prepared_reference) throw Error('Expected prepared release');
const identifiers = landingGenes.map(gene => gene.gene_id);
const browser = await chromium.launch();
try {
  const page = await browser.newPage();
  // Cache the unfiltered response used to draw this exact HTML.
  let queryResponse;
  page.context().on('response', response => {
    if (response.url() === new URL('/api/v2/query', base).href && response.request().method() === 'POST')
      queryResponse = response;
  });
  await page.goto(base);
  if (await page.locator('#prep-release').count())
    throw Error('Bake from the fresh frontend build');
  await page.waitForFunction(count =>
    document.querySelector('#status').textContent.startsWith(`${count} of ${count} requests resolved`), identifiers.length);
  assert.ok(queryResponse?.ok(), 'Landing view must render from a successful query');
  const request = queryResponse.request().postDataJSON();
  assert.equal(request.release_id, metadata.release_id);
  assert.deepEqual(request.identifiers, identifiers);
  assert.deepEqual(await page.locator('#panels .gene-label').allTextContents(), identifiers);
  assert.deepEqual(await page.locator('#panels .gene-annotation').allTextContents(), landingGenes.map(gene => gene.label));
  const body=await queryResponse.body();
  const payload=JSON.parse(body);
  assert.deepEqual(payload.selection_provenance, {
    release_id:metadata.release_id, selection_revision:metadata.selection_revision??null,
    selection_mode:'explicit', datasets:metadata.datasets.map(d=>d.dataset_id).sort()
  });
  assert.equal(payload.plot_label_revision,metadata.plot_label_revision);
  if(metadata.annotation_index>=3){
    const {comparison_hits,comparison_family_members,comparison_family_anchors}=payload;
    assert.ok([comparison_hits,comparison_family_members,comparison_family_anchors].every(Array.isArray), 'Landing query must include reference hits, member coverage and family label candidates');
  }
  if(metadata.evidence_policy==='december-8020'){
    assert.ok(metadata.contributor_policy_revision, 'Missing scientific contributor policy revision');
    assert.equal(payload.contributor_policy_revision,metadata.contributor_policy_revision);
    const counts=selector=>page.locator(selector).evaluateAll(nodes=>nodes.map(node=>node.getAttribute('data-n')));
    const stats=await counts('.p-value');
    assert.equal(stats.length,identifiers.length,'Expected one dataset test per landing row');
    assert.deepEqual(stats,await counts('.summary-point'));
  }
  if(metadata.selection_revision==='2026-12-05-all-public'){
    assert.deepEqual([...metadata.default_datasets].sort(),metadata.datasets.map(d=>d.dataset_id).sort());
  }
  const compressed = gzipSync(body);
  const bundle = '/landing-' + createHash('sha256').update(compressed).digest('hex').slice(0, 16) + '.json.gz';
  const serializeLanding = async (config) => page.evaluate((config) => {
    const copy = document.documentElement.cloneNode(true);
    for (const id of [
      'species-options',
      'dataset-options',
      'gene-suggestions',
    ])
      copy.querySelector('#' + id).replaceChildren();
    for (const tab of copy.querySelectorAll('#plot-tabs [role="tab"]')) tab.disabled = true;
    const head = copy.querySelector('head');
    const bootstrap = document.createElement('script');
    bootstrap.textContent = 'if(new URLSearchParams(location.search).has("genes"))document.documentElement.classList.add("custom-query")';
    const style = document.createElement('style');
    style.textContent = '.custom-query #results{visibility:hidden}';
    const charset = head.querySelector('meta[charset]');
    if (charset) charset.after(bootstrap, style);
    else head.prepend(bootstrap, style);
    const metadata = document.createElement('script');
    metadata.type = 'application/json';
    metadata.id = 'prep-release';
    metadata.textContent = config;
    head.append(metadata);
    return '<!DOCTYPE html>' + copy.outerHTML;
  }, config);
  const { annotation_index, prepared_reference, release_id, species, datasets, dataset_groups } =
    metadata;
  const config = JSON.stringify({
    metadata: {
      annotation_index, prepared_reference, mapping_release: metadata.annotation_catalogue?.versions?.mapping_release,
      release_id,
      selection_revision: metadata.selection_revision,
      plot_label_revision: metadata.plot_label_revision,
      contributor_policy_revision: metadata.contributor_policy_revision,
      species,
      datasets,
      dataset_groups,
    },
    identifiers,
    bundle,
  }).replaceAll('<', '\\u003c');
  const html = await serializeLanding(config);
  await writeFile(join(site, bundle), compressed);
  await writeFile(join(site, '.landing-index.tmp'), html);
  await rename(join(site, '.landing-index.tmp'), join(site, 'index.html'));
  for (const file of await readdir(site)) {
    if (/^landing-[a-f0-9]{16}\.json\.gz$/.test(file) && '/' + file !== bundle)
      await unlink(join(site, file));
  }
  console.log('Cached', identifiers.join(', '), compressed.byteLength, 'bytes');
} finally {
  await browser.close();
}
