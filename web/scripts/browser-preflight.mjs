import assert from 'node:assert/strict';
import {writeFile} from 'node:fs/promises';
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';

export async function checkTarget(origin, target, release) {
  async function json(path, body) {
    const url = new URL(path, origin);
    const response = await fetch(url, {
      signal: AbortSignal.timeout(15000),
      ...(body && {method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify(body)}),
    });
    assert.equal(response.status, 200, target + ' prerequisite ' + url.pathname + ' returned ' + response.status);
    return response.json();
  }
  const meta = await json('/api/v2/release');
  const ready = await json('/readyz');
  assert.equal(ready.ok, true, 'Server unavailable');
  assert.equal(ready.release_id, meta.release_id, 'Readiness and API release IDs differ');
  if (target === 'synthetic') {
    assert.equal(meta.release_id, 'SYNTHETIC-CI-ONLY', 'Expected the isolated synthetic fixture');
    assert.equal(meta.staging, true);
    const id = 'ZmSYNTHETIC0';
    const result = await json('/api/v2/availability', {
      identifiers: [id], datasets: ['chote_rna'], release_id: meta.release_id,
    });
    assert.equal(result.release_id, meta.release_id);
    const [seed] = result.evidence.results;
    assert.deepEqual(seed.seed_genes, [id]);
    assert.equal(seed.status, 'resolved');
    assert.deepEqual(seed.points.map(({dataset_id, effect, m, bs}) => [dataset_id, effect, m, bs]), [['chote_rna', 1, 2, 4]]);
  } else {
    assert.equal(target, 'prepared');
    assert.equal(meta.prepared_reference, true, 'Expected a prepared reference with homology data');
    if (release) assert.equal(meta.release_id, release, 'Wrong prepared release');
    assert.ok(meta.annotation_index >= 3 && meta.plot_label_revision, 'Prepared annotation or plot-label catalogue missing');
    assert.equal(meta.annotation_catalogue?.display_priority[0], 'Weissmann 2021', 'Prepared annotation priority differs');
    const histone = 'Zm00001d021422';
    const family = await json('/api/v2/homology/alignment?' + new URLSearchParams({gene: histone, release_id: meta.release_id}));
    assert.equal(family.release_id, meta.release_id);
    assert.ok(family.alignment_state === 'available' && family.rows.some(row => row.gene === histone && row.aligned),
      'Required histone alignment missing for ' + histone);
  }
  return {target, release_id: meta.release_id};
}

export default async function setup(config) {
  const project = config.projects[0];
  const identity = await checkTarget(project.use.baseURL, project.name, process.env.WIMP_EXPECT_RELEASE);
  if (process.env.WIMP_BROWSER_REPORT_DIR) {
    await writeFile(join(process.env.WIMP_BROWSER_REPORT_DIR, 'identity.json'), JSON.stringify(identity) + '\n');
  }
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  const [target, origin, release] = process.argv.slice(2);
  await checkTarget(origin, target, release);
}
