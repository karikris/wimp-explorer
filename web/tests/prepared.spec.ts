import { expect, test } from '@playwright/test';
import {gzipSync,gunzipSync} from 'node:zlib';
import landingGenes from '../../config/landing-genes.json' with {type:'json'};


test('prepared scientific examples in the repository agree with both maize identifier searches', {tag: '@prepared'}, async ({request}) => {
  type Point = {dataset_id: string, observation_id: string, effect: number, m: number, bs: number};
  type Result = {input: string, status: string, points: Point[], translation_effects: Point[]};
  const v4 = ['Zm00001d046170', 'Zm00001d016134', 'Zm00001d053432'];
  const v5 = ['Zm00001eb383680', 'Zm00001eb238370', 'Zm00001eb204410'];
  const searches = await Promise.all([v4, v5].map(async identifiers => {
    const response = await request.post('/api/v2/evidence', {
      data: {identifiers, species: ['Zm'], datasets: ['chote_rna', 'chote_ribo', 'friso'], related: false},
    });
    expect(response.ok()).toBe(true);
    const results: Result[] = (await response.json()).results;
    return identifiers.map(id => {
      const result = results.find(row => row.input === id);
      expect(result?.status, id).toBe('resolved');
      return result!;
    });
  }));
  for (const [i, result] of searches[0].entries()) {
    expect(searches[1][i].points).toEqual(result.points);
    expect(searches[1][i].translation_effects).toEqual(result.translation_effects);
  }
  const [pep1, ris1, ris2] = searches[0];
  const point = (result: Result, dataset: string) => {
    const matches = result.points.filter(p => p.dataset_id === dataset);
    expect(matches, result.input + ' ' + dataset).toHaveLength(1);
    return matches[0];
  };
  const effect = (value: number) => value.toFixed(2).replace('-', '−');
  const rna = effect(point(pep1, 'chote_rna').effect);
  expect(rna).toBe('−2.76');
  expect(effect(point(pep1, 'chote_ribo').effect)).toBe('−5.07');
  expect(effect(pep1.translation_effects[0].effect)).toBe('−2.46');
  const footprint = effect(point(pep1, 'chote_ribo').effect);
  expect(pep1.translation_effects).toHaveLength(1);
  const efficiency = effect(pep1.translation_effects[0].effect);
  const group = point(ris1, 'friso');
  expect(point(ris2, 'friso')).toMatchObject({observation_id: group.observation_id, m: group.m, bs: group.bs, effect: group.effect});
  const fs=await import('node:fs/promises');
  const read=async(path:string)=>(await fs.readFile(new URL(path,import.meta.url),'utf8')).replace(/[*\x60]/g,'').replace(/\s+/g,' ');
  const sourceDoc=await read('../../docs/datasets.md');
  expect(sourceDoc).toContain('fitted RNA effect is ' + rna + ', the footprint effect ' + footprint + ' and the XTAIL estimate of translation efficiency ' + efficiency);
  expect(sourceDoc).toContain(group.m.toFixed(2) + ' in M and ' + group.bs.toFixed(2) + ' in BS');
  expect(sourceDoc).toContain('ris1 (' + effect(point(ris1,'chote_rna').effect) + ') and ris2 (' + effect(point(ris2,'chote_rna').effect) + ')');
  const genesDoc=await read('../../docs/identifiers-and-orthology.md');
  expect(genesDoc).toContain(v4[0] + ' (v4) and ' + v5[0] + ' (v5)');
  expect(genesDoc).toContain('fitted log₂ (BS/M) of ' + rna);

});

test('plant bulk controls count available loci, including unchecked loci, as the query changes', {tag: '@prepared'}, async ({page}) => {
  await page.goto('/?genes=Zm00001d031850');
  await expect(page.locator('#status')).toContainText('1 of 1');
  await page.locator('#family-overlay').check();
  const menu = page.locator('#details-menu');
  const maize = page.locator('#species-options [data-key="loci:Zm"]');
  const count = maize.locator('summary .selection-count');
  await menu.locator(':scope > summary').click();
  await expect(count).toBeVisible();
  await expect(count).toHaveText('2 of 2 selected');
  await maize.locator('summary').click();
  await expect(maize.locator('input')).toHaveCount(2);
  await maize.getByRole('checkbox').last().uncheck();
  await expect(count).toHaveText('1 of 2 selected');
  await maize.getByRole('button', {name:/^Clear /}).click();
  await expect(count).toHaveText('0 of 2 selected');
  await expect(maize.locator('input:checked')).toHaveCount(0);
  await expect(page.locator('.point[data-species="Zm"]')).toHaveCount(0);
  await maize.getByRole('checkbox').first().check();
  await expect(count).toHaveText('1 of 2 selected');
  await expect(maize.locator('input:checked')).toHaveCount(1);
  await maize.getByRole('button', {name:/^Select all /}).click();
  await expect(count).toHaveText('2 of 2 selected');
  await expect(maize.locator('input:checked')).toHaveCount(2);
  await expect(page.locator('.point[data-species="Zm"]').first()).toBeVisible();

  await page.locator('#identifiers').fill('Zm00001d019454');
  await page.locator('#search button[type="submit"]').click();
  await expect(maize.locator('label')).toHaveCount(1);
  await expect(maize.locator('label')).toContainText(/Zm00001d019454.*query/i);
  await expect(maize.locator('.bulk')).toHaveCount(0);
  await expect(count).toHaveText('1 of 1 selected');
  const single = maize.locator('input');
  await single.uncheck();
  await expect(count).toHaveText('0 of 1 selected');
  await expect(page.locator('.point[data-species="Zm"]')).toHaveCount(0);
  await single.check();
  await expect(count).toHaveText('1 of 1 selected');
  await expect(page.locator('.point[data-species="Zm"]').first()).toBeVisible();
});

test('the default plot is in the document before scripts run', {tag: '@prepared'}, async ({
  page, request,
}) => {
  const html = await (await request.get('/')).text();
  const cached = await page.evaluate(source => {
    const doc = new DOMParser().parseFromString(source, 'text/html');
    const {metadata, identifiers} = JSON.parse(doc.querySelector('#prep-release')!.textContent!);
    return {
      selected: metadata.datasets.filter((d: {default_selected: boolean}) => d.default_selected).map((d: {dataset_id: string}) => d.dataset_id).sort(),
      revision: metadata.selection_revision,
      count: doc.querySelector('#dataset-selection-count')!.textContent,
      tabs: [...doc.querySelectorAll('#plot-tabs [role="tab"]:not([hidden])')].map(tab=>tab.id),
      selectedTab: doc.querySelector('#plot-tabs [aria-selected="true"]')?.id,
      panel: doc.querySelector('[role="tabpanel"]:not([hidden])')?.getAttribute('aria-labelledby'),
      identifiers,
      search: doc.querySelector('textarea')!.value,
      loci: [...doc.querySelectorAll('.gene-label')].map(node=>node.textContent),
      names: [...doc.querySelectorAll('.gene-annotation')].map(node=>node.textContent),
      points: [...doc.querySelectorAll<SVGElement>('.point')].map(({dataset})=>[dataset.query,dataset.observation,Number(dataset.effect)]),
      summaries: [...doc.querySelectorAll<SVGElement>('.summary-point')].map(({dataset})=>({n:Number(dataset.n),mean:Number(dataset.mean),se:Number(dataset.se)})),
    };
  }, html);
  const meta = await (await request.get('/api/v2/release')).json();
  const loci=landingGenes.map(g=>g.gene_id);
  expect(cached.search).toBe('PEPC, RBCS, PetC');
  expect(cached.names).toEqual(['PEPC','RBCS','PetC']);
  expect(cached.loci).toEqual(loci);
  expect(cached.identifiers).toEqual(loci);
  expect(cached.selected).toEqual([...meta.default_datasets].sort());
  expect(cached.tabs).toEqual(['plot-tab-dots','plot-tab-heatmap','plot-tab-abundance_dots','plot-tab-homologs']);
  expect(cached.selectedTab).toBe('plot-tab-dots');
  expect(cached.panel).toBe(cached.selectedTab);
  expect(cached.revision).toBe(meta.selection_revision);
  const supportedDatasets=new Set<string>();
  expect(cached.summaries).toHaveLength(loci.length);
  for(const [i,locus] of loci.entries()){
    const {results:[result]}=await (await request.post('/api/v2/evidence',{data:{identifiers:[locus],release_id:meta.release_id}})).json();
    const points=cached.points.filter(([id])=>id===locus).map(([,id,effect])=>[id,effect]);
    expect(points.sort()).toEqual(result.points.filter((p:any)=>p.effect_display_eligible!==false && Number.isFinite(p.effect)).map((p:any)=>[p.observation_id,p.effect]).sort());
    for(const p of result.points)if(p.effect_display_eligible!==false && Number.isFinite(p.effect))supportedDatasets.add(p.dataset_id);
    expect(cached.summaries[i].n).toBe(result.summary.n);
    expect(cached.summaries[i].mean).toBeCloseTo(result.summary.mean,12);
    expect(cached.summaries[i].se).toBeCloseTo(result.summary.se,12);
  }
  expect(cached.count).toBe(supportedDatasets.size+' out of '+meta.datasets.length+' Datasets selected');
});

test('landing selections survive Explore and release only the edited gene', {tag: '@prepared'},async({page,context})=>{
  const queries:string[][]=[];
  context.on('request',r=>{if(r.method()==='POST' && new URL(r.url()).pathname==='/api/v2/query')queries.push(r.postDataJSON().identifiers);});
  const input=page.locator('#identifiers'), explore=page.getByRole('button',{name:'Explore',exact:true});
  const labels=page.locator('#panels .gene-label'), names=page.locator('#panels .gene-annotation');
  await page.goto('/');
  await expect(page.locator('#plot-tab-dots')).toBeEnabled();
  await expect(input).toHaveValue('PEPC, RBCS, PetC');
  const marks=()=>page.locator('.point').evaluateAll(nodes=>nodes.map(n=>[n.getAttribute('data-query'),n.getAttribute('data-observation')]));
  const before=await marks();
  await explore.click();
  await expect(page.locator('#status')).toContainText('3 of 3');
  await expect(names).toHaveText(['PEPC','RBCS','PetC']);
  expect(await marks()).toEqual(before);
  await page.locator('.point[data-query="'+landingGenes[1].gene_id+'"][data-dataset="nix2026_ribaq_ml"]').focus();
  await expect(page.getByRole('tooltip')).toContainText('Ribulose bisphosphate carboxylase small subunit, chloroplastic');
  await page.keyboard.press('Escape');
  await page.locator('#plot-tab-homologs').click();
  await expect(page.getByLabel('Query',{exact:true}).locator('option')).toHaveText(['PEPC','RBCS','PetC']);
  await page.locator('#plot-tab-dots').click();
  expect(queries).toEqual([]);

  // Re-enter just RBCS. It now goes through the ordinary ambiguous-name resolver.
  await input.focus();
  await input.evaluate((node:HTMLTextAreaElement)=>{
    const start=node.value.indexOf('RBCS');
    node.setSelectionRange(start,start+4);
  });
  await page.keyboard.insertText('RBCS');
  await explore.click();
  await expect(page.locator('#status')).toContainText('2 of 3');
  await expect(names).toHaveText(['PEPC','PetC']);
  expect(queries).toEqual([['RBCS']]);
  const alternate='SEVIR.3G276200';
  await page.locator('#resolution button[data-selection-id="'+alternate+'"]').click();
  await expect(input).toHaveValue('PEPC, '+alternate+', PetC');
  await expect(labels).toHaveText([landingGenes[0].gene_id,alternate,landingGenes[2].gene_id]);
  await expect(page.locator('.point[data-query="'+alternate+'"]').first()).toBeVisible();
  await expect(page.locator('.point[data-query="'+landingGenes[1].gene_id+'"]')).toHaveCount(0);

  await page.goto('/?genes=PetC');
  await expect(input).toHaveValue('PetC');
  await expect(page.locator('#resolution')).toContainText('choose a locus');
});

test('one locus exposes its core family and filters locally and averages each visible observation', {tag: '@prepared'}, async ({
  page,
  context,
}) => {
  const gene = 'Zm00001d031850';
  const posts: string[] = [];
  context.on('request', (r) => {
    if (r.method() === 'POST' && r.url().includes('/api/')) posts.push(r.url());
  });
  await page.goto('/?genes=' + gene);
  const diamond = page.locator('.summary-point');
  await expect(diamond).toHaveCount(1);
  await expect(page.locator('#panels')).not.toHaveAttribute(
    'aria-busy',
    'true',
  );
  const count = await page.locator('.point').count();
  const mean = await diamond.getAttribute('data-mean');
  const n = await diamond.getAttribute('data-n');
  const filter = page.locator('.search-panel #status + label').getByRole('checkbox', {name:'Show all homologs'});
  await expect(filter).toBeVisible();
  const status = (await page.locator('#status').boundingBox())!;
  const checkbox = (await filter.boundingBox())!;
  expect(checkbox.x - (status.x + status.width)).toBeCloseTo(28, 0);
  const requests = posts.length;
  expect(requests).toBe(1);
  await filter.check();
  await expect
    .poll(() => page.locator('.point').count())
    .toBeGreaterThan(count);
  const effects = await page.locator('.point').evaluateAll(nodes => nodes.map(node => Number(node.getAttribute('data-effect'))));
  const meta=await (await page.request.get('/api/v2/release')).json();
  if(meta.evidence_policy==='december-8020'){
    await expect(diamond).toHaveAttribute('data-n',n!);
    await expect(diamond).toHaveAttribute('data-mean',mean!);
  }else{
    await expect(diamond).toHaveAttribute('data-n', String(effects.length));
    expect(Number(await diamond.getAttribute('data-mean'))).toBeCloseTo(effects.reduce((a,b) => a+b, 0)/effects.length, 12);
  }
  await filter.uncheck();
  await expect(page.locator('.point')).toHaveCount(count);
  await expect(diamond).toHaveAttribute('data-mean', mean!);
  await expect(diamond).toHaveAttribute('data-n', n!);
  expect(posts.length).toBe(requests);
});

test('a landing bundle with a stale contributor policy is replaced by a fresh query', {tag:'@prepared'},async({page,context})=>{
 let staleServed=false;
 await context.route('**/landing-*.json.gz',async route=>{
   const original=await route.fetch();
   const bundle=JSON.parse(gunzipSync(await original.body()).toString());
   bundle.contributor_policy_revision='old-scientific-policy';
   staleServed=true;
   await route.fulfill({status:200,contentType:'application/gzip',body:gzipSync(JSON.stringify(bundle))});
 });
 const query=context.waitForEvent('response',{predicate:r=>r.url().endsWith('/api/v2/query') && r.request().method()==='POST'});
 await page.goto('/');
 const fresh=await query;
 expect(staleServed).toBe(true);
 expect(fresh.ok()).toBe(true);
 const metadata=await (await page.request.get('/api/v2/release')).json();
 expect((await fresh.json()).contributor_policy_revision).toBe(metadata.contributor_policy_revision);
 await expect(page.locator('#plot-tab-dots')).toBeEnabled();
 await expect(page.locator('.summary-point')).toHaveCount(3);
});
