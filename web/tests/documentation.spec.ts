import {test, expect} from '@playwright/test';
import {readFile} from 'node:fs/promises';
import {visibleCsv} from '../src/scripts/visible-csv';
import retired from '../../config/retired-docs.json' with {type:'json'};

test('Data Sources retains citations without documentation navigation', {tag:'@both'},async({page})=>{
 await page.goto('/');
 await expect(page.getByRole('navigation',{name:'Docs topics'})).toHaveCount(0);
 const menu=page.locator('details.data-sources');
 await menu.locator('summary').click();
 expect(await menu.getByRole('link').count()).toBeGreaterThan(0);
 await expect(page.locator('a[href^="/docs"],a[href^="/materials-and-methods"]')).toHaveCount(0);
 for(const link of await menu.getByRole('link').all())await expect(link).toHaveAttribute('href',/^https:\/\/doi.org\//);
});

test('retired documentation URLs return 404 for GET and HEAD', {tag:'@both'},async({request})=>{
 const paths=[...retired.flatMap(root=>['/'+root,'/'+root+'/','/'+root+'/index.html']),
  '/docs/data-sources/','/docs/materials-and-methods/','/docs/gene-identifiers-and-orthology/',
  '/docs/evidence/dataset-transformations.txt','/docs/evidence/statistical-analysis.txt',
  '/docs/evidence/gene-identification.txt','/docs/orthofinder/?source=bookmark',
  '/materials-and-methods/bezrutczyk/','/release-old/docs/data-sources/index.html'];
 for(const path of paths){
  expect((await request.get(path,{maxRedirects:0})).status(),path).toBe(404);
  expect((await request.head(path,{maxRedirects:0})).status(),path).toBe(404);
 }
 expect((await request.get('/')).status()).toBe(200);
 expect((await request.get('/annotations/')).status()).toBe(200);
});

test('the documented CSV columns match the Explorer exporter in file order', {tag: '@both'}, async () => {
  const source = {dataset_id: 'fixture', species: 'Zm', feature_id: 'locus', observation_id: 'obs'};
  const point = {...source, effect: 1, effect_semantics: 'direct', status: 'observed'};
  const query = {input: 'locus', status: 'resolved', points: [point]};
  const label = (id: string) => id;
  const header = (csv: string) => csv.split('\r\n', 1)[0].split(',');
  const required = header(visibleCsv([query], [], label, label));

  const comparison = {...query, points: [{...point, family_relationship: 'orthologue'}],
    annotation_match: {gene_id: 'locus', species: 'Zm', orthogroup_id: 'family', agi: null, reference_symbol: null, queries: ['query']}};
  const samples = ['M', 'BS', 'whole leaf'].map(cell => ({
    ...source, measurement_id: cell, cell_type: cell, sample_id: 'sample', status: 'qualified',
    unit: 'counts', value: 1, quantity_type: 'RNA', condition: 'light', tissue: 'leaf', material_id: 'fraction', biological_replicate: 1,
  }));
  const complete = header(visibleCsv([comparison], samples, label, label));
  const methods=await readFile(new URL('../../docs/csv-columns.md',import.meta.url),'utf8');
  const codes=(line:string)=>[...line.matchAll(/\x60([^\x60]+)\x60/g)].map(match=>match[1]);
  const fixed=methods.split('\n').find(line=>line.includes('Every file begins'))!;
  const variable=methods.split('\n').find(line=>line.startsWith('Additional columns appear'))!;
  expect(codes(fixed)).toEqual(['wimp-evidence.csv',...required]);
  expect(codes(variable)).toEqual(complete.slice(required.length));
});
