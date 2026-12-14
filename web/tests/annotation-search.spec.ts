import {test,expect} from '@playwright/test';
import {readFileSync} from 'node:fs';
const queries=JSON.parse(readFileSync(new URL('../../tests/fixtures/annotation_search.json',import.meta.url),'utf8')) as Record<string,string[]>;

test('source-ranked fixtures, separators and curated branch names', {tag: '@prepared'},async({request})=>{
 async function search(q:string){
  const response=await request.get('/api/v2/search',{params:{q,limit:50}});
  expect(response.ok()).toBeTruthy();
  return (await response.json()).matches as {gene_id:string,match_term:string,match_source:string,orthologue_anchor:string}[];
 }
 for(const [q,expected] of Object.entries(queries)){
  const hits=await search(q);
  expect(hits.map(r=>r.gene_id)).toEqual(expect.arrayContaining(expected));
  expect(hits.every(r=>r.match_term&&r.match_source&&r.orthologue_anchor)).toBeTruthy();
  if(q==='PGR5')expect(hits.slice(0,4).map(r=>r.gene_id).sort()).toEqual([...expected].sort());
  if(q==='VIH')expect(hits.map(r=>r.gene_id)).not.toContain('SEVIR.7G306300');
 }
 const pht=await search('PHT2;1');
 expect(pht).toEqual(await search('PHT2-1'));
 expect(pht).toEqual(await search('PHT2.1'));
 expect(pht[0].match_source).toBe('Arabidopsis best hit');
 expect(await search('PGRL1alpha')).toEqual(await search('PGRL1α'));
 expect(await search('PGRL1beta')).toEqual(await search('PGRL1β'));
 const bin=await search('1.1.6.1.1');
 expect(bin[0].match_term).toBe('1.1.6.1.1');
 expect(bin.map(r=>r.gene_id)).toContain('SEVIR.6G259600');
 expect((await search('NDH')).length).toBeGreaterThan(1);
});
test('SAL1 shows the anchor orthogroup in suggestions and locus choices', {tag: '@prepared'},async({page})=>{
 const anchor='SEVIR.7G291500';
 const heading=anchor+' orthogroup';
 const input=page.locator('#identifiers');
 const suggestions=page.locator('#gene-suggestions');
 const choices=page.locator('#resolution');
 const explore=page.locator('#search button[type="submit"]');
 await page.goto('/');
 await input.fill(anchor);
 await expect(suggestions.getByRole('button')).toHaveCount(1);
 await expect(suggestions.getByText(heading,{exact:true})).toHaveCount(0);
 await input.fill('SAL1');
 await expect(suggestions.getByText(heading,{exact:true})).toBeVisible();
 const members=await suggestions.locator('button').evaluateAll(nodes=>nodes.map(n=>n.getAttribute('data-selection-id')));
 const maize='Zm00001d046599';
 expect(members.filter(id=>id===maize)).toHaveLength(1);
 expect(members).toContain(anchor);
 expect(members.some(id=>id?.startsWith('Zm00001eb'))).toBe(false);
 await expect(suggestions).not.toContainText('Zm00001eb');
 await expect(suggestions.locator(`[data-selection-id="${maize}"]`)).toContainText('Maize · '+maize+' · sal1');
 await explore.click();
 await expect(choices.getByText(heading,{exact:true})).toBeVisible();
 expect(await choices.locator('button').evaluateAll(nodes=>nodes.map(n=>n.getAttribute('data-selection-id')))).toEqual(members);
 await choices.locator(`button[data-selection-id="${maize}"]`).click();
 await expect(input).toHaveValue(maize);
 await expect(page.locator('.gene-label')).toHaveText(maize);
 await expect(page.locator('.gene-annotation')).toHaveText('sal1');
 await expect(choices).toBeEmpty();
});

test('nir1 separates the maize Arabidopsis matches from the Setaria, sorghum and maize family', {tag: '@prepared'},async({page})=>{
 await page.goto('/');
 await page.locator('#identifiers').fill('nir1');
 const suggestions=page.locator('#gene-suggestions');
 const families=suggestions.locator('fieldset');
 await expect(families).toHaveCount(2);
 const groups=[
  ['OG0019513',['SEVIR.1G338000','Sobic.004G309300','Zm00001d018161','Zm00001d052164','Zm00001d052165']],
  ['OG0021153',['Zm00001d032085','Zm00001d049977']],
 ] as const;
 for(const [id,loci] of groups){
  const group=suggestions.getByRole('group',{name:new RegExp(id+'$')});
  await expect(group.getByRole('button')).toHaveCount(loci.length);
  expect(await group.locator('button').evaluateAll(nodes=>nodes.map(n=>n.dataset.selectionId))).toEqual(loci);
 }
 await expect(families.last().locator('button small')).toHaveText(['Matched A. thaliana symbol · NIR1','Matched A. thaliana symbol · NIR1']);
});

for(const [query,family,loci] of [
 ['AL1','OG0013695',['Sobic.009G115950','Sobic.009G116000']],
 ['AHT','OG0024712',['SEVIR.2G257500','SEVIR.2G257600']],
] as const){
 test(query+' groups same-species family members in both suggestions and locus choices', {tag: '@prepared'},async({page})=>{
  await page.goto('/');
  await page.locator('#identifiers').fill(query);
  for(const id of ['#gene-suggestions','#resolution']){
   if(id==='#resolution')await page.locator('#search button[type="submit"]').click();
   const section=page.locator(id);
   const group=section.getByRole('group',{name:new RegExp(family+'$')});
   await expect(group.getByRole('button')).toHaveCount(loci.length);
   expect(await group.locator('button').evaluateAll(nodes=>nodes.map(n=>n.dataset.selectionId))).toEqual(loci);
   expect(await section.locator('fieldset').count()).toBeGreaterThan(1);
  }
  await page.locator('#resolution button[data-selection-id="'+loci[0]+'"]').click();
  await expect(page.locator('#identifiers')).toHaveValue(loci[0]);
  await expect(page.locator('#status')).toContainText('1 of 1 requests resolved');
 });
}

test('matches without an OrthoFinder record have a separate heading', {tag: '@prepared'},async({page})=>{
 await page.goto('/');
 await page.locator('#identifiers').fill('rbcL');
 const section=page.locator('#gene-suggestions');
 const unplaced=section.getByRole('group',{name:'No recorded orthogroup',exact:true});
 await expect(unplaced.locator('button[data-selection-id="ZemaCp032"]')).toBeVisible();
 await expect(unplaced.locator('button[data-selection-id="Sv:KT289405.1:ALF36099.1"]')).toBeVisible();
 await expect(section.getByRole('group',{name:/OG0001494$/})).toHaveCount(1);
});

test('verified v5 symbols and aliases retrieve canonical loci before limiting suggestions', {tag: '@prepared'},async({request,page})=>{
 const search=async(q:string,limit=12)=>(await (await request.get('/api/v2/search',{params:{q,limit}})).json()).matches;
 const [only]=await search('nldr1',1);
 expect(only).toMatchObject({gene_id:'Zm00001d007602',symbol:'nldr1',symbol_source:'RefGen_5',match_source:'RefGen_5'});
 expect((await search('bbx7')).map((g:any)=>g.gene_id)).toContain('Zm00001d046925');
 const hits=await search('sal1',3);
 expect(hits).toHaveLength(3);
 expect(new Set(hits.map((g:any)=>g.gene_id)).size).toBe(3);
 for(const hit of hits)expect(hit.gene_id).not.toMatch(/^Zm00001eb/);
 expect((await search('Zm00001eb387090')).map((g:any)=>g.gene_id)).toEqual(['Zm00001d046599']);
 for(const term of ['Zm00001e','Zm00001eb387','Zm00001eb000030','Zm00001eb999999'])expect(await search(term)).toEqual([]);
 await page.goto('/');
 await page.locator('#identifiers').fill('nldr1');
 const choice=page.locator('#gene-suggestions button[data-selection-id="Zm00001d007602"]');
 await expect(choice).toContainText('Matched maize symbol');
 await expect(choice).not.toContainText(/RefGen|Zm00001eb/i);
});

test('direct annotation review and explorer locus selection', {tag: '@prepared'},async({page})=>{
 await page.goto('/annotations/');
 await page.getByLabel('Gene ID').fill('SEVIR.1G220000');
 await page.getByRole('button',{name:'Apply'}).click();
 const row=page.locator('tbody tr');
 await expect(row).toHaveCount(1);
 await expect(row).toContainText('PHT2');
 await expect(row).not.toContainText('OS=');
 await page.goto('/');
 await page.locator('#identifiers').fill('PHT2.1');
 const button=page.locator('#gene-suggestions button').first();
 await expect(button).toContainText(/A. thaliana symbol · PHT2;1|Arabidopsis best hit · PHT2;1/);
 await button.focus();await page.keyboard.press('Enter');
 await expect(page.locator('#identifiers')).toHaveValue('SEVIR.1G220000');
 await expect(page.locator('a[href="/annotations/"]')).toHaveCount(0);
});

test('manual search preserves its choices when an upload contains a gene name', {tag: '@prepared'},async({page})=>{
 await page.goto('/');
 const input=page.locator('#identifiers');
 const suggestions=page.locator('#gene-suggestions .suggestion-fields');
 for(const [id,line] of [
  ['Zm00001d045462','Maize · Zm00001d045462 · wx1 · waxy1 · Granule-bound starch synthase 1, chloroplastic/amyloplastic · GBSS'],
  ['Zm00001d000011','Maize · Zm00001d000011 · Lactoylglutathione lyase'],
  ['Zm00001d000003','Maize · Zm00001d000003'],
 ]){
  await input.fill(id);
  await expect(suggestions.first()).toHaveText(line);
 }
 await input.fill('PHT2;1');
 await expect(suggestions.first()).toContainText('Setaria viridis · SEVIR.1G220000 · PHT2 · Phosphate transporter');
 const rows=await suggestions.allTextContents();
 await page.locator('#search button[type="submit"]').click();
 const options=page.locator('#resolution .suggestion-fields');
 await expect(options).toHaveText(rows);
 await page.locator('#upload').setInputFiles({name:'search.txt',mimeType:'text/plain',buffer:Buffer.from('PHT2-1\n')});
 await expect(page.locator('#upload-error')).toContainText('line 1 (“PHT2-1”)');
 await expect(input).toHaveValue('PHT2;1');
 await expect(options).toHaveText(rows);
 await page.locator('#resolution button[data-selection-id="SEVIR.1G220000"]').click();
 await expect(input).toHaveValue('SEVIR.1G220000');
 await expect(page.locator('.summary-point')).toHaveCount(1);
 await expect(page.locator('#upload-error')).toBeEmpty();
});

test('a suggestion typed while release metadata loads uses the resolved release', {tag:'@both'},async({page})=>{
 let resume!:()=>void;
 const waiting=new Promise<void>(resolve=>{resume=resolve;});
 await page.route('**/api/v2/release',async route=>{await waiting;await route.continue();});
 const requested=page.waitForRequest('**/api/v2/release');
 await page.clock.install();
 await page.goto('/');
 await requested;
 await page.locator('#identifiers').fill('PGR5');
 await page.clock.runFor(300);
 const search=page.waitForRequest('**/api/v2/search?**',{timeout:5000});
 resume();
 const params=new URL((await search).url()).searchParams;
 expect(params.get('q')).toBe('PGR5');
 expect(params.get('release_id')).toBeTruthy();
 await expect(page.locator('#gene-suggestions button').first()).toBeVisible();
});
