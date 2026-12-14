import {expect,test} from '@playwright/test';

test.use({hasTouch:true});

test('the plot shows only the all-data p-value and the card summarises the selected assay layers', {tag: '@prepared'},async({page,context})=>{
 const posts:string[]=[];
 context.on('request',r=>{if(r.method()==='POST' && r.url().includes('/api/'))posts.push(r.url());});
 await page.goto('/');
 await expect(page.locator('#plot-tab-dots')).toBeEnabled();
 const cells=page.locator('.p-value');
 await expect(cells).toHaveCount(3);
 expect(posts).toEqual([]);
 const answers=[[12,6.350438049645883e-7],[13,5.028492268012301e-6],[13,.16497244565636396]];
 for(const [i,[n,p]] of answers.entries()){
  const cell=cells.nth(i);
  expect(Number(await cell.getAttribute('data-p'))/p).toBeCloseTo(1,10);
  expect(await cell.getAttribute('data-n')).toBe(String(n));
  await expect(cell.locator('text')).toHaveText([p<.001?'< 0.001':'0.165']);
  await expect(cell.locator('text')).toHaveAttribute('font-weight',p<.05?'700':'400');
  await expect(cell).not.toHaveAccessibleName(/datasets?/i);
 }
 const card=page.getByRole('tooltip');
 await cells.nth(2).focus();
 await expect(card.locator('strong')).toHaveText('SEVIR.1G016600');
 await expect(card.locator('p')).toHaveText([
  /All data · 13 datasets · Mean −0\.44 · p = 0\.165 · \d+ study groups · grouped p/,
  'RNA-seq · 7 datasets · Mean −0.91 · p = 0.1057',
  'Ribo-seq · 1 dataset · Mean −0.06 · p unavailable',
  'Proteomics · 4 datasets · Mean 0.32 · p = 0.0345',
  'Single-cell RNA-seq · 1 dataset · Mean −0.52 · p unavailable',
 ]);
 await cells.nth(1).focus();
 await expect(card.locator('strong')).toHaveText('SEVIR.3G276100');
 await expect(card).not.toContainText(/Source q|as reported|Zm00001d046170|one-sample|unadjusted/i);
 await expect(page.getByRole('link',{name:'Statistical methods',exact:true})).toHaveCount(0);
 await page.keyboard.press('Escape');
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#dataset-options [data-key="dataset:protein"] summary').click();
 await page.locator('#dataset-nix2026_ribaq_hl').uncheck();
 await page.locator('#datasets-menu > summary').click();
 await expect(cells.first()).toHaveAttribute('data-n','11');
 await cells.first().focus();
 await expect(card).toContainText('All data · 11 datasets');
 await expect(card).not.toContainText(/default selection|custom selection/i);
 expect(posts).toEqual([]);
 await page.keyboard.press('Escape');
 await page.locator('.summary-point').first().focus();
 await expect(card).toContainText('Dataset test');
 for(const tab of ['heatmap','abundance_dots','homologs']){
  await page.locator('#plot-tab-'+tab).click();
  await expect(cells).toHaveCount(0);
  await expect(page.locator('#statistics-methods')).toHaveCount(0);
 }
});

test('assay counters follow individual, group and global selections and use the statistics card labels', {tag: '@prepared'},async({page})=>{
 await page.goto('/?genes=SEVIR.1G016600');
 const cell=page.locator('.p-value');
 await expect(cell).toHaveCount(1);
 await cell.hover();
 const card=page.getByRole('tooltip');
 const rows=card.locator('p');
 await expect(rows).toHaveCount(5);
 const labels=(await rows.allTextContents()).map(line=>line.split(' · ')[0]);
 const menu=page.locator('#datasets-menu');
 await menu.locator(':scope > summary').click();
 const headings=menu.locator('#dataset-options > details > summary');
 expect(labels).toEqual(['All data',...await headings.locator('span').allTextContents()]);
 const counts=headings.locator('.selection-count');
 await expect(counts).toHaveText(['7 of 7 selected','1 of 1 selected','4 of 5 selected','1 of 1 selected']);
 const rna=menu.locator('[data-key="dataset:rna_seq"]');
 await rna.locator('summary').first().click();
 await menu.locator('#dataset-chote_rna').uncheck();
 await expect(counts.first()).toHaveText('6 of 7 selected');
 await rna.getByRole('button',{name:'Select all RNA-seq datasets'}).click();
 const single=menu.locator('[data-key="dataset:single_cell_rna"]');
 await single.locator('summary').first().click();
 await single.getByRole('button',{name:'Clear Single-cell RNA-seq datasets'}).click();
 await expect(counts).toHaveText(['7 of 7 selected','1 of 1 selected','4 of 5 selected','0 of 1 selected']);
 await menu.locator(':scope > summary').click();
 await expect(cell).toHaveAttribute('data-n','12');
 await cell.focus();
 await expect(rows).toHaveCount(5);
 await expect(card).toContainText('Single-cell RNA-seq · No contributing datasets');
 await expect(card).toContainText('RNA-seq · 7 datasets · Mean −0.91 · p = 0.1057');
 await page.keyboard.press('Escape');
 await menu.locator(':scope > summary').click();
 await menu.locator('#no-datasets').click();
 await expect(counts).toHaveText(['0 of 7 selected','0 of 1 selected','0 of 5 selected','0 of 1 selected']);
 await menu.locator('#all-datasets').click();
 await expect(counts).toHaveText(['7 of 7 selected','1 of 1 selected','4 of 5 selected','1 of 1 selected']);
});

test('a single Ribo-seq dataset shows the filtered mean and an unavailable p-value', {tag: '@prepared'},async({page,request})=>{
 const evidence=await request.post('/api/v2/evidence',{data:{identifiers:['SEVIR.1G016600'],datasets:['chote_ribo']}});
 expect(evidence.ok()).toBe(true);
 const points=(await evidence.json()).results[0].points;
 expect(points.map((p:{feature_id:string,q:number})=>[p.feature_id,p.q]).sort()).toEqual([
  ['Zm00001d016134',0.2731],['Zm00001d053432',0.9497],
 ]);
 await page.goto('/?genes=SEVIR.1G016600');
 const stats=page.locator('.p-value');
 await expect(stats).toHaveCount(1);
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#no-datasets').click();
 await page.locator('#dataset-options [data-key="dataset:ribo_seq"] summary').click();
 await page.locator('#dataset-chote_ribo').check();
 await page.locator('#datasets-menu > summary').click();
 await expect(stats).toHaveAttribute('data-n','1');
 await expect(stats).toHaveAttribute('data-p','');
 await expect(stats.locator('text')).toHaveText(['—']);
 await expect(stats.locator('text')).toHaveAttribute('font-weight','400');
 await stats.focus();
 const card=page.getByRole('tooltip');
 await expect(card).toContainText('Ribo-seq · 1 dataset · Mean −0.06 · p unavailable');
 await expect(card).not.toContainText(/Source q|Zm00001d/);
 await page.keyboard.press('Escape');
 await page.locator('#details-menu > summary').click();
 await page.locator('summary[data-selection-key="loci:Zm"]').click();
 await page.locator('[data-selection-key="locus:Zm00001d016134"]').uncheck();
 await page.locator('#details-menu > summary').click();
 await expect(page.locator('.point')).toHaveCount(1);
 await stats.focus();
 await expect(card).toContainText('Ribo-seq · 1 dataset · Mean 0.02 · p unavailable');
 await expect(card).not.toContainText(/Source q|Zm00001d/);
});

test('a similar orthofamily gets its own five-row statistics card on desktop and touch layouts', {tag: '@prepared'},async({page})=>{
 await page.goto('/?genes=SEVIR.1G338000');
 const stats=page.locator('.p-value[data-query="SEVIR.1G338000"]');
 await expect(stats).toHaveCount(1);
 const p=await stats.getAttribute('data-p');
 await page.locator('#similar-genes').check();
 await expect(page.locator('.point[data-query="Zm00001d032085"]')).toHaveCount(1);
 const family=page.locator('.p-value[data-query="OG0021153"]');
 await expect(page.locator('.p-value')).toHaveCount(2);
 // Reference values from R t.test over one mean per dataset, using the family's original observations.
 expect(Number(await family.getAttribute('data-p'))).toBeCloseTo(.2828068931598636,12);
 await expect(family).toHaveAttribute('data-n','5');
 await family.hover();
 const card=page.getByRole('tooltip');
 await expect(card.locator('strong')).toHaveText('Orthofamily: OG0021153');
 await expect(card.locator('p')).toHaveText([
  /All data · 5 datasets · Mean 0\.37 · p = 0\.2828 · \d+ study groups · grouped p/,'RNA-seq · 4 datasets · Mean 0.45 · p = 0.3212',
  'Ribo-seq · No contributing datasets','Proteomics · No contributing datasets',
  'Single-cell RNA-seq · 1 dataset · Mean 0.08 · p unavailable',
 ]);
 await expect(stats).toHaveAttribute('data-p',p!);
 await page.setViewportSize({width:390,height:844});
 await expect(stats.locator('text')).toHaveText(['< 0.001']);
 await expect(stats.locator('text')).toHaveAttribute('font-weight','700');
 await expect(family.locator('text')).toHaveText('0.283');
 await expect(family.locator('text')).toHaveAttribute('font-weight','400');
 const visible=await stats.evaluate(node=>{
  const cell=node.getBoundingClientRect();
  const annotation=node.closest('svg')!.querySelector('.gene-annotation')!.getBoundingClientRect();
  return cell.top>=annotation.bottom && cell.right<=innerWidth;
 });
 expect(visible).toBe(true);
 await stats.tap();
 await expect(card).toContainText('All data · ');
 await expect(card).not.toContainText(/Two-sided one-sample|unadjusted|Default selection/);
 await family.tap();await expect(card.locator('strong')).toHaveText('Orthofamily: OG0021153');
 await page.locator('#similar-genes').uncheck();
 await expect(family).toHaveCount(0);await expect(stats).toHaveAttribute('data-p',p!);
});

test('Show all homologs recalculates the query test from eligible visible observations and restores it when cleared', {tag: '@prepared'},async({page})=>{
 await page.goto('/?genes=Zm00001d031850');
 const toggle=page.locator('#family-overlay'),p=page.locator('.p-value[data-query="Zm00001d031850"]'),diamond=page.locator('.summary-point');
 await expect(p).toHaveAttribute('data-n','12');
 const direct=await p.getAttribute('data-p'),mean=await diamond.getAttribute('data-mean');
 expect(Number(direct)).toBeCloseTo(.2048549086747827,12);
 await toggle.check();await expect(p).toHaveAccessibleName(/Query and direct orthologs/);
 expect(Number(await p.getAttribute('data-p'))).toBeCloseTo(.2048549086747827,12);
 await expect(p).toHaveAttribute('data-n','12');
 await expect(diamond).toHaveAttribute('data-mean',mean!);
 await diamond.focus();await expect(page.getByRole('tooltip').locator('strong')).toHaveText('Zm00001d031850 · Average');
 await expect(page.getByRole('tooltip')).not.toContainText(/query and direct orthologs/i);
 await page.keyboard.press('Escape');
 await p.focus();
 const card=page.getByRole('tooltip');
 await expect(card).not.toContainText(/query and direct orthologs/i);
 await expect(card.locator('p').filter({hasText:/^Including homologs$/})).toHaveCount(1);
 await expect(card.locator('p').nth(6)).toContainText('Mean −0.25');
 await expect(card.locator('p').evaluateAll(nodes=>nodes.slice(-5).map(n=>n.textContent))).resolves.toEqual([
  expect.stringMatching(/All data · 12 datasets · Mean −0\.25 · p = 0\.3203 · \d+ study groups · grouped p/),'RNA-seq · 7 datasets · Mean −0.50 · p = 0.2345',
  'Ribo-seq · 1 dataset · Mean −0.32 · p unavailable','Proteomics · 3 datasets · Mean 0.29 · p = 0.3403',
  'Single-cell RNA-seq · 1 dataset · Mean −0.06 · p unavailable',
 ]);
 await page.keyboard.press('Escape');await toggle.uncheck();
 await expect(p).toHaveAttribute('data-p',direct!);
 await toggle.check();await expect(p).toHaveAccessibleName(/Query and direct orthologs/);
 await page.locator('#datasets-menu > summary').click();
 for(const assay of ['rna_seq','protein','single_cell_rna']){
  const group=page.locator('#dataset-options [data-key="dataset:'+assay+'"]');
  await group.locator('summary').first().click();await group.getByRole('button',{name:/^Clear /}).click();
  await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
 }
 await page.locator('#datasets-menu > summary').click();
 await expect(p).toHaveAttribute('data-n','1');await expect(p).toHaveAttribute('data-p','');
 await p.focus();await expect(card).toContainText('All data · 1 dataset · Mean −0.32 · p unavailable');
});

test('NdhH aliases render the same contributing observations, diamond and dataset test', {tag:'@prepared'},async({page})=>{
 const all=['bez:ZemaCp092','denton:37673','majeran08:114'];
 const diamond=page.locator('.summary-point');
 const cell=page.locator('.p-value');
 async function check(ids:string[],mean:number,se:number){
  await expect(diamond).toHaveCount(1);
  await expect(diamond).toHaveAttribute('data-n',String(ids.length));
  expect(Number(await diamond.getAttribute('data-mean'))).toBeCloseTo(mean,12);
  expect(Number(await diamond.getAttribute('data-se'))).toBeCloseTo(se,12);
  const selected=await page.locator('.point[data-contributes-to-summary="true"]').evaluateAll(nodes=>nodes.map(n=>n.getAttribute('data-observation')).sort());
  expect(selected).toEqual(ids);
  await expect(page.locator('.point[data-observation="majeran08:113"]')).toHaveAttribute('data-contributes-to-summary','false');
  await expect(cell).toHaveAttribute('data-n',String(ids.length));
  await cell.focus();
  await expect(page.getByRole('tooltip')).toContainText('All data · '+ids.length+' datasets · Mean '+mean.toFixed(2));
  await page.keyboard.press('Escape');
 }
 for(const id of ['ndhH','ZemaCp092','TC294644']){
  await page.goto('/?genes='+id);
  await expect(page.locator('#status')).toContainText('1 of 1');
  await check(all,0.6059529075518707,0.535241178673576);
 }
 await page.locator('#datasets-menu > summary').click();
 await page.locator('[data-key="dataset:single_cell_rna"] > summary').click();
 await page.locator('#dataset-bez').uncheck();
 await page.locator('#datasets-menu > summary').click();
 await check(all.slice(1),0.54,0.92);
});

test('Borba and Calace dot cards display source p-values on hover, keyboard and touch and preserve export precision', {tag:'@prepared'},async({page})=>{
 for(const [id,observation,expected,source] of [
  ['Zm00001d020971','borba_10h:3646','DESeq2 adjusted p = 1.01 × 10⁻²²','1.01402484726416e-22'],
  ['SEVIR.1G249200','calace:1215','Perseus p = 4.49 × 10⁻¹⁰','4.49318217041581e-10'],
 ]){
  await page.goto('/?genes='+id);
  const dot=page.locator('.point[data-observation="'+observation+'"]');
  const card=page.getByRole('tooltip');
  await dot.hover();
  await expect(card).toContainText(expected);
  await page.keyboard.press('Escape');
  await dot.focus();
  await dot.press('Enter');
  await expect(card).toContainText(expected);
  await page.keyboard.press('Escape');
  await dot.tap();
  await expect(card).toContainText(expected);
  await page.keyboard.press('Escape');
  const download=page.waitForEvent('download');
  await page.locator('#download-csv').click();
  const stream=await (await download).createReadStream();
  const bytes=[];
  for await(const chunk of stream!)bytes.push(chunk);
  expect(Buffer.concat(bytes).toString()).toContain(source);
 }
});
