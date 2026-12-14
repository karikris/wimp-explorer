import {expect, test} from '@playwright/test';
import {readFile} from 'node:fs/promises';
import {comparisonGroups, type ReferenceHit} from '../src/scripts/annotation-comparison';

const nir1 = 'SEVIR.1G338000';
const comparison = ['Zm00001d032085', 'Zm00001d049977'];

test('only other known orthogroups with a shared reference enter the comparison', {tag: '@both'}, () => {
  const hit = (gene_id:string, orthogroup_id:string|null, agi:string):ReferenceHit => ({
    gene_id, orthogroup_id, agi, species:'Zm', reference_symbol:null,
  });
  const hits = [hit('a','OG1','AT1'), hit('b','OG2','AT2'), hit('c','OG3','AT1'),
    hit('d','OG3','AT2'), hit('e','OG4','AT1'), hit('f',null,'AT1'), hit('g','OG5','AT3')];
  const queries = [{input:'first', seed_genes:['a']}, {input:'second', seed_genes:['b']}];
  const groups = comparisonGroups(queries,[...hits,hits[2]]);
  expect(groups.map(g=>[g.id,g.name])).toEqual([['OG3','Annotation matches'],['OG4','AT1 annotation matches']]);
  expect(groups[0].genes.map(g=>[g.gene_id,g.queries])).toEqual([['c',['first']],['d',['second']]]);
  expect(groups[1].genes.map(g=>g.gene_id)).toEqual(['e']);
  expect(comparisonGroups([{input:'unplaced', seed_genes:['f']}],hits)).toEqual([]);
});

test('the representative follows the active reference match within the preferred species', {tag: '@both'},()=>{
  const hit=(gene_id:string,orthogroup_id:string,agi:string,species:string):ReferenceHit=>({gene_id,orthogroup_id,agi,species,reference_symbol:null});
  const hits=[hit('seed1','Q1','A','Zm'),hit('seed2','Q2','B','Sv'),hit('Sv3','F','A','Sv'),
    hit('Sv2','F','A','Sv'),hit('Sv1','F','B','Sv'),hit('Zm1','F','A','Zm')];
  const anchors=[{gene_id:'Sv0',orthogroup_id:'F',species:'Sv'}];
  const query=(seed:string)=>({input:seed,seed_genes:[seed]});
  const choose=(seeds:string[],ordered:ReferenceHit[])=>comparisonGroups(seeds.map(query),ordered,[],anchors).find(g=>g.id==='F')!;
  expect(choose(['seed1'],hits).representative.gene_id).toBe('Sv2');
  expect(choose(['seed1','seed2'],[...hits].reverse()).representative.gene_id).toBe('Sv1');
  expect(choose(['seed1'],hits).genes.map(g=>g.gene_id)).toEqual(['Sv2','Sv3','Zm1']);
});

for(const fixture of [
  {family:'OG0006971',query:'SEVIR.2G357500',representative:'SEVIR.2G093540',measured:'Sobic.002G083500',observation:'doring:6590'},
  {family:'OG0001910',query:'SEVIR.8G177000',representative:'Sobic.005G208000',measured:'Sobic.005G208000',observation:'doring:20792'},
]){
 test(fixture.family+' keeps its full-family representative and actual sorghum measurement', {tag: '@prepared'},async({page,request})=>{
  const {family,query,representative,measured,observation}=fixture;
  const raw=await (await request.post('/api/v2/query',{data:{identifiers:[query],include_comparison_support:true}})).json();
  const candidates=raw.comparison_family_anchors.filter((g:any)=>g.orthogroup_id===family);
  expect(candidates.find((g:any)=>g.gene_id===representative)?.plot_code).toBeNull();
  if(representative!==measured){
   expect([...raw.comparison_hits,...raw.comparison_family_members].some(g=>g.gene_id===representative)).toBe(false);
  }else{
   expect(candidates.map((g:any)=>g.species)).toEqual(['Sb']);
  }
  await page.goto('/?genes='+query);
  await expect(page.locator('#status')).toContainText('1 of 1 requests resolved');
  await page.locator('#similar-genes').check();
  const selector=page.locator('#similar-group');
  await expect(selector.locator('option')).not.toHaveCount(0);
  if(await selector.locator('option').count()>1)await selector.selectOption(family);
  await expect(selector).toHaveValue(family);
  await page.locator('#plot-tab-dots').click();
  const dot=page.locator('.panel[data-orthogroup="'+family+'"]');
  await expect(dot.locator('.gene-label,.gene-annotation')).toHaveText([representative]);
  await expect(dot.locator('.point[data-observation="'+observation+'"]')).toHaveAttribute('data-query',measured);
  await page.locator('#plot-tab-heatmap').click();
  const section=page.locator('svg g[data-orthogroup="'+family+'"]').filter({has:page.locator('[data-observation="'+observation+'"]')});
  await expect(section.locator('.gene-label,.gene-annotation')).toHaveText([representative]);
  const mark=section.locator('.heat-cell[data-observation="'+observation+'"]');
  await expect(mark).toHaveAttribute('data-species','Sb');
  await mark.focus();await expect(page.getByRole('tooltip')).toContainText(measured);
 });
}

test('NiR1 comparison keeps both maize matches, the native family and the source measurements', {tag: '@prepared'}, async ({page, context}) => {
  const apiCalls:string[] = [];
  context.on('request',r=>{
    if(r.method()==='POST' && /\/api\/v2\/(similar-genes|query)$/.test(r.url()))apiCalls.push(r.url());
  });
  await page.goto('/?genes='+nir1);
  const all = page.getByRole('checkbox',{name:'Show all homologs'});
  const similar = page.getByRole('checkbox',{name:'Show similar genes'});
  const diamond = page.locator('.summary-point');
  await expect(diamond).toHaveCount(1);
  await expect(similar).not.toBeChecked();
  const nativePoints = page.locator('.point[data-query="'+nir1+'"]');
  const observations = () => nativePoints.evaluateAll(nodes=>nodes.map(n=>n.getAttribute('data-observation')).sort());
  const summary = () => diamond.evaluate(node=>['data-n','data-mean','data-se'].map(k=>node.getAttribute(k)));
  const native = await observations();
  const original = await summary();
  await expect(all).toBeHidden();
  expect(await observations()).toEqual(native);
  expect(apiCalls.filter(url=>url.endsWith('similar-genes'))).toHaveLength(0);
  await similar.check();
  await expect(page.locator('#similar-options,#similar-status,#similar-loci')).toHaveCount(0);
  await expect(page.locator('#similar-group')).toBeHidden();
  await expect(page.locator('#status')).toContainText('1 of 1 requests resolved');
  const added = page.locator('.point[data-query="'+comparison[0]+'"]');
  await expect(added).toHaveCount(1);
  await expect(added).toHaveAttribute('data-effect','1.06');
  await expect(added).toHaveAttribute('data-dataset','chote_rna');
  await expect(page.locator('.point[data-query="'+comparison[1]+'"]')).toHaveCount(0);
  await expect(page.locator('.gene-label')).toHaveText([nir1,comparison[0]]);
  await expect(page.locator('.panel[data-orthogroup="OG0021153"] .gene-annotation')).toHaveText('NIR1');
  await expect(diamond).toHaveCount(1);
  expect(await summary()).toEqual(original);
  await added.focus();
  await expect(page.getByRole('tooltip')).toContainText('AT2G15620');
  const download = page.waitForEvent('download');
  await page.locator('#download-csv').click();
  const csv = await readFile((await (await download).path())!,'utf8');
  expect(csv.split('\r\n')[0]).toContain('Annotation match');
  const row = csv.split('\r\n').find(line=>line.startsWith(comparison[0]+',') && line.split(',')[3]==='1.06')!;
  for(const field of [nir1,'1.06','AT2G15620','OG0021153'])expect(row).toContain(field);
  await page.locator('#plot-tab-heatmap').click();
  await expect(page.locator('.heat-cell[data-query="'+comparison[0]+'"]')).toHaveCount(1);
  await page.locator('#plot-tab-abundance_dots').click();
  const highLight = page.locator('.measurement-point[data-measurement^="nix2026_ribaq_hl:"]');
  await expect(highLight).toHaveCount(1);
  await expect(highLight).toHaveAttribute('data-cell-type','M');
  await expect(highLight).toHaveAttribute('data-uncertainty',/43\.822/);
  await expect(page.locator('.measurement-point[data-cell-type="M"][aria-label^="'+comparison[1]+'"][aria-label*="0.220 RPKM"]')).toHaveCount(1);
  const fetched = apiCalls.length;
  await page.locator('#plot-tab-homologs').click();
  await expect(similar).toBeEnabled();
  await expect(similar).not.toBeChecked();
  await expect(page.getByLabel('Query',{exact:true}).locator('option')).toHaveText([nir1]);
  await similar.check();
  await expect(page.getByLabel('Comparison orthogroup').locator('option')).toHaveText(['OG0021153 · NIR1 (AT2G15620)']);
  await expect(page.locator('.homolog-workspace')).toHaveAttribute('data-orthogroup','OG0021153');
  await similar.uncheck();
  await expect(page.locator('.homolog-workspace')).toHaveAttribute('data-orthogroup','OG0019513');
  await page.locator('#plot-tab-dots').click();
  await expect(similar).toBeChecked();
  await expect(all).toBeHidden();
  await expect(added).toHaveCount(1);
  await similar.uncheck();
  await expect(added).toHaveCount(0);
  expect(await observations()).toEqual(native);
  await similar.check();
  await expect(added).toHaveCount(1);
  expect(apiCalls).toHaveLength(fetched);
});

test('OG0004500 compares all three measured species together and responds to species filters', {tag: '@prepared'},async({page,request})=>{
  const seed='SEVIR.4G143500',family='OG0004500';
  const raw=await (await request.post('/api/v2/query',{data:{identifiers:['Zm00001d053453']}})).json();
  const expected=raw.evidence.results[0].points.filter((p:any)=>Number.isFinite(p.effect) && p.effect_display_eligible!==false);
  expect([...new Set(expected.map((p:any)=>p.species))].sort()).toEqual(['Sb','Sv','Zm']);
  await page.goto('/?genes='+seed);
  const summary=page.locator('.summary-point');
  await expect(summary).toHaveCount(1);
  const mean=await summary.getAttribute('data-mean');
  await page.locator('#similar-genes').check();
  const panel=page.locator('.panel[data-orthogroup="'+family+'"]');
  await expect(panel).toHaveCount(1);
  await expect(panel.locator(':scope > p')).toHaveText('PPC2 annotation matches · Orthofamily: '+family);
  await expect(panel.locator('.gene-label,.gene-annotation')).toHaveText(['SEVIR.1G020600','PPC']);
  await expect(page.locator('#similar-options,#similar-status,#similar-loci')).toHaveCount(0);
  await expect(page.locator('.panel').first().locator('svg text').filter({hasText:/^p \(all data\)$/})).toHaveCount(1);
  await expect(panel.locator('svg text').filter({hasText:/^p \(similar\)$/})).toHaveCount(1);
  const figure=page.waitForEvent('download');
  await page.locator('#download-figure').click();
  await page.locator('[data-format="svg"]').click();
  const exported=await readFile((await (await figure).path())!,'utf8');
  expect(exported).toContain('p (all data)');
  expect(exported).toContain('p (similar)');
  const familyTest=panel.locator('.p-value');
  await expect(familyTest).toHaveAttribute('data-n','10');
  expect(Number(await familyTest.getAttribute('data-p'))).toBeCloseTo(.08128678617904102,12);
  const ids=(selector:string)=>panel.locator(selector).evaluateAll(nodes=>nodes.map(n=>n.getAttribute('data-observation')).sort());
  const sourceIds=expected.map((p:any)=>p.observation_id).sort();
  await expect.poll(()=>ids('.point')).toEqual(sourceIds);
  await expect(summary).toHaveCount(1);
  await expect(summary).toHaveAttribute('data-mean',mean!);
  const sorghum=panel.locator('.point[data-species="Sb"]').first();
  await sorghum.focus();
  await expect(page.getByRole('tooltip')).toContainText('Sobic.004G106900');
  await expect(page.getByRole('tooltip')).toContainText('Member of OrthoFinder family '+family);
  await page.keyboard.press('Escape');
  await page.locator('#plot-tab-heatmap').click();
  const sections=page.locator('.heatmap-group svg > g[data-orthogroup="'+family+'"]');
  const familyCells=sections.locator('.heat-cell');
  const expectedCells=expected.map((p:any)=>[p.observation_id,p.species,p.effect.toFixed(2).replace(/^-0\.00$/,'0.00').replace('-','−')]).sort();
  await expect.poll(()=>familyCells.evaluateAll(ns=>ns.map(n=>[n.getAttribute('data-observation'),n.getAttribute('data-species'),n.textContent]).sort())).toEqual(expectedCells);
  for(const section of await sections.all()){
    await expect(section.locator('.orthofamily-heading')).toHaveText('Orthofamily: '+family);
    await expect(section.locator('.heatmap-row')).toHaveCount(1);
    await expect(section.locator('.gene-label,.gene-annotation')).toHaveText(['SEVIR.1G020600','PPC']);
  }
  await page.locator('#plot-tab-abundance_dots').click();
  const familySections=page.locator('.abundance-section[data-orthogroup="'+family+'"]');
  const measured=raw.measurements.filter((m:any)=>Number.isFinite(m.value));
  const records=measured.map((m:any)=>[m.measurement_id,m.dataset_id,m.species,m.quantity_type,m.unit,m.material_id??'']).sort();
  await expect.poll(()=>familySections.locator('.measurement-point').evaluateAll(nodes=>nodes.map(n=>{
    const svg=n.closest('svg')!.dataset;
    return [n.getAttribute('data-measurement'),svg.dataset,svg.species,svg.quantity,svg.unit,svg.material];
  }).sort())).toEqual(records);
  const datasetCount=new Set(records.map((row:string[])=>JSON.stringify(row.slice(1)))).size;
  await expect(familySections.locator('.abundance-subheading')).toHaveText(Array(datasetCount).fill('Orthofamily: '+family));
  const panelKeys=await page.locator('svg[data-dataset]').evaluateAll(nodes=>nodes.map(n=>JSON.stringify(n.dataset)));
  expect(new Set(panelKeys).size).toBe(panelKeys.length);
  await expect(familySections.locator('.abundance-locus').filter({hasText:'Sobic.004G106900 - PPC1'}).first()).toBeVisible();
  await page.locator('#plot-tab-dots').click();
  await page.locator('#details-menu > summary').click();
  for(const plant of ['Zm','Sv']){
    const group=page.locator('#species-options details[data-key="loci:'+plant+'"]');
    await group.locator('summary').click();
    await group.getByRole('button',{name:/^Clear /}).click();
    await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
  }
  await expect.poll(()=>ids('.point')).toEqual(expected.filter((p:any)=>p.species==='Sb').map((p:any)=>p.observation_id).sort());
  await expect(familyTest).toHaveAttribute('data-n','2');
  expect(Number(await familyTest.getAttribute('data-p'))).toBeCloseTo(.357777737547176,12);
  await expect(panel.locator('.gene-label,.gene-annotation')).toHaveText(['SEVIR.1G020600','PPC']);
});

test('a dataset shows query genes, homolog relationships and similar orthofamilies on one abundance axis', {tag: '@prepared'},async({page})=>{
  await page.goto('/?genes=SEVIR.4G143500,Zm00001d031850');
  await page.locator('#plot-tab-abundance_dots').click();
  const svg=page.locator('svg[data-dataset="chote_rna"]'),all=page.locator('#family-overlay'),similar=page.locator('#similar-genes');
  const native=svg.locator('.abundance-section[aria-label="Query genes"]');
  await expect(native.locator('.measurement-point')).toHaveCount(4);
  const original=await native.locator('.measurement-point').evaluateAll(ns=>ns.map(n=>n.getAttribute('data-measurement')));
  await all.check();await similar.check();
  const homolog=svg.locator('[data-relationship="predicted paralog"]'),family=svg.locator('[data-orthogroup="OG0004500"]');
  await expect(svg.locator('.abundance-subheading')).toHaveText(['Relationship: Predicted paralog','Orthofamily: OG0004500']);
  expect(await svg.locator('.abundance-section').evaluateAll(ns=>ns.map(n=>n.getAttribute('aria-label'))))
    .toEqual(['Query genes','Relationship: Predicted paralog','Orthofamily: OG0004500']);
  await expect(homolog.locator('.measurement-point')).toHaveCount(2);
  await expect(homolog.locator('.abundance-locus').first()).toContainText('Zm00001d049883');
  await expect(family.locator('.measurement-point')).toHaveCount(4);
  await expect(svg.locator('text').filter({hasText:/^Abundance \(/})).toHaveCount(1);
  const friso=page.locator('svg[data-dataset="friso"]');
  await expect(friso.locator('.abundance-subheading')).toHaveCount(0);
  await expect(friso.locator('[data-measurement^="friso:456:"]')).toHaveCount(2);
  await friso.locator('[data-measurement="friso:456:M"]').focus();
  for(const id of ['Zm00001d031850','Zm00001d049883'])await expect(page.getByRole('tooltip')).toContainText(id);
  await page.keyboard.press('Escape');
  await similar.uncheck();await expect(family).toHaveCount(0);await expect(homolog).toHaveCount(1);
  await all.uncheck();await expect(homolog).toHaveCount(0);
  expect(await native.locator('.measurement-point').evaluateAll(ns=>ns.map(n=>n.getAttribute('data-measurement')))).toEqual(original);
});

test('each assay shows its query rows and species headings once, followed by one stable orthofamily representative', {tag: '@prepared'},async({page})=>{
  await page.goto('/');
  const heatmap=page.locator('#plot-tab-heatmap'),similar=page.locator('#similar-genes');
  await expect(heatmap).toBeEnabled();await heatmap.click();
  const panels=page.locator('.heatmap-group .panel');
  const native=()=>panels.evaluateAll(nodes=>nodes.map(p=>({
    title:p.querySelector('p')!.textContent,
    plants:Array.from(p.querySelectorAll('svg > text'),t=>t.textContent),
    rows:Array.from(p.querySelectorAll('svg > .heatmap-row'),r=>r.textContent),
  })));
  const before=await native();
  await similar.check();
  const family='OG0004500',section='g[data-orthogroup="'+family+'"]';
  await expect(panels.locator(section)).toHaveCount(4);
  expect(await native()).toEqual(before);
  await expect(panels.locator('p > strong')).toHaveText(['RNA-seq','Single-cell RNA-seq','Proteomics','Ribo-seq']);
  await expect(panels.locator('.orthofamily-heading')).toHaveText(Array(4).fill('Orthofamily: '+family));
  const protein=panels.filter({has:page.getByText('Proteomics',{exact:true})});
  await expect(protein.locator('svg > .heatmap-row .gene-label')).toHaveText(['SEVIR.4G143500','SEVIR.3G276100','SEVIR.1G016600']);
  await expect(protein.locator('svg > .heatmap-row .gene-annotation')).toHaveText(['PEPC','RBCS','PetC']);
  await expect(protein.locator(section+' .gene-label')).toHaveText(['SEVIR.1G020600']);
  await expect(protein.locator(section+' .gene-annotation')).toHaveText(['PPC']);
  const rna=panels.filter({has:page.getByText('RNA-seq',{exact:true})});
  await expect(rna.locator(section+' .gene-label')).toHaveText(['SEVIR.1G020600']);
  await expect(rna.locator(section+' .gene-annotation')).toHaveText(['PPC']);
  for(const [species,count] of [['Sb',2],['Sv',1],['Zm',8]] as const){
    await expect(rna.locator(section+' .heat-cell[data-species="'+species+'"]')).toHaveCount(count);
  }
  await expect(protein.locator(section+' .heat-unavailable')).toHaveCount(2);
  for(const width of [1280,390]){
    await page.setViewportSize({width,height:900});
    const fits=await panels.locator('svg').evaluateAll(charts=>charts.every(chart=>{
      const svg=chart as SVGSVGElement;
      const headline=svg.querySelector<SVGTextElement>('.orthofamily-heading')!.getBBox();
      const native=Array.from(svg.querySelectorAll<SVGGElement>(':scope > .heatmap-row'),r=>r.getBBox());
      const members=Array.from(svg.querySelectorAll<SVGGElement>('[data-orthogroup] > .heatmap-row'),r=>r.getBBox());
      return native.every(box=>box.y+box.height<=headline.y) && members.every(box=>box.y>=headline.y+headline.height)
        && headline.x>=svg.viewBox.baseVal.x && headline.x+headline.width<=svg.viewBox.baseVal.x+svg.viewBox.baseVal.width;
    }));
    expect(fits).toBe(true);
    const rowMetrics=await panels.locator('.heatmap-row').evaluateAll(rows=>rows.map(row=>{
      const cells=Array.from(row.querySelectorAll<SVGGElement>('.heat-cell,.heat-unavailable'));
      const tops=new Map<string,number[]>();
      for(const cell of cells){
        const species=cell.dataset.species!,ys=tops.get(species)??[];
        ys.push(Number(cell.querySelector('rect')!.getAttribute('y')));tops.set(species,ys);
      }
      const first=Array.from(tops.values(),ys=>ys[0]);
      return {
        aligned:new Set(first).size===1,offset:Number(row.querySelector('.gene-label text')!.getAttribute('y'))-first[0],
        step:[...tops.values()].every(ys=>ys.every((y,i)=>!i || y-ys[i-1]===24)),
        geometry:cells.every(c=>{const rect=c.querySelector('rect')!,text=c.querySelector('text')!;
          return rect.getAttribute('height')==='22' && rect.getAttribute('width')==='146' &&
            rect.getAttribute('stroke')==='#637c6d' && Number(text.getAttribute('y'))-Number(rect.getAttribute('y'))===15;}),
      };
    }));
    expect(rowMetrics.every(r=>r.aligned && r.step && r.geometry)).toBe(true);
    expect(new Set(rowMetrics.map(r=>r.offset)).size).toBe(1);
  }
  await similar.uncheck();
  await expect(panels.locator(section)).toHaveCount(0);
  expect(await native()).toEqual(before);
  await similar.check();
  await expect(protein.locator(section)).toHaveCount(1);
  await page.locator('#details-menu > summary').click();
  const plant=page.locator('#species-options details[data-key="loci:Sv"]');
  await plant.locator('summary').click();
  await plant.getByRole('button',{name:/^Clear /}).click();
  await expect(protein.locator(section)).toHaveCount(0);
  await expect(protein).toHaveCount(1);
  await expect(rna.locator(section+' .gene-label')).toHaveText(['SEVIR.1G020600']);
  await expect(rna.locator(section+' .heat-cell[data-species="Sv"]')).toHaveCount(0);
});

test('a comparison-only assay uses the family representative and preserves both measured Friso loci', {tag: '@prepared'},async({page,request})=>{
  const loci=['Zm00001d028692','Zm00001d047765'], observation='friso:102', family='OG0004092';
  const source=await (await request.post('/api/v2/query',{data:{identifiers:loci,related:false,datasets:['friso']}})).json();
  const copies=source.evidence.results.map((r:any)=>r.points.find((p:any)=>p.observation_id===observation));
  expect(copies.map((p:any)=>p.gene_ids)).toEqual(loci.map(id=>[id]));
  expect(copies.map((p:any)=>p.effect)).toEqual([2.098822538931511,2.098822538931511]);
  await page.goto('/?genes=SEVIR.2G456800');
  await page.locator('#plot-tab-heatmap').click();
  const protein=page.locator('.heatmap-group .panel').filter({has:page.getByText('Proteomics',{exact:true})});
  await expect(protein).toHaveCount(0);
  const similar=page.locator('#similar-genes');
  await similar.check();
  await page.locator('#similar-group').selectOption(family);
  await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
  await expect(protein).toHaveCount(1);
  await expect(protein.locator('svg > .heatmap-row')).toHaveCount(0);
  const section=protein.getByRole('group',{name:'Orthofamily: '+family,exact:true});
  await expect(section.locator('.orthofamily-heading')).toHaveText('Orthofamily: '+family);
  const mark=section.locator('.heat-cell[data-observation="'+observation+'"]');
  await expect(mark).toHaveCount(1);
  const row=section.getByRole('group',{name:'SEVIR.9G450400',exact:true});
  await expect(row.locator('[data-observation="'+observation+'"]')).toHaveCount(1);
  await expect(row.locator('.gene-label,.gene-annotation')).toHaveText(['SEVIR.9G450400','GSTL2']);
  await expect(mark).toHaveText('2.10');
  const tops=await row.evaluate(group=>{
    const marks=Array.from(group.querySelectorAll<SVGGElement>('.heat-cell,.heat-unavailable'));
    return [...new Set(marks.map(m=>m.dataset.species))].map(species=>Math.min(...marks.filter(m=>m.dataset.species===species)
      .map(m=>Number(m.querySelector('rect')!.getAttribute('y')))));
  });
  expect(new Set(tops).size).toBe(1);
  await page.mouse.move(1,1);
  await mark.focus();
  const neighbouring=section.locator('.heat-cell[data-observation="calace:948"]');
  await neighbouring.dispatchEvent('pointerenter',{pointerType:'mouse',clientX:1,clientY:1});
  const card=page.getByRole('tooltip');
  await expect(mark).toHaveAttribute('aria-describedby',/tooltip/);
  for(const text of [...loci,'Friso 2010','Group 131','2.10'])await expect(card).toContainText(text);
  await neighbouring.hover();
  await expect(card).toContainText('Calace');
  await expect(neighbouring).toHaveAttribute('aria-describedby',/tooltip/);
  await page.keyboard.press('Escape');
  await page.locator('#plot-tab-dots').click();
  const familyTest=page.locator('.p-value[data-query="'+family+'"]');
  await expect(familyTest).toHaveAttribute('data-n','13');
  expect(Number(await familyTest.getAttribute('data-p'))).toBeCloseTo(.1178526508179234,12);
  await page.locator('#plot-tab-heatmap').click();
  await page.locator('#similar-group').selectOption('OG0010216');
  await expect(page.locator('svg [data-orthogroup="'+family+'"]')).toHaveCount(0);
  await expect(page.locator('.orthofamily-heading').first()).toHaveText('Orthofamily: OG0010216');
  await similar.uncheck();
  await expect(protein).toHaveCount(0);
});

test('the heatmap keeps more than eight submitted queries under a single assay heading', {tag: '@prepared'},async({page})=>{
  const genes=['SEVIR.4G143500','SEVIR.3G276100','SEVIR.1G016600','SEVIR.1G338000','Zm00001d011610',
    'Zm00001d046170','Zm00001d031850','SEVIR.6G194000','Zm00001d016134'];
  await page.goto('/?genes='+genes.join(','));
  await page.locator('#plot-tab-heatmap').click();
  await page.locator('#similar-genes').check();
  const rna=page.locator('.heatmap-group .panel').filter({has:page.getByText('RNA-seq',{exact:true})});
  await expect(rna).toHaveCount(1);
  await expect(rna.locator('svg > .heatmap-row .gene-label')).toHaveText(genes);
  await expect(rna.locator('.orthofamily-heading')).toHaveCount(1);
});
