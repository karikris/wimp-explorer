import {expect, test, type Locator, type Page} from '@playwright/test';
import {readFile} from 'node:fs/promises';
import {abundanceLaneLabels, dotRowIdentity, geneLabel, maizeQueryNames} from '../src/scripts/gene-labels';
import {pairedAbundances} from '../src/scripts/visible-csv';

const maize='Zm00001d011610', swiss='Zm00001d031337', mercator='Zm00001d040117';
const empty='Zm00001d000003', orthology='Zm00001d007643';
const swissName='Similar to Probable UDP-N-acetylglucosamine--peptide N-acetylglucosaminyltransferase SEC';
const pgr5Locus='SEVIR.6G259600';
const heading=(page:Page,loci:string)=>page.locator(`.gene-label[aria-label="${loci}"]`);
const annotation=(page:Page,query:string)=>heading(page,query).locator('xpath=following-sibling::*[1][@class="gene-annotation"]');
async function open(page:Page,queries:string[]){
 await page.goto('/?genes='+encodeURIComponent(queries.join(',')));
 await expect(page.locator('#panels:not([aria-busy="true"]) .point').first()).toBeVisible();
}


test('published transporter symbols retain the copy suffix in plots and measured-locus cards', {tag: '@prepared'},async({page})=>{
 const locus='Sobic.007G226700';
 await open(page,[locus]);
 await expect(annotation(page,locus)).toHaveText('DCT2.1');
 await page.locator(`.point[data-query="${locus}"][data-dataset="doring"]`).first().focus();
 await expect(page.getByRole('tooltip').locator('p').first()).toHaveText(locus+' · DCT2.1');
 await page.locator('.point[data-dataset="nix2026_ribaq_ml"]').first().focus();
 await expect(page.getByRole('tooltip').locator('p').first()).toHaveText('SEVIR.6G194000 · DCT2');
 await page.goto('/annotations/?annotation_source=Weissmann+2021');
 await expect(page.getByLabel('Label source')).toHaveValue('Weissmann 2021');
 await expect(page.locator('tbody tr')).toHaveCount(8);
});

test('a name search uses Setaria and an ID search uses that locus’s own name', {tag: '@prepared'},async({page})=>{
 const zm='Zm00001d046170',sv='SEVIR.4G143500';
 await open(page,['pepc']);
 await expect(heading(page,sv)).toHaveText(sv);
 await expect(annotation(page,sv)).toHaveText('PEPC');
 await expect(page.locator('#family-overlay')).toBeHidden();
 await page.locator('#details-menu > summary').click();
 const setariaOptions=page.locator('details[data-key="loci:Sv"]');
 await setariaOptions.locator('summary').click();
 await setariaOptions.locator('[data-selection-key="locus:'+sv+'"]').uncheck();
 await expect(page.locator('.point[data-species="Sv"]')).toHaveCount(0);
 await expect(annotation(page,sv)).toHaveText('PEPC');
 await open(page,[zm]);
 await expect(annotation(page,zm)).toHaveText('pep1');
 await open(page,[sv]);
 await expect(annotation(page,sv)).toHaveText('PEPC');
});

test('the full gene name precedes the catalogue description for a locus without a symbol', {tag: '@both'},()=>{
 const seed={gene_id:'Zm00001d046170',species:'Zm',gene_name:'Phosphoenolpyruvate carboxylase',description:'Carboxylase family'};
 const row={input:seed.gene_name,seed_genes:[seed.gene_id],direct_loci:[seed.gene_id],genes:[seed,{gene_id:'SEVIR.4G143500',species:'Sv'}]};
 expect(dotRowIdentity(row)).toEqual({loci:[seed.gene_id],annotation:{lines:[seed.gene_name],names:[]}});
});

test('an abundance lane uses the measured locus’s symbol and keeps an unnamed locus as an ID', {tag: '@both'},()=>{
 const source={gene_id:pgr5Locus,names:['PGR5']};
 const measurement={source_loci:[{gene_id:pgr5Locus}],gene_ids:['Zm00001d031850']};
 expect(abundanceLaneLabels(measurement,new Map([[pgr5Locus,source]]))).toEqual([{id:pgr5Locus,symbol:'PGR5'}]);
 const unnamed={...source,symbol:null,display_label:'Similar to a photosystem protein'};
 expect(abundanceLaneLabels(measurement,new Map([[pgr5Locus,unnamed]]))).toEqual([{id:pgr5Locus,symbol:''}]);
});

test('reviewed absence and older catalogues retain distinct label behaviour', {tag: '@both'},()=>{
 for(const species of ['Sb','Sv']){
  const gene={gene_id:'locus',species,symbol:'legacy',names:['legacy']};
  const row=(g:typeof gene & {plot_code?:string|null})=>dotRowIdentity({input:'locus',seed_genes:['locus'],genes:[g]}).annotation.lines;
  expect(row(gene)).toEqual(['legacy']);
  expect(row({...gene,plot_code:null})).toEqual([]);
  expect(geneLabel({...gene,plot_code:null})).toBe('locus');
  expect(abundanceLaneLabels({species,source_loci:[{gene_id:'locus',plot_code:null}]},new Map([['locus',gene]]))).toEqual([{id:'locus',symbol:''}]);
 }
});

test('Sorghum and Setaria use their reviewed names on plots and in plant controls', {tag: '@prepared'},async({page})=>{
 for(const [id,name,plant,obs,protein] of [
  ['Sobic.004G106900','PPC1','Sb','doring:15934',false],
  ['SEVIR.9G450400','GSTL2','Sv','calace:948',true],
 ] as const){
  await open(page,[id]);
  await expect(annotation(page,id)).toHaveText(name);
  await page.locator('#details-menu > summary').click();
  const options=page.locator('#species-options [data-key="loci:'+plant+'"]');
  await options.locator('summary').click();
  await expect(options.locator('[data-selection-key="locus:'+id+'"]').locator('..')).toContainText(id+' ('+name+')');
  await page.locator('#details-menu > summary').click();
  await page.locator('#plot-tab-heatmap').click();
  await expect(annotation(page,id).first()).toHaveText(name);
  await page.locator('#plot-tab-abundance_dots').click();
  const lane=page.locator('[data-label-for="'+obs+':M"] .abundance-locus');
  await expect(lane).toHaveText(id+' - '+name);
  const italic=lane.locator('tspan[font-style="italic"]');
  if(protein)await expect(italic).toHaveCount(0);else await expect(italic).toHaveText(name);
  await page.locator('#plot-tab-homologs').click();
  await expect(page.locator('.homolog-workspace')).toHaveAttribute('data-orthogroup',/OG\d+/);
  await page.locator('#details-menu > summary').click();
  await expect(page.getByRole('checkbox',{name:'Include '+id,exact:true,includeHidden:true}).locator('..')).toContainText(id+' ('+name+')');
 }
});

test('shared protein labels use distinct source loci and recorded symbols in stable order', {tag: '@both'},()=>{
 const b={gene_id:'B',symbol:'ris2'},a={gene_id:'A',symbol:null,display_label:'A. thaliana best hit: RIS1'};
 const protein={dataset_id:'friso',quantity_type:'protein_abundance',source_identifier:'182.0',gene_ids:['Unrelated'],source_loci:[b,a,{gene_id:'C'},b]};
 const genes=new Map([['A',{gene_id:'A',names:['alias']}],['Unrelated',{gene_id:'Unrelated',names:['other']}]]);
 expect(abundanceLaneLabels(protein,genes)).toEqual([{id:'A',symbol:''},{id:'B',symbol:'ris2'},{id:'C',symbol:''}]);
 expect(abundanceLaneLabels({...protein,source_loci:[]},genes)).toEqual([{id:'Group 182',symbol:''}]);
 expect(abundanceLaneLabels({...protein,source_identifier:'',source_loci:[]},genes)).toEqual([{id:'Locus unavailable',symbol:''}]);
 const rna={...protein,quantity_type:'RNA',source_identifier:'RNA feature'};
 expect(abundanceLaneLabels(rna,genes)).toEqual([{id:'RNA feature',symbol:''}]);
 expect(abundanceLaneLabels(rna,genes,undefined,true)).toEqual([{id:'A',symbol:''},{id:'B',symbol:'ris2'},{id:'C',symbol:''}]);
 expect(abundanceLaneLabels({...rna,source_loci:undefined,gene_ids:['A','B']},genes,undefined,true)).toEqual([{id:'RNA feature',symbol:''}]);
});

test('short symbols prefer all direct Setaria loci, while full names and specific IDs keep their maize locus', {tag: '@prepared'},async({page})=>{
 const zm='Zm00001d046170',sv='SEVIR.4G143500';
 await open(page,['PEPC1','MDH','rbcL']);
 await expect(annotation(page,sv)).toHaveText('PEPC1');
 await expect(annotation(page,'SEVIR.2G142300, SEVIR.6G256400')).toHaveText('MDH');
 await expect(annotation(page,'ZemaCp032')).toHaveText(/^rbcL$/i);
 for(const queries of [['phosphoenolpyruvate carboxylase1'],['GRMZM2G083841'],['PEPC1',zm],[zm,'PEPC1']]){
  await open(page,queries);
  await expect(page.locator('.gene-label')).toHaveCount(1);
  await expect(annotation(page,zm)).toHaveText('pep1');
 }
});

test('rows identify resolved loci and cards identify each measured locus', {tag: '@prepared'},async({page})=>{
 await open(page,[maize,swiss,mercator,empty,orthology,'PGR5','PGRL1alpha']);
 await expect(heading(page,maize).locator('text')).toHaveCount(1);
 await expect(annotation(page,maize)).toHaveText('gogat1');
 await expect(annotation(page,pgr5Locus)).toHaveText('PGR5');
 await expect(annotation(page,empty)).toHaveCount(0);
 await expect(annotation(page,orthology)).toHaveAttribute('aria-label',/^Orthologue of /);
 const alpha=annotation(page,'SEVIR.2G115600');
 await expect(alpha).toHaveText('PGRL1α');
 await expect(alpha).not.toHaveAttribute('tabindex');
 const card=page.getByRole('tooltip');
 await page.locator(`.point[data-query="${maize}"][data-dataset="doring"]`).first().focus();
 await expect(card.locator('p').first()).toHaveText('Sobic.003G258800 · A. thaliana best hit: GLT1');
 await expect(card).not.toContainText('gogat1');
 await page.locator(`.point[data-query="${maize}"][data-dataset="borba_10h"]`).first().focus();
 await expect(card.locator('p').first()).toHaveText(maize+' · gogat1');
 await expect(card).toContainText('Source feature: GRMZM2G077054');
 await page.locator('.point[data-query="PGR5"][data-dataset="friso"]').first().focus();
 await expect(card.locator('p').nth(0)).toHaveText('Zm00001d031850 · pgr5');
 await expect(card.locator('p').nth(1)).toHaveText('Zm00001d049883 · A. thaliana best hit: PGR5');
 for(const id of [empty,swiss,mercator,orthology]){
  const mark=page.locator(`.point[data-query="${id}"][aria-label^="${id},"]`).first();
  await mark.focus();
  await expect(card.locator('p').first()).toHaveText(id);
  await expect(card).not.toContainText(/Similar to|Mercator|Orthologue of|nix_ribaq_workbook_/);
 }
 await page.keyboard.press('Escape');
 await page.locator('#details-menu > summary').click();
 const plants=page.locator('details[data-key="loci:Zm"]');
 await plants.locator('summary').click();
 await plants.getByRole('button',{name:'Clear Maize genes'}).click();
 await expect(page.locator('.point[data-species="Zm"]')).toHaveCount(0);
 await expect(annotation(page,maize)).toHaveText('gogat1');
});

test('autocomplete, an uploaded locus and equivalent v5 selections show the chosen WIMP ID', {tag: '@prepared'},async({page})=>{
 await open(page,['PGR5']);
 const input=page.locator('#identifiers');
 await input.fill('PHT2;1');
 await page.locator('#gene-suggestions [data-selection-id="SEVIR.1G220000"]').click();
 await expect(input).toHaveValue('SEVIR.1G220000');
 await page.locator('#search button[type="submit"]').click();
 await expect(annotation(page,'SEVIR.1G220000')).toHaveText('PHT2');
 await page.locator('#upload').setInputFiles({name:'genes.txt',mimeType:'text/plain',buffer:Buffer.from(pgr5Locus)});
 await expect(annotation(page,pgr5Locus)).toHaveText('PGR5');
 await open(page,['Zm00001eb378140','Zm00001d045462']);
 await expect(page.locator('.gene-label')).toHaveCount(1);
 await expect(page.locator('.gene-label')).toHaveText('Zm00001d045462');
 await expect(page.locator('.gene-annotation')).toHaveText('wx1');
});

test('only clipped names open a selectable description by pointer, keyboard or touch', {tag: '@prepared'},async({page,browser})=>{
 await open(page,[maize,'Zm00001d000011',swiss]);
 const short=annotation(page,maize),wrapped=annotation(page,'Zm00001d000011'),long=annotation(page,swiss);
 await expect(wrapped.locator('text')).toHaveCount(2);
 for(const name of [short,wrapped]){
  await expect(name).not.toHaveAttribute('tabindex');
  await expect(name.locator('title')).toHaveCount(0);
  await name.hover();await expect(page.getByRole('tooltip')).toBeHidden();
 }
 await expect(long).toHaveText(/^\(.+\.\.\.\)$/);
 await long.hover();
 const card=page.getByRole('tooltip');
 await expect(card).toHaveText(swissName);
 const selection=await card.locator('strong').evaluate(node=>{
  const text=node.firstChild!,range=document.createRange();
  range.setStart(text,0);range.setEnd(text,7);
  const r=range.getBoundingClientRect();return {x:r.left+.2,y:r.top+r.height/2,end:r.right-.2};
 });
 await page.mouse.move(selection.x,selection.y,{steps:24});
 await expect(card).toBeVisible();
 await page.mouse.down();await page.mouse.move(selection.end,selection.y,{steps:16});await page.mouse.up();
 expect(await page.evaluate(()=>window.getSelection()?.toString())).toBe('Similar');
 await page.keyboard.press('Control+c');
 const input=page.locator('#identifiers');await input.focus();await input.press('Control+a');await input.press('Control+v');
 await expect(input).toHaveValue('Similar');
 await long.focus();await expect(card).toBeVisible();await page.keyboard.press('Escape');await expect(card).toBeHidden();
 await long.press('Enter');await expect(card).toBeVisible();await page.keyboard.press('Tab');
 await expect(long).not.toHaveAttribute('aria-describedby','tooltip');
 await input.focus();await expect(card).toBeHidden();
 const mobile=await browser.newContext({baseURL:new URL(page.url()).origin,hasTouch:true,viewport:{width:390,height:844}});
 try{
  const touch=await mobile.newPage();await open(touch,[swiss]);
  await annotation(touch,swiss).tap();await expect(touch.getByRole('tooltip')).toHaveText(swissName);
  await touch.locator('#view-heading').tap();await expect(touch.getByRole('tooltip')).toBeHidden();
 }finally{await mobile.close();}
});

test('row text stays inside its band on desktop, mobile and in the SVG and PNG', {tag: '@prepared'},async({page})=>{
 await open(page,[maize,swiss,'Zm00001d000011',empty,'Zm00001eb378140','Zm00001d045462']);
 for(const width of [1280,390]){
  await page.setViewportSize({width,height:900});
  await expect.poll(()=>page.locator('#panels .gene-label').evaluateAll((headers,width)=>headers.length>0 && headers.every(h=>{
   const band=(h.previousElementSibling as SVGRectElement).getBBox();
   const svg=(h as SVGGraphicsElement).ownerSVGElement!;
   if(svg.closest('.statistics-panel') && (svg.viewBox.baseVal.x===0)!==(width<=600))return false;
   const label=h.nextElementSibling?.matches('.gene-annotation')?h.nextElementSibling:undefined;
   const lines=[...h.querySelectorAll('text'),...label?.querySelectorAll('text')||[]];
   return lines.every(line=>{const b=line.getBBox();return b.x>=svg.viewBox.baseVal.x && b.x+b.width<band.x && b.y>=band.y && b.y+b.height<=band.y+band.height;});
  }),width)).toBe(true);
 }
 const {xml,text}=await checkDownloadedLabel(page,'.gene-annotation[aria-label]');
 expect(xml).toContain('class="gene-label" aria-label="'+maize+'"');expect(xml).toContain(swissName);
 expect(xml).not.toContain('Query: ');
 expect(text).toMatch(/^\(.+\.\.\.\)$/);
});

test('each heatmap uses the dot plot’s resolved loci, symbols and clipped annotations', {tag: '@prepared'},async({page})=>{
 await open(page,['PGR5','Sobic.007G226700','Zm00001d046170','MDH',swiss,empty]);
 const labels=(plot:Locator)=>plot.locator('.gene-label').evaluateAll(nodes=>nodes.map(header=>{
  const next=header.nextElementSibling;
  return [header.getAttribute('aria-label'),next?.matches('.gene-annotation')?next.textContent:null];
 }));
 const expected=await labels(page.locator('#panels'));
 expect(expected).toContainEqual([pgr5Locus,'PGR5']);
 expect(expected).toContainEqual(['Sobic.007G226700','DCT2.1']);
 expect(expected).toContainEqual(['Zm00001d046170','pep1']);
 expect(expected).toContainEqual(['SEVIR.2G142300, SEVIR.6G256400','MDH']);
 expect(expected).toContainEqual([empty,null]);
 await page.locator('#plot-tab-heatmap').click();
 const assays=page.locator('.heatmap-group .panel > svg');
 await expect(assays).toHaveCount(4);
 for(const assay of await assays.all()){
  const queries=await assay.locator('.heat-cell').evaluateAll(cells=>[...new Set(cells.map(cell=>cell.getAttribute('data-query')))]);
  const inputs=['PGR5','Sobic.007G226700','Zm00001d046170','MDH',swiss,empty];
  expect(await labels(assay)).toEqual(expected.filter((_,i)=>queries.includes(inputs[i])));
 }
 for(const width of [1280,390]){
  await page.setViewportSize({width,height:900});
  const fits=await assays.evaluateAll(plots=>plots.every(node=>{
   const plot=node as SVGSVGElement;
   const left=plot.viewBox.baseVal.x;
   const cells=[...plot.querySelectorAll<SVGRectElement>('.heat-cell > rect')];
   const firstColumn=Math.min(...cells.map(cell=>cell.x.baseVal.value));
   const rows=[...plot.querySelectorAll<SVGGElement>('.gene-label')];
   return rows.every((row,i)=>{
    const next=row.nextElementSibling;
    const blocks=next?.matches('.gene-annotation')?[row,next as SVGGElement]:[row];
    const bottom=rows[i+1]?.getBBox().y??plot.viewBox.baseVal.height;
    return blocks.every(block=>{
     const box=block.getBBox();
     return box.x>=left && box.x+box.width<firstColumn && box.y+box.height<=bottom;
    });
   });
  }));
  expect(fits).toBe(true);
 }
 await annotation(page,swiss).first().focus();
 await page.locator('#plot-tab-heatmap').dispatchEvent('pointerout',{pointerType:'mouse',relatedTarget:null});
 await expect(page.getByRole('tooltip')).toHaveText(swissName);
});

test('heatmap and abundance downloads preserve the PGR5 label and its line layout', {tag: '@prepared'},async({page})=>{
 await open(page,['PGR5']);
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#no-datasets').click();
 await page.locator('#dataset-options [data-key="dataset:protein"] summary').click();
 await page.locator('#dataset-nix2026_ribaq_ml').check();
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#plot-tab-heatmap').click();
 const heat=await checkDownloadedLabel(page,'.gene-annotation');
 expect(heat.text).toBe('PGR5');
 expect(heat.xml).toContain('class="gene-label" aria-label="'+pgr5Locus+'"');
 await page.locator('#plot-tab-abundance_dots').click();
 for(const width of [1280,390]){
  await page.setViewportSize({width,height:900});
  const lanes=page.locator('text.abundance-locus');
  await expect(lanes).toHaveText(Array(2).fill(pgr5Locus+' - PGR5'));
  const fits=await lanes.evaluateAll(nodes=>nodes.every(node=>{
   const label=node as SVGTextElement,plot=label.ownerSVGElement!;
   const symbol=label.querySelector('tspan')!;
   const first=label.getStartPositionOfChar(0),last=label.getStartPositionOfChar(label.getNumberOfChars()-1);
   const box=label.getBBox(),axis=plot.querySelector('line')!;
   return first.y===last.y && box.x>=0 && box.x+box.width<Number(axis.getAttribute('x1')) && symbol.getAttribute('font-style')==='normal';
  }));
  expect(fits).toBe(true);
 }
 const abundance=await checkDownloadedLabel(page,'.abundance-locus');
 expect(abundance.text).toBe(pgr5Locus+' - PGR5');
});

test('each Friso Group 182 cell measurement has one dot and two close-set gene labels in both figure formats', {tag: '@prepared'},async({page})=>{
 const ids=['Zm00001d016134','Zm00001d053432'];
 const names=[ids[0]+' - ris1',ids[1]+' - ris2'];
 const label=(cell:string)=>page.locator(`[data-label-for="friso:441:${cell}"]`);
 const mark=(cell:string)=>page.locator(`[data-measurement="friso:441:${cell}"]`);
 for(const query of [[ids[0]],[ids[1]],ids]){
  await open(page,query);
  await page.locator('#plot-tab-abundance_dots').click();
  for(const cell of ['M','BS']){
   await expect(mark(cell)).toHaveCount(1);
   await expect(mark(cell)).toHaveAccessibleDescription(/Friso.*Group 182/);
   await expect(label(cell).locator('text')).toHaveText(names);
  }
 }
 await page.locator('#details-menu > summary').click();
 const maize=page.locator('details[data-key="loci:Zm"]');
 await maize.locator('summary').click();
 await maize.locator(`[data-selection-key="locus:${ids[1]}"]`).uncheck();
 await page.locator('#details-menu > summary').click();
 await expect(label('M').locator('text')).toHaveText(names);
 await expect(mark('M')).toHaveCount(1);
 await mark('M').focus();
 await expect(page.getByRole('tooltip')).toContainText('Source protein group: Group 182');
 await page.keyboard.press('Escape');
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#no-datasets').click();
 await page.locator('#dataset-options [data-key="dataset:protein"] summary').click();
 await page.locator('#dataset-friso').check();
 await page.locator('#datasets-menu > summary').click();
 for(const width of [1280,390]){
  await page.setViewportSize({width,height:900});
  await expect(label('M').locator('text')).toHaveText(names);
  const metrics=await label('M').evaluate(block=>{
   const box=(block as SVGGraphicsElement).getBBox(),svg=block.closest('svg')!;
   const mark=svg.querySelector<SVGGraphicsElement>('[data-measurement="friso:441:M"]')!.getBBox();
   const other=svg.querySelector<SVGGraphicsElement>('[data-label-for="friso:441:BS"]')!.getBBox();
   const [a,b]=Array.from(block.querySelectorAll('text'),t=>t.y.baseVal.getItem(0).value);
   return {step:b-a,centerOffset:Math.abs(box.y+box.height/2-mark.y-mark.height/2),
    fits:box.x>=0 && box.x+box.width<Number(svg.querySelector('line')!.getAttribute('x1')),
    separate:other.y+other.height<=box.y || box.y+box.height<=other.y};
  });
  expect(metrics.step).toBe(12);
  expect(metrics.centerOffset).toBeLessThanOrEqual(2);
  expect(metrics.fits && metrics.separate).toBe(true);
 }
 const {xml,text}=await checkDownloadedLabel(page,'[data-label-for="friso:441:M"]');
 expect(text).toBe(names.join(''));
 const exported=await page.evaluate(svg=>{
  const doc=new DOMParser().parseFromString(svg,'image/svg+xml');
  return Array.from(doc.querySelectorAll('[data-label-for^="friso:441:"]'),block=>({
   lines:Array.from(block.querySelectorAll('text'),t=>[t.textContent,Number(t.getAttribute('y'))]),
   marks:doc.querySelectorAll(`[data-measurement="${block.getAttribute('data-label-for')}"]`).length,
  }));
 },xml);
 expect(exported).toHaveLength(2);
 for(const group of exported){
  expect(group.marks).toBe(1);
  expect(group.lines.map(line=>line[0])).toEqual(names);
  expect(Number(group.lines[1][1])-Number(group.lines[0][1])).toBe(12);
 }
});

test('a shared maize protein label needs one supported query for every distinct verified copy', {tag: '@both'},()=>{
 const query='SEVIR.1G016600',seed={gene_id:query,species:'Sv',plot_code:'PetC'};
 const a={gene_id:'A',species:'Zm',symbol:'ris1',plot_code:'ris1',refgen_v5_symbol:'ris1',direct_orthologue_of:[query]};
 const b={...a,gene_id:'B',symbol:'ris2',plot_code:'ris2',refgen_v5_symbol:'ris2'};
 function labels(first:typeof a,second:typeof b,requested=[query]){
  const contexts=maizeQueryNames([{input:query,genes:[seed,first,second],seed_genes:[query]}]);
  return abundanceLaneLabels({dataset_id:'friso',source_identifier:'182',quantity_type:'protein_abundance',
   source_loci:[second,first,second],requested_identifiers:requested},new Map(),contexts);
 }
 expect(labels(a,b).map(l=>[l.memberIds,l.symbol])).toEqual([[['A','B'],'PetC (ris1, ris2)']]);
 for(const changed of [{...b,refgen_v5_symbol:''},{...b,refgen_v5_symbol:'ris1'},{...b,direct_orthologue_of:[]},{...b,species:'Sv'}]){
  expect(labels(a,changed).map(l=>l.id)).toEqual(['A','B']);
 }
 expect(labels(a,b,['unrelated']).map(l=>l.symbol)).toEqual(['ris1','ris2']);
});

test('only opposite cells from the same sample and replicate share an abundance tooltip or CSV row', {tag: '@both'},()=>{
 const m={cell_type:'M',value:0,condition:'light',sample_id:'A',biological_replicate:1};
 const bs={...m,cell_type:'BS',value:3};
 expect(pairedAbundances([m,bs])).toEqual([[m,bs]]);
 for(const a of [[m],[m,m],[m,bs,bs],[m,{...bs,condition:'dark'}],[m,{...bs,sample_id:'B'}],[m,{...bs,biological_replicate:2}]]){
  expect(pairedAbundances(a)).toEqual(a.map(row=>[row]));
 }
});

async function expectCenteredGroup(page:Page,measurement:string,ids:string[],name:string){
 const block=page.locator(`[data-label-for="${measurement}"]`);
 await expect(block).toHaveCount(1);
 await expect(block.locator('text')).toHaveText([...ids,'- '+name]);
 const positions=await block.evaluate((g,id)=>{
  const svg=g.closest('svg')!;
  const texts=Array.from(g.querySelectorAll('text'));
  const caption=texts.pop()!.getBBox(),rows=texts.map(t=>t.getBBox());
  const mark=svg.querySelector<SVGGraphicsElement>(`[data-measurement="${id}"]`)!.getBBox();
  const center=(b:DOMRect)=>b.y+b.height/2;
  return {
   gaps:rows.slice(1).map((row,i)=>center(row)-center(rows[i])),
   idMidpoint:Math.abs(center(caption)-(center(rows[0])+center(rows.at(-1)!))/2),
   markOffset:Math.abs(center(caption)-center(mark)),
   fits:rows.every(row=>row.x>=0 && row.x+row.width<caption.x)
    && caption.x+caption.width<Number(svg.querySelector('line')!.getAttribute('x1')),
  };
 },measurement);
 for(const gap of positions.gaps)expect(gap).toBeCloseTo(12,3);
 expect(positions.idMidpoint).toBeLessThanOrEqual(1);
 expect(positions.markOffset).toBeLessThanOrEqual(2);
 expect(positions.fits).toBe(true);
}

test('each Friso Group 182 point shows both source genes and one centered PetC name', {tag: '@prepared'},async({page,request})=>{
 const name='PetC (ris1, ris2)', query='SEVIR.1G016600',ids=['Zm00001d016134','Zm00001d053432'];
 const lines=[...ids,'- '+name];
 const raw=await (await request.post('/api/v2/measurements',{data:{identifiers:[query],datasets:['friso']}})).json();
 const source=raw.measurements.filter((m:any)=>m.observation_id==='friso:441');
 expect(source.map((m:any)=>[m.cell_type,m.value,m.unit]).sort()).toEqual([
  ['BS',4.261596348865081,'nSAF × 1000'],['M',4.059057213479367,'nSAF × 1000']]);
 for(const m of source)expect(m.source_loci.map((g:any)=>g.gene_id).sort()).toEqual(ids);
 await page.goto('/');
 await expect(page.locator('#plot-tab-abundance_dots')).toBeEnabled();
 const point=page.locator('.point[data-observation="friso:441"]');
 await point.focus();
 await expect(page.getByRole('tooltip')).toContainText(name);
 await page.keyboard.press('Escape');
 await page.locator('#plot-tab-heatmap').click();
 await page.locator('.heat-cell[data-observation="friso:441"]').focus();
 await expect(page.getByRole('tooltip')).toContainText(name);
 await page.keyboard.press('Escape');
 await open(page,[query]);
 await page.locator('#plot-tab-abundance_dots').click();
 for(const cell of ['M','BS']){
  const mark=page.locator(`[data-measurement="friso:441:${cell}"]`);
  await expect(mark).toHaveCount(1);
  await expect(mark).toHaveAttribute('data-cell-type',cell);
  await expect(mark.locator('xpath=following-sibling::*[1]')).toHaveText(cell==='M'?'4.06':'4.26');
  await mark.focus();
  const card=page.getByRole('tooltip');
  for(const text of ['Zm00001d016134','Zm00001d053432','Source protein group: Group 182'])await expect(card).toContainText(text);
  await expect(card.getByText(name,{exact:true})).toHaveCount(1);
  await page.keyboard.press('Escape');
 }
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#no-datasets').click();
 await page.locator('#dataset-options [data-key="dataset:protein"] summary').click();
 await page.locator('#dataset-friso').check();
 await page.locator('#datasets-menu > summary').click();
 for(const width of [1280,390]){
  await page.setViewportSize({width,height:900});
  await expect(page.locator('.abundance-locus').filter({hasText:name})).toHaveCount(2);
  for(const cell of ['BS','M'])await expectCenteredGroup(page,'friso:441:'+cell,ids,name);
 }
 const {xml,text}=await checkDownloadedLabel(page,'[data-label-for="friso:441:M"]');
 expect(text).toBe(lines.join(''));
 const exported=await page.evaluate(xml=>{
  const doc=new DOMParser().parseFromString(xml,'image/svg+xml');
  return Array.from(doc.querySelectorAll('[data-measurement^="friso:441:"]'),g=>{
   const label=doc.querySelector(`[data-label-for="${g.getAttribute('data-measurement')}"]`)!;
   return [g.getAttribute('data-cell-type'),g.nextElementSibling?.textContent,Array.from(label.querySelectorAll('text'),t=>t.textContent)];
  });
 },xml);
 expect(exported).toEqual([['BS','4.26',lines],['M','4.06',lines]]);
 const download=page.waitForEvent('download');await page.locator('#download-csv').click();
 const csv=await readFile((await (await download).path())!,'utf8');
 for(const value of [...ids,'4.261596348865081','4.059057213479367'])expect(csv).toContain(value);
});

test('maize copy names follow the selected query and retain verified spelling', {tag: '@prepared'},async({page})=>{
 for(const [query,id,name] of [['PEPC1','Zm00001d046170','PEPC1 (pep1)'],['pep1','Zm00001d046170','pep1'],
                              ['SEVIR.4G143500','Zm00001d046170','PEPC (pep1)'],['SEVIR.3G276100','Zm00001d004894','RBCS (ssu2)']]){
  await open(page,[query]);
  await page.locator('#plot-tab-abundance_dots').click();
  await expect(page.locator('.abundance-locus').filter({hasText:id+' - '+name}).first()).toBeVisible();
 }
});

test('choosing an exact maize alias keeps its name on the measured locus and in Plants/Genes', {tag: '@prepared'},async({page})=>{
 const id='Zm00001d046170', expected=id+' - PEPC1 (pep1)';
 await open(page,['PGR5']);
 await page.locator('#identifiers').fill('PEPC1');
 await page.locator(`#gene-suggestions [data-selection-id="${id}"]`).click();
 await page.locator('#search button[type="submit"]').click();
 await expect(page.locator(`.point[data-query="${id}"]`).first()).toBeVisible();
 await page.locator('#plot-tab-abundance_dots').click();
 await expect(page.locator('.abundance-locus').filter({hasText:expected}).first()).toBeVisible();
 await page.locator('#details-menu > summary').click();
 const menu=page.locator('details[data-key="loci:Zm"]');
 await menu.locator('summary').click();
 await expect(menu.locator('label').filter({hasText:expected})).toHaveCount(1);
 await page.locator('#details-menu > summary').click();
 await page.locator('#plot-tab-homologs').click();
 await page.locator('#details-menu > summary').click();
 const choice=page.getByRole('checkbox',{name:'Include '+id,exact:true});
 await expect(choice.locator('..')).toContainText(expected);
});

test('larger Friso groups and shared Nix loci each keep one point per cell measurement', {tag: '@prepared'},async({page,request})=>{
 const release=await (await request.get('/api/v2/release')).json();
 await open(page,['Zm00001d011454']);
 await page.locator('#plot-tab-abundance_dots').click();
 for(const cell of ['BS','M']){
  const id='friso:15:'+cell;
  const lines=page.locator(`[data-label-for="${id}"] text`);
  await expect(lines).toHaveText(['Zm00001d011454 - cah6','Zm00001d044095 - cah3','Zm00001d044096 - cah2']);
  const y=await lines.evaluateAll(nodes=>nodes.map(node=>Number(node.getAttribute('y'))));
  expect([y[1]-y[0],y[2]-y[1]]).toEqual([12,12]);
  await expect(page.locator(`[data-measurement="${id}"]`)).toHaveCount(1);
 }
 const ids=['SEVIR.3G276200','SEVIR.3G315400'];
 const datasets=['nix2026_ribaq_ml','nix2026_ribaq_hl'];
 const raw=await (await request.post('/api/v2/measurements',{data:{identifiers:[ids[0]],datasets}})).json();
 const source=raw.measurements.filter((m:any)=>m.observation_id.endsWith(':6ac7a82226236dee15b69ffc'));
 expect(source).toHaveLength(4);
 await open(page,[ids[0]]);
 await page.locator('#plot-tab-abundance_dots').click();
 for(const condition of ['ml','hl'])for(const cell of ['BS','M']){
  const id=`nix2026_ribaq_${condition}:6ac7a82226236dee15b69ffc:${cell}`;
  const measured=source.find((m:any)=>m.measurement_id===id);
  expect(measured.source_loci.map((g:any)=>g.gene_id).sort()).toEqual(ids);
  if(release.plot_label_revision)await expectCenteredGroup(page,id,ids,'RBCS');
  else await expect(page.locator(`[data-label-for="${id}"] text`)).toHaveText(ids);
  const mark=page.locator(`[data-measurement="${id}"]`);
  await expect(mark).toHaveCount(1);
  await expect(mark).toHaveAccessibleDescription(/A0A4U6VI21;A0A4U6VFU3/);
 }
 if(release.plot_label_revision){
  await page.locator('#datasets-menu > summary').click();
  await page.locator('#no-datasets').click();
  await page.locator('#dataset-options [data-key="dataset:protein"] summary').click();
  for(const dataset of datasets)await page.locator('#dataset-'+dataset).check();
  await page.locator('#datasets-menu > summary').click();
  await page.setViewportSize({width:390,height:844});
  for(const m of source)await expectCenteredGroup(page,m.measurement_id,ids,'RBCS');
  const {xml}=await checkDownloadedLabel(page,`[data-label-for="${source[0].measurement_id}"]`);
  const exported=await page.evaluate(xml=>Array.from(new DOMParser().parseFromString(xml,'image/svg+xml')
   .querySelectorAll('[data-label-for*=":6ac7a82226236dee15b69ffc:"]'),g=>Array.from(g.querySelectorAll('text'),t=>t.textContent)),xml);
  expect(exported).toEqual(source.map(()=>[...ids,'- RBCS']));
  await open(page,[ids[1]]);
  await page.locator('#plot-tab-abundance_dots').click();
  for(const m of source)await expectCenteredGroup(page,m.measurement_id,ids,'RBCS');
 }
});

test('one-sided Nix groups and multi-locus RNA observations keep every mapped source ID per measured cell', {tag: '@prepared'},async({page,request})=>{
 const examples=[
  {query:'SEVIR.1G159600',dataset:'nix2026_ribaq_ml',observation:'nix2026_ribaq_ml:a7b732357355bd0d1f7d18f5',cells:['M'],ids:['SEVIR.1G159600','SEVIR.7G053200']},
  {query:'Zm00001d023318',dataset:'tausta_p9cm',observation:'tausta_p9cm:31',cells:['BS','M'],ids:['Zm00001d023318','Zm00001d023320','Zm00001d023321']},
 ];
 for(const {query,dataset,observation,cells,ids} of examples){
  const source=await (await request.post('/api/v2/measurements',{data:{identifiers:[query],datasets:[dataset]}})).json();
  const measured=source.measurements.filter((m:any)=>m.observation_id===observation && Number.isFinite(m.value));
  expect(measured.map((m:any)=>m.cell_type).sort()).toEqual(cells);
  await page.goto('/?genes='+encodeURIComponent(query));
  await page.locator('#plot-tab-abundance_dots').click();
  await expect(page.locator(`[data-measurement^="${observation}:"]`)).toHaveCount(cells.length);
  await expect(page.locator(`[data-label-for^="${observation}:"]`)).toHaveCount(cells.length);
  for(const m of measured){
   expect(m.source_loci.map((g:any)=>g.gene_id).sort()).toEqual(ids);
   const lines=await page.locator(`[data-label-for="${m.measurement_id}"] text`).allTextContents();
   expect(lines.filter(line=>!line.startsWith('- ')).map(line=>line.split(' - ')[0])).toEqual(ids);
  }
 }
});

test('abundance figure downloads show the two measured maize IDs for a sorghum query', {tag: '@prepared'},async({page})=>{
 await open(page,['Sobic.003G237400']);
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#no-datasets').click();
 await page.locator('#dataset-options [data-key="dataset:single_cell_rna"] summary').click();
 await page.locator('#dataset-bez').check();
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#plot-tab-abundance_dots').click();
 const {xml,text}=await checkDownloadedLabel(page,'.abundance-locus');
 expect(text).toBe('Zm00001d011471');
 expect(xml).toContain('class="abundance-locus">Zm00001d044060</text>');
});

test('both figure formats show only the p-value on desktop and compact dot plots', {tag: '@prepared'},async({page})=>{
 await open(page,['SEVIR.3G276100','SEVIR.1G016600']);
 const cell=page.locator('.p-value[data-query="SEVIR.1G016600"]');
 const value=await cell.getAttribute('data-p');
 for(const width of [1280,390]){
  await page.setViewportSize({width,height:900});
  await expect(cell.locator('text')).toHaveText(['0.165']);
  const {xml,text}=await checkDownloadedLabel(page,`.p-value[data-p="${value}"]`);
  const labels=await page.evaluate(source=>Array.from(
   new DOMParser().parseFromString(source,'image/svg+xml').querySelectorAll('.p-value text'),
   node=>[node.textContent,node.getAttribute('font-weight')]
  ),xml);
  expect(labels).toEqual([['< 0.001','700'],['0.165','400']]);
  expect(text).toBe('0.165');
  expect(xml).not.toMatch(/Cell-type evidence for|Black diamonds|Release date|Hollow symbols show/i);
 }
});

test('the comparison dot figure exports its orthofamily title, representative and source marks', {tag: '@prepared'},async({page})=>{
 await open(page,['SEVIR.4G143500']);
 await page.locator('#similar-genes').check();
 const panel=page.locator('.panel[data-orthogroup="OG0004500"]');
 await expect(panel.locator('.gene-annotation')).toHaveText('PPC');
 const {xml,text}=await checkDownloadedLabel(page,'.gene-label[aria-label="SEVIR.1G020600"]');
 expect(text).toBe('SEVIR.1G020600');
 const exported=await page.evaluate(xml=>{
  const doc=new DOMParser().parseFromString(xml,'image/svg+xml');
  const graph=doc.querySelector('svg[aria-label="Dot plot for OG0004500"]')!;
  return {title:graph.previousElementSibling?.textContent,labels:[...graph.querySelectorAll('.gene-label,.gene-annotation')].map(e=>e.textContent),
   p:graph.querySelector('.p-value text')?.textContent,
   observations:[...graph.querySelectorAll('.point')].map(e=>e.getAttribute('data-observation')).sort()};
 },xml);
 expect(exported.title).toBe('PPC2 annotation matches · Orthofamily: OG0004500');
 expect(exported.labels).toEqual(['SEVIR.1G020600','PPC']);
 expect(exported.p).toBe('0.081');
 expect(exported.observations).toEqual(await panel.locator('.point').evaluateAll(ns=>ns.map(n=>n.getAttribute('data-observation')).sort()));
});

test('both abundance figure formats retain the relationship and orthofamily sections in their dataset', {tag: '@prepared'},async({page})=>{
 await open(page,['SEVIR.4G143500','Zm00001d031850']);
 await page.locator('#plot-tab-abundance_dots').click();
 await page.locator('#datasets-menu > summary').click();await page.locator('#no-datasets').click();
 await page.locator('#dataset-options [data-key="dataset:rna_seq"] summary').click();
 await page.locator('#dataset-chote_rna').check();await page.locator('#datasets-menu > summary').click();
 await page.locator('#family-overlay').check();await page.locator('#similar-genes').check();
 const selector='svg[data-dataset="chote_rna"] .abundance-subheading';
 await expect(page.locator(selector)).toHaveText(['Relationship: Predicted paralog','Orthofamily: OG0004500']);
 const {xml,text}=await checkDownloadedLabel(page,'[data-orthogroup="OG0004500"] .abundance-subheading');
 expect(text).toBe('Orthofamily: OG0004500');
 const groups=await page.evaluate(xml=>Array.from(new DOMParser().parseFromString(xml,'image/svg+xml')
  .querySelectorAll('svg[data-dataset="chote_rna"] .abundance-section'),g=>[g.getAttribute('aria-label'),g.querySelectorAll('.measurement-point').length]),xml);
 expect(groups).toEqual([['Query genes',4],['Relationship: Predicted paralog',2],['Orthofamily: OG0004500',4]]);
});

test('the heatmap SVG and PNG include the orthofamily heading and representative under the assay legend', {tag: '@prepared'},async({page})=>{
 await open(page,['SEVIR.4G143500']);
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#no-datasets').click();
 await page.locator('#dataset-options [data-key="dataset:protein"] summary').click();
 await page.locator('#dataset-nix2026_ribaq_ml').check();
 await page.locator('#datasets-menu > summary').click();
 await page.locator('#plot-tab-heatmap').click();
 await page.locator('#similar-genes').check();
 const section='g[data-orthogroup="OG0004500"]';
 await expect(page.locator('.heatmap-group .panel > p')).toHaveText(['Proteomics']);
 await expect(page.locator(section+' .heat-cell')).toHaveCount(1);
 const {xml}=await checkDownloadedLabel(page,section);
 const figure=await page.evaluate(({xml,section})=>{
  const doc=new DOMParser().parseFromString(xml,'image/svg+xml');
  const family=doc.querySelector(section)!;
  return {
   panels:doc.querySelectorAll('svg[aria-label="protein individual-observation heatmap"]').length,
   titles:[...doc.querySelectorAll('text[font-weight="bold"]')].map(t=>t.textContent),
   labels:[...family.querySelectorAll('.orthofamily-heading,.gene-label,.gene-annotation')].map(t=>t.textContent),
   observations:[...family.querySelectorAll('.heat-cell')].map(cell=>cell.getAttribute('data-observation')),
  };
 },{xml,section});
 expect(figure.panels).toBe(1);
 expect(figure.titles).toEqual(['Proteomics']);
 expect(figure.labels).toEqual(['Orthofamily: OG0004500','SEVIR.1G020600','PPC']);
 expect(figure.observations).toEqual([await page.locator(section+' .heat-cell').getAttribute('data-observation')]);
});

async function checkDownloadedLabel(page:Page,selector:string){
 const downloads:Buffer[]=[];
 for(const format of ['svg','png']){
  await page.locator('#download-figure').click();
  const file=page.waitForEvent('download');await page.locator(`[data-format="${format}"]`).click();
  downloads.push(await readFile((await (await file).path())!));
 }
 const xml=downloads[0].toString();
 const pixels=await page.evaluate(async({xml,png,selector})=>{
  const doc=new DOMParser().parseFromString(xml,'image/svg+xml');
  const row=doc.querySelector(selector)!;
  const text=row.textContent!;row.remove();
  async function raster(url:string,scale:number){
   const img=new Image();img.src=url;await img.decode();
   const canvas=document.createElement('canvas');canvas.width=img.width*scale;canvas.height=img.height*scale;
   const ctx=canvas.getContext('2d')!;ctx.scale(scale,scale);ctx.drawImage(img,0,0);
   return ctx.getImageData(0,0,canvas.width,canvas.height).data;
  }
  const svg=(s:string)=>raster('data:image/svg+xml;charset=utf-8,'+encodeURIComponent(s),2);
  const [original,without,exported]=await Promise.all([svg(xml),svg(new XMLSerializer().serializeToString(doc)),raster(png,1)]);
  let changed=0,matched=0;
  for(let i=0;i<original.length;i++)if(original[i]!==without[i]){changed++;if(original[i]===exported[i])matched++;}
  return {text,changed,matched};
 },{xml,selector,png:'data:image/png;base64,'+downloads[1].toString('base64')});
 expect(pixels.changed).toBeGreaterThan(100);expect(pixels.matched).toBe(pixels.changed);
 return {xml,text:pixels.text};
}

test('wide heatmap and abundance files reopen at native panel scale',{tag:'@prepared'},async({page})=>{
 await open(page,['Zm00001d046170','SEVIR.4G143500']);
 for(const mode of ['heatmap','abundance_dots']){
  await page.locator('#plot-tab-'+mode).click();
  await expect(page.locator('#download-figure')).toBeEnabled();
  const panels=await page.locator('.panel > svg').evaluateAll(nodes=>nodes.map(n=>({
   box:n.getAttribute('viewBox'),label:n.getAttribute('aria-label'),
   axes:[...n.querySelectorAll('text')].map(t=>t.textContent)
  })));
  const legends=await page.locator('.legend > span').allTextContents();
  const bytes:Buffer[]=[];
  for(const format of ['svg','png']){
   await page.locator('#download-figure').click();
   const pending=page.waitForEvent('download');
   await page.locator('[data-format="'+format+'"]').click();
   const file=await pending;
   const path=test.info().outputPath(mode+'.'+format);
   await file.saveAs(path);
   bytes.push(await readFile(path));
   await test.info().attach(mode+'.'+format,{path,contentType:format==='svg'?'image/svg+xml':'image/png'});
  }
  const decoded=await page.evaluate(async({xml,png})=>{
   const doc=new DOMParser().parseFromString(xml,'image/svg+xml'),root=doc.documentElement;
   const width=Number(root.getAttribute('width')),height=Number(root.getAttribute('height'));
   const nested=[...root.querySelectorAll('g > svg[viewBox]')].filter(n=>n.hasAttribute('role'));
   const reopened=nested.map(n=>({box:n.getAttribute('viewBox'),label:n.getAttribute('aria-label'),
    axes:[...n.querySelectorAll('text')].map(t=>t.textContent)}));
   const image=new Image();image.src='data:image/png;base64,'+png;await image.decode();
   const vector=new Image();vector.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(xml);await vector.decode();
   const canvas=document.createElement('canvas');canvas.width=image.width;canvas.height=image.height;
   const ctx=canvas.getContext('2d')!;ctx.scale(2,2);ctx.drawImage(vector,0,0);
   const pixels=()=>ctx.getImageData(0,0,canvas.width,canvas.height).data;
   const reference=pixels();ctx.resetTransform();ctx.drawImage(image,0,0);
   const actual=pixels();
   return {width,height,raster:[image.width,image.height],samePixels:reference.every((v,i)=>v===actual[i]),
    panels:reopened,native:nested.every(n=>n.getAttribute('width')===n.getAttribute('viewBox')!.split(' ')[2]),
    legend:root.querySelector('.figure-legend')?.textContent};
  },{xml:bytes[0].toString(),png:bytes[1].toString('base64')});
  expect(decoded.width).toBeGreaterThan(1000);
  expect(decoded.panels).toEqual(panels);
  expect(decoded.native).toBe(true);
  expect(decoded.raster).toEqual([decoded.width*2,decoded.height*2]);
  expect(decoded.samePixels).toBe(true);
  for(const label of legends)expect(decoded.legend).toContain(label);
  expect(panels.some(p=>p.axes.some(t=>mode==='heatmap'?t==='Maize':t?.startsWith('Abundance (')))).toBe(true);
  await test.info().attach(mode+'-dimensions',{body:JSON.stringify(decoded),contentType:'application/json'});
 }
});

test('reviewed plastid entries keep the maize name and the unnamed Setaria source locus',{tag:'@prepared'},async({page,request})=>{
 for(const [id,code] of [['ZemaCp032','rbcL'],['Sv:KT289405.1:ALF36136.1',null]] as const){
  const evidence=await (await request.post('/api/v2/query',{data:{identifiers:[id]}})).json();
  const result=evidence.evidence.results[0],gene=result.genes.find((g:any)=>g.gene_id===id);
  expect(gene.plot_code).toBe(code);
  await page.goto('/?genes='+encodeURIComponent(id));
  await expect(page.locator('#status')).toContainText('1 of 1');
  await expect(page.locator('#plot-tab-homologs')).toBeHidden();
  await page.locator('#plot-tab-abundance_dots').click();
  const labels=await page.locator('.abundance-locus').allTextContents();
  expect(labels).toContain(code?id+' - '+code:id);
  await test.info().attach(id.split(':')[0]+'-label',{body:JSON.stringify({id,code,labels}),contentType:'application/json'});
 }
});

test('opens a saved plot with centered Friso and Nix lanes',{tag:['@prepared','@cross-browser']},async({page,request})=>{
   const {release_id}=await (await request.get('/api/v2/release')).json();
   const errors:string[]=[];
   page.on('pageerror',err=>errors.push(err.message));
   const params=new URLSearchParams({genes:'SEVIR.1G016600,SEVIR.3G276200',
    selection:JSON.stringify({release_id,plot:'abundance_dots',datasets:['friso','nix2026_ribaq_ml']})});
   await page.goto('/?'+params);
   await expect(page.locator('#plot-tab-abundance_dots')).toHaveAttribute('aria-selected','true');
   for(const cell of ['M','BS']){
    await expectCenteredGroup(page,'friso:441:'+cell,['Zm00001d016134','Zm00001d053432'],'PetC (ris1, ris2)');
    await expectCenteredGroup(page,'nix2026_ribaq_ml:6ac7a82226236dee15b69ffc:'+cell,['SEVIR.3G276200','SEVIR.3G315400'],'RBCS');
   }
   expect(errors).toEqual([]);
});

test('Homologs and source-locus labels include maize copy and plastid evidence',{tag:'@prepared'},async({request})=>{
 const {release_id}=await (await request.get('/api/v2/release')).json();
 const family=await (await request.get('/api/v2/homology/alignment',{params:{group_id:'OG0018424',plot_labels:'1',release_id}})).json();
 const maize=family.rows.filter((r:{species:string})=>r.species==='Zm');
 expect(maize.length).toBeGreaterThan(0);
 for(const r of maize)expect(Object.hasOwn(family.plot_codes,r.gene)).toBe(true);
 const result=await (await request.post('/api/v2/query',{data:{identifiers:['ZemaCp032'],release_id}})).json();
 const loci=result.measurements.flatMap((m:{source_loci:unknown[]})=>m.source_loci).filter((g:{gene_id:string})=>g.gene_id==='ZemaCp032');
 expect(loci.length).toBeGreaterThan(0);
 for(const locus of loci)expect(locus).toMatchObject({compartment:'organellar',plot_code:'rbcL'});
});
