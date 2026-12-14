import {fileURLToPath} from 'node:url';
import {csvRows} from './csv-rows';
import {readFile} from 'node:fs/promises';
import {checkTarget} from '../scripts/browser-preflight.mjs';
import {test,expect,type Page} from '@playwright/test';
import AxeBuilder from '@axe-core/playwright';
import landingGenes from '../../config/landing-genes.json' with {type:'json'};
const pgrQueries=['PGR5','PGRL1alpha','PGRL1beta'];
async function expectFigureLegend(page:Page,xml:string){
 const keys=await page.evaluate(source=>{
  const doc=new DOMParser().parseFromString(source,'image/svg+xml');
  const describe=(element:Element,exported:boolean)=>{
   const icon=element.querySelector('svg')!;
   const label=exported?element.querySelector(':scope > text')!:element;
   return {
    label:label.textContent!.trim(),species:element.getAttribute('data-species'),
    colour:exported?element.getAttribute('color'):getComputedStyle(element).color,
    viewBox:icon.getAttribute('viewBox'),
    marks:Array.from(icon.children,mark=>[mark.localName,...Array.from(mark.attributes,a=>[a.name,a.value]).sort()]),
   };
  };
  return {screen:Array.from(document.querySelectorAll('.legend > span'),el=>describe(el,false)),
   figure:Array.from(doc.querySelectorAll('.figure-legend > g'),el=>describe(el,true))};
 },xml);
 expect(keys.screen.length).toBeGreaterThan(0);
 expect(keys.figure).toEqual(keys.screen);
 expect(xml).not.toMatch(/Cell-type evidence for|Black diamonds|Release date|Hollow symbols show/i);
}
async function fixtureRenderer(page:any){
 if(!(await (await page.request.get('/api/v2/release')).json()).prepared_reference)return;
 await page.route('**/api/v2/release',async (route:any)=>{
  const response=await route.fetch();
  await route.fulfill({response,json:{...await response.json(),prepared_reference:false}});
 });
 await page.route('**/',async (route:any)=>route.fulfill({contentType:'text/html',body:await readFile(new URL('../dist/index.html',import.meta.url))}));
}
function queryUrl(queries?:string[]) {
 const ids = queries ?? (test.info().project.name === 'synthetic' ? ['ZmSYNTHETIC0','ZmSYNTHETIC1','SvSYNTHETIC0'] : []);
 return ids.length ? '/?genes=' + encodeURIComponent(ids.join(',')) : '/';
}
async function ready(page:any,queries?:string[]){await page.goto(queryUrl(queries),{waitUntil:'domcontentloaded'});await expect(page.locator('#status')).toContainText('3 of 3');await expect(page.getByRole('tablist',{name:'Plot'}).getByRole('tab').first()).toBeEnabled();await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');}
test('search suggests actual loci', {tag: '@both'},async({page})=>{
 await ready(page);await page.locator('#identifiers').fill('pepc');
 await expect(page.locator('#gene-suggestions button').first()).toBeVisible();
 await expect(page.locator('#gene-suggestions')).not.toContainText('carboxylase kinase');
 const id=(await page.locator('#gene-suggestions button').first().getAttribute('data-selection-id'))!;
 await page.locator('#gene-suggestions button').first().focus();await page.keyboard.press('Enter');await expect(page.locator('#identifiers')).toHaveValue(id);
 await page.locator('#search button[type="submit"]').click();await expect(page.locator('#status')).toContainText('1 of 1');
});
test('the values table and expanded CSV share the same log₂ (BS/M) observations', {tag: '@prepared'},async({page})=>{
 const response=page.request.post('/api/v2/availability',{data:{identifiers:landingGenes.map(g=>g.gene_id),include_context_markers:true}});
 await ready(page);
 const {evidence,measurements}=await (await response).json();
 const release=await (await page.request.get('/api/v2/release')).json();
 const label=(id:string)=>release.datasets.find((d:any)=>d.dataset_id===id).label;
 const details=page.locator('.evidence-table');
 await details.getByText('Show log₂ (BS/M) values',{exact:true}).click();
 const columns=['Query','Locus','Species','Value','Dataset'];
 expect(await details.getByRole('columnheader').allTextContents()).toEqual(columns);
 const tableRows=await details.locator('tbody tr').evaluateAll(rows=>rows.map(row=>Array.from((row as HTMLTableRowElement).cells,cell=>cell.textContent)));
 expect(tableRows.length).toBeGreaterThan(0);
 await expect(page.locator('#panels').getByText('log₂ (BS/M)',{exact:true}).first()).toBeVisible();
 for(const plot of ['dots','heatmap','abundance_dots']){
  await page.locator('#plot-tab-'+plot).click();
  await expect(page.locator('#panels svg').first()).toBeVisible();
  if(plot==='dots')await expect(details).toBeVisible();
  else await expect(details).toBeHidden();
  const downloadPromise=page.waitForEvent('download');
  await page.locator('#download-csv').click();
  const csv=csvRows(await readFile((await (await downloadPromise).path())!,'utf8'));
  const header=csv.shift()!;
  expect(header).toEqual(['Query','Locus','Species','log2 (BS/M)','Dataset','M abundance','BS abundance','Abundance unit','Source feature','Test rule','P-value','Q-value','Significance','Quantity','Condition']);
  const effects=csv.filter(row=>row[3]!=='');
  expect(effects.map(([gene,locus,species,value,dataset])=>[gene,locus,species,Number(value).toFixed(2).replace(/^-0\.00$/,'0.00').replace(/^-/,'−'),dataset])).toEqual(tableRows);
  const selected=evidence.results.flatMap((result:any)=>result.points.map((point:any)=>({query:result.input,point})));
  const expected=selected.flatMap(({query,point}:any)=>measurements.filter((m:any)=>m.observation_id===point.observation_id && Number.isFinite(m.value)).map((m:any)=>JSON.stringify([query,label(m.dataset_id),m.cell_type,m.value,m.unit]))).sort();
  const actual=csv.flatMap(row=>['M','BS'].flatMap((cell,i)=>row[5+i]===''?[]:[JSON.stringify([row[0],row[4],cell,Number(row[5+i]),row[7]])])).sort();
  expect(actual).toEqual(expected);
 }
 await page.locator('#plot-tab-homologs').click();
 await expect(details).toBeHidden();
 await expect(page.locator('#datasets-menu')).toBeHidden();
 await page.locator('#plot-tab-dots').click();
 await expect(page.locator('#datasets-menu > summary')).toBeVisible();
 await expect(details).toBeVisible();
});
test('visible Friso CSV keeps the locus of each plotted query in either order', {tag: '@prepared'},async({page})=>{
 const loci=['Zm00001d031850','Zm00001d049883'];
 for(const ids of [loci,[...loci].reverse()]){
  await page.goto('/?genes='+ids.join(','));
  await expect(page.locator('#status')).toContainText('2 of 2');
  await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
  const download=page.waitForEvent('download');
  await page.locator('#download-csv').click();
  const rows=csvRows(await readFile((await (await download).path())!,'utf8'));
  const group=rows.filter(row=>row[4].includes('Friso') && row[8]==='Group 97');
  expect(group.map(row=>[row[0],row[1]]).sort()).toEqual(loci.map(id=>[id,id]));
  expect(group.map(row=>[Number(row[3]),Number(row[5]),Number(row[6]),row[7]])).toEqual(
   loci.map(()=>[-0.15115156720542186,1.0349267064906462,0.9319839612342905,'nSAF × 1000']));
 }
});
test('figure exports and accessible source details remain available', {tag: '@prepared'},async({page})=>{
 await ready(page);
 await page.locator('#plot-tab-heatmap').click();
 const columns=page.locator('.heatmap-group').first().locator('.heatmap-column');
 await expect(columns.nth(0).locator('.panel > p')).toHaveText(['RNA-seq']);
 await expect(columns.nth(1).locator('.panel > p')).toHaveText(['Single-cell RNA-seq','Proteomics','Ribo-seq']);
 const headers=page.locator('.heatmap-group .panel > p > strong');
 await expect(headers).toHaveCount(4);
 for(const header of await headers.all())await expect(header).toHaveCSS('font-weight','700');
 const legend=page.getByRole('group',{name:'Plot legend'});
 for(const [label,colour] of [['Mesophyll (M)','#d62728'],['Bundle sheath (BS)','#0072b2']]){
  await expect(legend.locator('span').filter({hasText:label}).locator('circle')).toHaveAttribute('fill',colour);
 }
 await expect(legend).not.toContainText(/grey|\(\+\)|\(−\)/);
 for(const format of ['SVG · vector','PNG · image']){
  await page.locator('#download-figure').click();
  const downloaded=page.waitForEvent('download');
  await page.getByRole('button',{name:format}).click();
  const figure=await downloaded;
  expect(figure.suggestedFilename()).toMatch(/wimp-figure\.(svg|png)/);
  if(format.startsWith('SVG')){
   const svg=await readFile((await figure.path())!,'utf8');
   const boldHeadings=await page.evaluate(xml=>Array.from(new DOMParser().parseFromString(xml,'image/svg+xml').querySelectorAll('text[font-weight="bold"]'),n=>n.textContent),svg);
   expect(boldHeadings).toEqual(['RNA-seq','Single-cell RNA-seq','Proteomics','Ribo-seq']);
   expect(svg).toContain('log₂ (BS/M) heatmap');
   await expectFigureLegend(page,svg);
   expect(svg).not.toContain('grey at zero');
   expect(svg).toContain('hsl(0,60%');
  }
 }
 await page.locator('.heat-cell').first().focus();await expect(page.getByRole('tooltip')).toContainText('log₂ (BS/M)');
 await expect(page.getByRole('tooltip')).not.toContainText('scripts/cache/');
 await page.keyboard.press('Escape');
 await expect(page.locator('.evidence-table')).toBeHidden();
 await page.locator('#plot-tab-dots').click();
 await page.locator('.evidence-table summary').click();expect(await page.locator('#evidence-body tr').count()).toBeGreaterThan(0);
 expect(await page.locator('.evidence-table').evaluate(e=>e.previousElementSibling?.id==='controls')).toBe(true);
});
test('scientific notation uses subscripts on screen and in figure downloads', {tag: '@both'},async({page},testInfo)=>{
 await fixtureRenderer(page);
 await page.route('**/api/v2/availability',async route=>{
  const response=await route.fetch();
  const data=await response.json();
  const result=data.evidence.results[0];
  result.input='C4 PGR5';
  for(const lookup of result.lookup_provenance||[]){
   lookup.requested_id=lookup.selection_id='C4 PGR5';
   delete lookup.matched_symbol;
  }
  for(const gene of result.genes){
   gene.symbol=null;
   gene.plot_code='C4 PGR5';
   gene.gene_name='C4 PGR5';
   gene.display_label='C4 PGR5';
   gene.display_label_source='Nix';
  }
  data.views.flatMap((view:any)=>view.plots).find((plot:any)=>plot.id==='dots').label='log2(BS/M)';
  await route.fulfill({response,json:data});
 });
 await ready(page);
 await expect(page.locator('meta[name="description"]')).toHaveAttribute('content',/C₄ plants/);
 await expect(page.locator('#plot-hint-dots')).toHaveText('log₂ (BS/M)');
 await expect(page.locator('.gene-annotation').first()).toHaveText('C₄ PGR5');
 await expect(page.locator('#panels').getByText('log₂ (BS/M)',{exact:true})).toBeVisible();
 await page.locator('.point').first().focus();
 await expect(page.getByRole('tooltip')).toContainText('C₄ PGR5');
 await page.keyboard.press('Escape');
 let savedSvg='';
 for(const format of ['svg','png']){
  await page.locator('#download-figure').click();
  const downloaded=page.waitForEvent('download');
  await page.locator(`[data-format="${format}"]`).click();
  const figure=await downloaded;
  expect(figure.suggestedFilename()).toBe(`wimp-figure.${format}`);
  const path=testInfo.outputPath(figure.suggestedFilename());
  await figure.saveAs(path);
  const file=await readFile(path);
  if(format==='svg'){
   const xml=file.toString('utf8');
   savedSvg=xml;
   expect(xml).toContain('C₄ PGR5');
   expect(xml).toContain('log₂ (BS/M)');
   expect(xml).toContain('Mesophyll (−)');
   expect(xml).toContain('Bundle sheath (+)');
   expect(xml).not.toMatch(/\bC4\b|\blog2\b/);
  }else{
   expect(file.subarray(0,8).toString('hex')).toBe('89504e470d0a1a0a');
   expect(file.readUInt32BE(16)).toBeGreaterThan(0);
   expect(file.readUInt32BE(20)).toBeGreaterThan(0);
   const glyphs=await page.evaluate(async({svg,png})=>{
    async function pixels(url:string,scale:number){
     const image=new Image();image.src=url;await image.decode();
     const canvas=document.createElement('canvas');
     canvas.width=image.naturalWidth*scale;canvas.height=image.naturalHeight*scale;
     const ctx=canvas.getContext('2d')!;ctx.scale(scale,scale);ctx.drawImage(image,0,0);
     return ctx.getImageData(0,0,canvas.width,canvas.height).data;
    }
    const raster=(xml:string)=>pixels('data:image/svg+xml;charset=utf-8,'+encodeURIComponent(xml),2);
    const pngPixels=await pixels(png,1), reference=await raster(svg);
    return Promise.all([['₂','2'],['₄','4']].map(async([sub,plain])=>{
     const alternative=await raster(svg.replaceAll(sub,plain));
     let changed=0,matched=0;
     for(let i=0;i<reference.length;i+=4){
      if(Math.abs(reference[i]-alternative[i])<20)continue;
      changed++;if(Math.abs(reference[i]-pngPixels[i])<=1)matched++;
     }
     return {changed,matched};
    }));
   },{svg:savedSvg,png:'data:image/png;base64,'+file.toString('base64')});
   for(const glyph of glyphs){expect(glyph.changed).toBeGreaterThan(10);expect(glyph.matched).toBe(glyph.changed);}
  }
 }
});
test('an expression plant with no gene choices shows only its heading', {tag: '@both'},async({page})=>{
 await fixtureRenderer(page);
 await page.route('**/api/v2/availability',async route=>{
  const response=await route.fetch(), data=await response.json();
  for(const option of data.plant_options)option.genes=option.genes.filter((gene:{species:string})=>gene.species!=='Sv');
  await route.fulfill({json:data});
 });
 await ready(page);
 const plant=page.locator('#species-options [data-key="loci:Sv"]');
 await expect(plant.locator('summary')).toContainText(/Setaria/i);
 await expect(plant.locator(':scope > *')).toHaveCount(1);
 const assay=page.locator('#dataset-options [data-key="dataset:rna_seq"]');
 expect(await assay.locator('input').count()).toBeGreaterThan(0);
 await expect(assay.locator('.bulk button')).toHaveText(['Select all','Clear']);
});

test('empty selections, excluded plants and request failures remain recoverable', {tag: '@prepared'},async({page})=>{
 await fixtureRenderer(page);
 await ready(page);await page.locator('#details-menu > summary').click();
 const maize=page.locator('#species-options details[data-key="loci:Zm"]');
 await maize.locator('summary').click();
 const geneCount=await maize.locator('input:checked').count();
 expect(geneCount).toBeGreaterThan(1);
 await maize.getByRole('button',{name:'Clear Maize genes'}).click();
 await expect(maize.locator('input:checked')).toHaveCount(0);
 await expect(page.locator('.point[data-species="Zm"]')).toHaveCount(0);
 await maize.locator('input').first().check();
 await expect(maize.locator('input:checked')).toHaveCount(1);
 await maize.getByRole('button',{name:'Select all Maize genes'}).click();
 await expect(maize.locator('input:checked')).toHaveCount(geneCount);
 await page.locator('#datasets-menu > summary').click();await page.locator('#no-datasets').click();await expect(page.locator('#status')).toContainText('No displayable');
 await expect(page.getByRole('tablist',{name:'Plot'}).getByRole('tab')).toHaveCount(2);await expect(page.getByRole('tab',{name:'Homologs Tree & alignment',exact:true})).toBeVisible();await expect(page.getByRole('tab',{name:'Expression plots Dataset filters',exact:true})).toBeVisible();
 await page.locator('#plot-tab-homologs').click();await expect(page.locator('#datasets-menu')).toBeHidden();
 await page.getByRole('tab',{name:'Expression plots Dataset filters',exact:true}).click();await expect(page.locator('#datasets-menu')).toBeVisible();
 await expect(page.locator('#evidence-body tr')).toHaveCount(0);
 await expect(page.locator('#download-csv')).toBeEnabled();
 await page.locator('#all-datasets').click();await expect(page.getByRole('tab',{name:'Dot plot log₂ (BS/M)',exact:true})).toBeVisible();
 await page.locator('#plot-tab-dots').click();await expect(page.locator('#panels svg').first()).toBeVisible();
 await page.route('**/api/v2/availability',route=>route.fulfill({status:503,json:{detail:'Fixture outage'}}));
 await page.locator('#search button[type="submit"]').click();await expect(page.locator('#status')).toContainText('Evidence refresh failed');await expect(page.getByRole('tablist',{name:'Plot'}).getByRole('tab')).toHaveCount(0);
 await expect(page.locator('#evidence-body tr')).toHaveCount(0);
 await expect(page.locator('#download-csv')).toBeDisabled();
 await page.unroute('**/api/v2/availability');await page.locator('#search button[type="submit"]').click();await expect(page.locator('#panels svg').first()).toBeVisible();
});
for(const {values,expected} of [{values:[-100,1,2],expected:[2,1,0]},{values:[-2,-1,100],expected:[0,1,2]},{values:[-2,0,2],expected:[0,1,2]}])test(`median ordering and sign colours: ${values}`, {tag: '@both'},async({page})=>{
 await fixtureRenderer(page);
 await page.route('**/api/v2/availability',async route=>{
  const response=await route.fetch();const data=await response.json();const r=data.evidence.results[0],p=r.points.find((p:any)=>p.dataset_id==='denton');
  r.points=values.map((effect,i)=>({...p,effect,observation_id:'fixture:'+i,feature_id:'fixture:'+i}));data.evidence.results=[r];
  data.plot_support={heatmap:{species:['Zm'],observation_ids:r.points.map((p:any)=>p.observation_id),measurement_ids:[]}};
  data.views=[{id:'direct_M_BS',label:'Direct M/BS',plots:[{id:'heatmap',label:'Heatmap'}]}];data.plant_options=[];data.measurements=[];
  await route.fulfill({json:data});
 });
 await page.goto(queryUrl());await expect(page.locator('.heat-cell')).toHaveCount(3);
 const cells=page.locator('.heat-cell');expect(await cells.evaluateAll(nodes=>nodes.map(n=>n.getAttribute('data-observation')))).toEqual(expected.map(i=>'fixture:'+i));
 for(const [index,source] of expected.entries()){
  const effect=values[source];
  const fill=effect===0?'#f2f2f2':new RegExp('^hsl\\('+(effect>0?205:0)+',');
  await expect(cells.nth(index).locator('rect')).toHaveAttribute('fill',fill);
 }
});
test('equal effects retain one reachable point per observation beside the diamond', {tag: '@both'},async({page})=>{
 await fixtureRenderer(page);
 await page.route('**/api/v2/availability',async route=>{
  const payload=await (await route.fetch()).json(), r=payload.evidence.results[0];
  const source=r.points.find((p:any)=>p.dataset_id==='denton');
  r.points=Array.from({length:8},(_,i)=>({...source,observation_id:'same:'+i,effect:1}));
  r.summary={mean:1,se:0,n:1,observation_ids:r.points.map((p:any)=>p.observation_id)};
  payload.evidence.results=[r];payload.measurements=[];payload.plant_options=[];
  payload.plot_support={dots:{species:['Zm'],observation_ids:r.summary.observation_ids,measurement_ids:[]}};
  payload.views=[{id:'direct_M_BS',label:'Direct M/BS',plots:[{id:'dots',label:'Dots'}]}];
  await route.fulfill({json:payload});
 });
 await page.goto(queryUrl());
 const marks=page.locator('.point');
 await expect(marks).toHaveCount(8);
 await marks.first().scrollIntoViewIfNeeded();
 const positions=await marks.evaluateAll(nodes=>nodes.map(node=>{
  const box=node.getBoundingClientRect(),x=box.x+box.width/2,y=box.y+box.height/2;
  return {x,y,reachable:document.elementFromPoint(x,y)===node};
 }));
 expect(new Set(positions.map(p=>p.x)).size).toBe(1);
 expect(new Set(positions.map(p=>p.y)).size).toBe(8);
 expect(positions.every(p=>p.reachable)).toBe(true);
});
for(const width of [320,390,768,1440])test(`accessible plots at ${width}px`, {tag: '@prepared'},async({page})=>{
 await page.setViewportSize({width,height:1000});await ready(page);
 const tabs=page.getByRole('tablist',{name:'Plot'}).getByRole('tab');
 await expect(tabs).toHaveCount(4);
 const targets=await tabs.evaluateAll(nodes=>nodes.map(n=>n.getBoundingClientRect().toJSON()));
 expect(new Set(targets.map(r=>Math.round(r.top))).size).toBe(width<=680?2:1);
 expect(new Set(targets.map(r=>Math.round(r.left))).size).toBe(width<=680?2:4);
 expect(targets.every(r=>r.width>=44 && r.height>=44 && r.left>=0 && r.right<=width)).toBe(true);
 const plotArea=(await page.locator('#results').boundingBox())!;
 expect(targets[0].left).toBeCloseTo(plotArea.x,0);
 expect(targets.at(-1)!.right).toBeCloseTo(plotArea.x+plotArea.width,0);
 expect(targets[1].left-targets[0].right).toBeCloseTo(width<=680?8:16,0);
 for(const target of targets)expect(target.width).toBeCloseTo(targets[0].width,0);
 for(const mode of ['dots','heatmap','abundance_dots']){
  await page.locator('#plot-tab-'+mode).click();expect(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth)).toBe(true);
  const titleLines=await tabs.locator('.title').evaluateAll(titles=>titles.map(title=>{
   const range=new Range();range.selectNodeContents(title);return range.getClientRects().length;
  }));
  expect(titleLines).toEqual([1,1,1,1]);
 }
 expect((await new AxeBuilder({page}).analyze()).violations).toEqual([]);
 if(width===390||width===1440)await page.screenshot({path:`../.local/production-views-${width}.png`,fullPage:true});
});

test('arrow keys preview plot tabs and activation preserves expression filters', {tag: '@prepared'},async({page,context})=>{
 await ready(page);
 const list=page.getByRole('tablist',{name:'Plot'});
 const tab=(name:string)=>list.getByRole('tab',{name:new RegExp('^'+name+' ')});
 for(const [name,description] of [['Dot plot','log₂ (BS/M)'],['Heatmap','log₂ (BS/M)'],['Abundances','M and BS'],['Homologs','Tree & alignment']]){
  await expect(tab(name)).toHaveAccessibleName(name+' '+description);
 }
 const highLight=page.locator('input[data-selection-key="dataset:nix2026_ribaq_hl"]');
 await highLight.evaluate(input=>{for(let parent=input.parentElement;parent;parent=parent.parentElement)if(parent instanceof HTMLDetailsElement)parent.open=true;});
 await highLight.uncheck();
 await expect(page.locator('#dataset-selection-count')).toHaveText('12 out of 14 Datasets selected');
 await expect(page.locator('.point[data-dataset="nix2026_ribaq_hl"]')).toHaveCount(0);
 const before=await page.locator('.point').evaluateAll(nodes=>nodes.map(n=>n.getAttribute('data-observation')));
 const calls:string[]=[];
 context.on('request',request=>{if(request.url().includes('/api/v2/'))calls.push(request.url());});
 await tab('Dot plot').focus();
 await page.keyboard.press('ArrowLeft');
 await expect(tab('Homologs')).toBeFocused();
 await expect(tab('Dot plot')).toHaveAttribute('aria-selected','true');
 await page.keyboard.press('Tab');
 await expect(page.getByRole('tabpanel',{name:'Dot plot log₂ (BS/M)'})).toBeFocused();
 await page.keyboard.press('Shift+Tab');
 await expect(tab('Dot plot')).toBeFocused();
 await page.keyboard.press('ArrowRight');
 await expect(tab('Heatmap')).toBeFocused();
 await page.keyboard.press('Enter');
 await expect(page.getByRole('tabpanel',{name:'Heatmap log₂ (BS/M)'}).locator('.heat-cell').first()).toBeVisible();
 await page.keyboard.press('ArrowRight');
 await page.keyboard.press('Space');
 await expect(page.getByRole('tabpanel',{name:'Abundances M and BS'}).locator('.measurement-point').first()).toBeVisible();
 await page.keyboard.press('End');
 await expect(tab('Homologs')).toBeFocused();
 expect(calls).toEqual([]);
 await page.keyboard.press('Enter');
 await expect(page.getByRole('tabpanel',{name:'Homologs Tree & alignment'}).locator('.msa-range')).toContainText(/Columns/);
 await page.keyboard.press('Home');
 await page.keyboard.press('Enter');
 await expect(page.getByRole('tabpanel',{name:'Dot plot log₂ (BS/M)'})).toBeVisible();
 await expect(highLight).not.toBeChecked();
 expect(await page.locator('.point').evaluateAll(nodes=>nodes.map(n=>n.getAttribute('data-observation')))).toEqual(before);
});

test('individual overview restores average and hollow single-cell markers', {tag: '@prepared'},async({page})=>{
 const response=page.request.post('/api/v2/availability',{data:{identifiers:pgrQueries,include_context_markers:true}});await ready(page,pgrQueries);
 const snapshot=await(await response).json();const first=snapshot.evidence.results[0];
 await expect(page.locator('.summary-point')).toHaveCount(3);
 expect(Number(await page.locator('.summary-point').first().getAttribute('data-mean'))).toBeCloseTo(first.summary.mean,12);
 const marker=page.locator('.point[data-dataset="bez"]').first();await expect(marker).toBeVisible();await expect(marker).toHaveAttribute('fill','white');
 const checkDotLegend=async(singleCell:boolean)=>{
  await expect(page.locator('.legend .mean-key')).toHaveText('Average');
  await expect(page.locator('.legend > span').filter({hasText:'Single-cell RNA-seq'})).toHaveCount(singleCell?1:0);
  const pending=page.waitForEvent('download');
  await page.locator('#download-figure').click();await page.locator('[data-format="svg"]').click();
  const xml=await readFile((await(await pending).path())!,'utf8');
  await expectFigureLegend(page,xml);
 };
 await checkDotLegend(true);
 await marker.focus();await expect(page.locator('#tooltip')).toContainText('Single-cell re-analysis');
 await page.locator('.summary-point').first().focus();await expect(page.locator('#tooltip')).toContainText(first.evidence_policy==='december-8020'?'datasets, weighted equally':'visible observations, weighted equally');
 await page.locator('#plot-tab-abundance_dots').click();await expect(page.locator('.summary-point')).toHaveCount(0);
 await page.locator('#plot-tab-heatmap').click();expect(await page.locator('.heat-cell[data-observation^="bez:"]').count()).toBeGreaterThan(0);
 await expect(page.locator('.heat-cell[data-observation^="bez:"] [data-marker-shape]')).toHaveCount(0);
 const singleCellHeaders=page.locator('svg[aria-label="single_cell_markers individual-observation heatmap"] > [data-marker-shape]');
 for(const header of await singleCellHeaders.all())await expect(header).toHaveAttribute('fill','white');
 await page.locator('#plot-tab-dots').click();await expect(page.locator('.summary-point')).toHaveCount(3);
 const single=first.points.filter((point:any)=>point.dataset_id==='bez'&&point.contributes_to_summary);
 expect(single.map((p:any)=>p.source_json.Gene_ID_B73v4).sort()).toEqual(['Zm00001d031850','Zm00001d049883']);
 const checkbox=page.locator('#dataset-options label').filter({hasText:'Bezrutczyk'}).locator('input');
 await checkbox.evaluate(input=>{for(let node=input.parentElement;node;node=node.parentElement){if(node instanceof HTMLDetailsElement)node.open=true;}});
 await checkbox.uncheck();
 await expect(page.locator('.point[data-dataset="bez"]')).toHaveCount(0);
 await checkDotLegend(false);
 const removedCount=first.evidence_policy==='december-8020'?1:single.length;
 const removedValue=single.reduce((sum:number,p:any)=>sum+p.effect,0)*removedCount/single.length;
 await expect(page.locator('.summary-point').first()).toHaveAttribute('data-n',String(first.summary.n-removedCount));
 expect(Number(await page.locator('.summary-point').first().getAttribute('data-mean'))).toBeCloseTo((first.summary.mean*first.summary.n-removedValue)/(first.summary.n-removedCount),12);
});

test('Nix conditions retain their loci, test rules and separate average contributions', {tag: '@prepared'},async({page})=>{
 const meta=await(await page.request.get('/api/v2/release')).json();
 const ids=meta.datasets.map((d:any)=>d.dataset_id);
 const defaults=await(await page.request.post('/api/v2/evidence',{data:{identifiers:['PGR5']}})).json();
 const all=await(await page.request.post('/api/v2/evidence',{data:{identifiers:['PGR5'],datasets:ids}})).json();
 const first=all.results[0];
 await ready(page,pgrQueries);
 const checkbox=page.locator('input[data-selection-key="dataset:nix2026_ribaq_hl"]');
 const menu=page.locator('#datasets-menu');
 await menu.locator(':scope > summary').click();
 await expect(menu.locator('#dataset-options > :first-child > summary')).toHaveText('RNA-seq 7 of 7 selected');
 await expect(menu.locator('label').filter({hasText:/Nix.*600/})).toHaveCount(1);
 await menu.getByText('Proteomics',{exact:true}).click();
 await expect(checkbox).toBeVisible();
 await expect(checkbox).toBeChecked();
 expect(meta.selection_revision).toBe('2026-12-05-all-public');
 expect([...meta.default_datasets].sort()).toEqual([...ids].sort());
 expect(defaults.results).toEqual(all.results);
 await expect(page.locator('#status')).toContainText('159 records found');
 await expect(page.locator('#dataset-selection-count')).toHaveText('14 out of 14 Datasets selected');
 await expect(page.locator('.summary-point').first()).toHaveAttribute('data-n','12');
 for(const condition of ['hl','ml']){
  const mark=page.locator(`.point[data-dataset="nix2026_ribaq_${condition}"][data-query="PGR5"]`).first();
  await mark.focus();
  await expect(page.locator('#tooltip')).toContainText('SEVIR.6G259600');
  await expect(page.locator('#tooltip')).toContainText('q ≤ 0.05');
  await expect(page.locator('#tooltip')).toContainText('Source protein group: A0A4U6UBP2');
 }
 const friso=page.locator('.point[data-dataset="friso"][data-query="PGR5"]').first();
 await friso.focus();
 for(const id of ['Zm00001d031850','Zm00001d049883'])await expect(page.locator('#tooltip p').filter({hasText:id}).first()).toBeVisible();
 await expect(page.locator('#tooltip')).toContainText('No significance test reported');
 await page.keyboard.press('Escape');

 const nix=first.points.filter((point:any)=>point.dataset_id==='nix2026_ribaq_hl'&&point.contributes_to_summary);
 expect(nix.length).toBeGreaterThan(0);
 await checkbox.uncheck();
 await expect(checkbox).toBeFocused();
 await expect(page.locator('#status')).toContainText('150 records found');
 await expect(page.locator('#dataset-selection-count')).toHaveText('13 out of 14 Datasets selected');
 await expect(page.locator('.point[data-dataset="nix2026_ribaq_hl"]')).toHaveCount(0);
 const expected=(first.summary.mean*first.summary.n-nix.reduce((n:number,p:any)=>n+p.effect,0)/nix.length)/(first.summary.n-1);
 await expect(page.locator('.summary-point').first()).toHaveAttribute('data-n',String(first.summary.n-1));
 expect(Number(await page.locator('.summary-point').first().getAttribute('data-mean'))).toBeCloseTo(expected,12);
 await checkbox.check();
 await expect(page.locator('.summary-point').first()).toHaveAttribute('data-n',String(first.summary.n));
 const nix300=menu.locator('#dataset-nix2026_ribaq_ml');
 await expect(nix300).toBeChecked();
 await nix300.uncheck();
 await checkbox.uncheck();
 await expect(page.locator('#dataset-selection-count')).toHaveText('12 out of 14 Datasets selected');
 await checkbox.check();
 await expect(checkbox).toBeChecked();
 await expect(nix300).not.toBeChecked();
 await expect(page.locator('#dataset-selection-count')).toHaveText('13 out of 14 Datasets selected');
});

test('retired 2012 entries are removed and the intro uses gene transcripts', {tag: '@both'},async({page})=>{
 await ready(page);
 const intro=page.locator('.lead');
 await expect(intro).toHaveText('Explore how gene transcripts and proteins are distributed between mesophyll and bundle sheath cells in Zea mays (maize), Sorghum bicolor (sorghum) and Setaria viridis.');
 await expect(intro.locator('i')).toHaveText(['Zea mays','Sorghum bicolor','Setaria viridis']);
 await expect(page.locator('#dataset-options')).not.toContainText('Chang 2012');
 const metadata=await (await page.request.get('/api/v2/release')).json();
 expect(metadata.datasets.filter((d:any)=>['chang_d','chang_j'].includes(d.dataset_id))).toEqual([]);
 expect(metadata.dataset_count).toBe(metadata.datasets.length);
 for(const dataset of ['chang_d','chang_j'])expect((await page.request.post('/api/v2/evidence',{data:{identifiers:['PGR5'],datasets:[dataset]}})).status()).toBe(422);
});


test('abundance panels show intervals by default, with assay titles and one legend note', {tag: '@prepared'},async({page})=>{
 await ready(page);
 for(const [species,shape,colour] of [['Zm','circle','#0072b2'],['Sb','square','#d55e00'],['Sv','triangle','#00805e']]){
  const legend=page.locator(`.legend [data-species="${species}"] [data-marker-shape]`);
  await expect(legend).toHaveAttribute('data-marker-shape',shape);await expect(legend).toHaveAttribute('fill',colour);
 }
 const message='Intervals show source SE or SD; marks without intervals have no supplied uncertainty.';
 const note=page.getByText(message,{exact:true});
 await expect(note).toBeHidden();
 await page.locator('#plot-tab-abundance_dots').click();
 await expect(page.locator('#show-uncertainty')).toHaveCount(0);
 await expect(note).toHaveCount(1);
 await expect(note).toBeVisible();
 expect(await note.evaluate(node=>node.previousElementSibling?.matches('.legend'))).toBe(true);
 for(const [id,shape] of [['Zm','circle'],['Sb','square'],['Sv','triangle']]){
  await expect(page.locator('.panel-title [data-species="'+id+'"]').first()).toHaveAttribute('data-marker-shape',shape);
 }
 const cellKeys=[['Mesophyll (M)','#d62728'],['Bundle sheath (BS)','#0072b2']];
 for(const [label,colour] of cellKeys){
  const key=page.locator('.legend span').filter({hasText:label});
  await expect(key).toHaveCount(1);
  await expect(key.locator('circle')).toHaveAttribute('fill',colour);
  await expect(page.locator('#panels svg').getByText(label,{exact:true})).toHaveCount(0);
 }
 const titles=await page.locator('.panel-title').allTextContents();
 expect([...new Set(titles.map(title=>title.split(' · ').at(-1)))].sort()).toEqual(['Proteomics','RNA-seq','Ribo-seq','Single-cell RNA-seq']);
 expect(titles.some(title=>title.endsWith(' · Setaria viridis · Proteomics'))).toBe(true);
 expect(titles.some(title=>title.endsWith(' · Maize · Single-cell RNA-seq'))).toBe(true);
 for(const [cell,colour] of [['M','#d62728'],['BS','#0072b2']])await expect(page.locator(`.measurement-point[data-cell-type="${cell}"]`).first()).toHaveAttribute('fill',colour);
 const points=page.locator('.measurement-point');
 expect(await points.evaluateAll(nodes=>nodes.some(n=>Number(n.getAttribute('data-uncertainty'))>0))).toBe(true);
 const pending=page.waitForEvent('download');
 await page.locator('#download-figure').click();
 await page.getByRole('button',{name:'SVG · vector'}).click();
 const figure=await readFile((await (await pending).path())!,'utf8');
 expect(figure.split(message).length).toBe(2);
 await expectFigureLegend(page,figure);
 const keys=await page.evaluate(xml=>Array.from(new DOMParser().parseFromString(xml,'image/svg+xml')
  .querySelectorAll('text'),t=>t.textContent),figure);
 for(const [label] of cellKeys)expect(keys.filter(text=>text===label)).toHaveLength(1);
 expect(figure.indexOf(message)).toBeGreaterThan(figure.lastIndexOf('species-legend'));
 expect(figure.indexOf(message)).toBeLessThan(figure.indexOf('class="measurement-point"'));
 await page.locator('#plot-tab-heatmap').click();
 await expect(note).toBeHidden();
});

test('uncertainty uses only valid reported SE or SD and retains missing intervals', {tag: '@both'},async({page})=>{
 await fixtureRenderer(page);
 await page.route('**/api/v2/availability',async route=>{
  const response=await route.fetch(),data=await response.json(),base=data.measurements.find((m:any)=>m.cell_type==='M');
  data.measurements=[['SE',2],['SD',3],['SE',0],['SE',null],['SE',-1],['CI',4]].map(([uncertainty_type,uncertainty],i)=>({...base,measurement_id:'interval:'+i,cell_type:i%2?'BS':'M',value:[1870,9999,10000,2500000,1.23e-7,12][i],uncertainty_type,uncertainty}));
  data.plot_support.abundance_dots={species:[base.species],observation_ids:[],measurement_ids:data.measurements.map((m:any)=>m.measurement_id)};
  await route.fulfill({json:data});
 });
 await ready(page);await page.locator('#plot-tab-abundance_dots').click();
 const points=page.locator('.measurement-point');await expect(points).toHaveCount(6);
 for(const [i,label] of ['1870','9999','10k','2.5m','0.000000123','12.0'].entries()){
  await expect(page.locator('[data-measurement="interval:'+i+'"]')).toHaveAttribute('aria-label',new RegExp(label.replaceAll('.','\\.')));
 }
 await expect(page.locator('#panels')).not.toContainText(/\d[eE][+-]\d/);

 expect(await points.evaluateAll(nodes=>Object.fromEntries(nodes.map(n=>[n.getAttribute('data-measurement'),n.getAttribute('data-uncertainty')])))).toEqual({'interval:0':'2','interval:1':'3','interval:2':'0','interval:3':'0','interval:4':'0','interval:5':'0'});
 await expect(page.locator('#panels')).toContainText('± 2.00 SE');await expect(page.locator('#panels')).toContainText('± 3.00 SD');await expect(page.locator('#panels')).toContainText('± 0.00 SE');
 await expect(page.locator('#panels')).not.toContainText('± −1.00');await expect(page.locator('#panels')).not.toContainText('± 4.00 CI');
});

test('cards describe evidence and follow mouse and keyboard focus', {tag: '@prepared'},async({page})=>{
 await fixtureRenderer(page);
 await page.route('**/api/v2/availability',async route=>{
  const request=route.request().postDataJSON();
  const response=await route.fetch({postData:{...request,datasets:['tausta_p9cm']}});
  const json=await response.json();
  for(const result of json.evidence.results)result.summary.mean=null;
  await route.fulfill({json});
 });
 await ready(page);
 const mark=page.locator('.point[data-dataset="tausta_p9cm"]').first();
 const card=page.locator('#tooltip');
 await mark.hover();
 await expect(card).toBeVisible();
 await expect(card).toContainText('edgeR FDR');
 await expect(card).toContainText('FDR < 0.05');
 await expect(card).toContainText('SE not reported');
 await expect(card).not.toContainText(/scripts\/cache|direct_or_crosswalk|not_significant|transcript_abundance/);
 await expect(mark).toHaveAttribute('aria-describedby','tooltip');
 const locus=await card.evaluate(node=>{
  const walker=document.createTreeWalker(node,NodeFilter.SHOW_TEXT);
  for(let text=walker.nextNode();text;text=walker.nextNode()){
   const match=/(?:Zm00001d|GRMZM2G)[0-9]+/.exec(text.textContent||'');
   if(!match)continue;
   const range=document.createRange();range.setStart(text,match.index);range.setEnd(text,match.index+match[0].length);
   const rect=range.getBoundingClientRect();
   return {id:match[0],left:rect.left+0.1,right:rect.right-0.1,y:rect.top+rect.height/2};
  }
  throw Error('Expected a maize locus in the evidence card');
 });
 await page.mouse.move(locus.left,locus.y,{steps:40});
 await expect(card).toBeVisible();
 await page.mouse.down();await page.mouse.move(locus.right,locus.y,{steps:15});await page.mouse.up();
 expect(await page.evaluate(()=>getSelection()?.toString())).toBe(locus.id);
 await page.keyboard.press('Control+c');
 const pasted=page.locator('#identifiers');
 await pasted.focus();await pasted.press('Control+a');await pasted.press('Control+v');
 await expect(pasted).toHaveValue(locus.id);
 await mark.hover();

 await page.mouse.move(1,1);
 await expect(card).toBeHidden();
 await mark.focus();
 await expect(card).toBeVisible();
 await page.keyboard.press('Escape');
 await expect(card).toBeHidden();
 await expect(mark).toBeFocused();
 await page.keyboard.press('Enter');
 await expect(card).toBeVisible();
 await page.keyboard.press('Tab');
 await expect(mark).not.toHaveAttribute('aria-describedby','tooltip');
 await page.keyboard.press('Shift+Tab');
 await expect(mark).toBeFocused();
 await expect(card).toBeVisible();
 await page.locator('#plot-tab-heatmap').click();
 await expect(card).toBeHidden();
 const cell=page.locator('.heat-cell').first();
 await cell.hover();
 await expect(card).toBeVisible();
 await page.mouse.move(1,1);
 await expect(card).toBeHidden();
});

test.describe('touch cards',()=>{
 test.use({hasTouch:true,viewport:{width:390,height:844}});
 test('tap switches between marks and tap-away dismisses the card', {tag: '@both'},async({page})=>{
  await ready(page);
  await page.locator('#plot-tab-heatmap').click();
  const first=page.locator('.heat-cell').first();
  const second=page.locator('.heat-cell').nth(1);
  const card=page.locator('#tooltip');
  await first.tap();
  await expect(first).toHaveAttribute('aria-describedby','tooltip');
  await second.tap();
  await expect(second).toHaveAttribute('aria-describedby','tooltip');
  await expect(first).not.toHaveAttribute('aria-describedby','tooltip');
  await page.locator('#view-heading').tap();
  await expect(card).toBeHidden();
  await expect(second).not.toHaveAttribute('aria-describedby','tooltip');
 });
});


test('the values table retains loci and the context section includes data sources', {tag: '@prepared'},async({page})=>{
 await ready(page);
 await page.getByText('Show log₂ (BS/M) values',{exact:true}).click();
 await expect(page.locator('#evidence-body')).toContainText('Zm00001d046170');
 await expect(page.getByText('Genes and subunits',{exact:true})).toHaveCount(0);
 await expect(page.locator('#local-mean-preview, .graph-note')).toHaveCount(0);
 const context=page.locator('.methods').filter({has:page.getByRole('heading',{name:'About the data',exact:true})});
 expect(await context.locator('summary').allTextContents()).toEqual(['Data Sources']);
 await expect(page.getByRole('heading',{name:'How to cite WIMP'})).toHaveCount(0);
 await expect(context.locator('#release-summary')).toHaveText(/^14 cell-specific datasets · Release \d{2}\.\d{2}\.\d{4}$/);
 const sources=context.locator('.data-sources');
 await expect(context.locator('details[open]')).toHaveCount(0);
 await sources.locator('summary').press('Enter');
 await expect(sources.getByRole('listitem')).toHaveCount(14);
 await expect(sources.getByRole('link',{name:/^DOI/})).toHaveCount(14);
 const docs=context.getByRole('navigation',{name:'Docs topics'});
 await expect(docs).toHaveCount(0);
 await expect(context.locator('a[href^="/docs/"]')).toHaveCount(0);
 await expect(sources.getByRole('link',{name:'Abundance units'})).toHaveCount(0);
 await expect(sources).not.toContainText('two measured replicates');
 await expect(sources).not.toContainText('A data error in the Perseus results');
 const leafTip=sources.locator('#source-notes p').filter({hasText:'Tausta 2014 (+9 cm, leaf tip)'});
 await expect(leafTip).toContainText('The leaf-tip M and BS samples were first reported by Li et al. (2010).');
 await expect(leafTip).toContainText('Li P, Ponnala L, Gandotra N');
 await expect(leafTip).toContainText('Nelson T, Brutnell TP. 2010. The developmental dynamics of the maize leaf transcriptome. Nature Genetics 42(12), 1060–1067.');
 await expect(leafTip.getByRole('link',{name:'DOI 10.1038/ng.703 for Li et al. (2010)'})).toHaveAttribute('href','https://doi.org/10.1038/ng.703');
 await expect(leafTip.getByRole('link')).toHaveText('DOI');

 await expect(sources.locator('dl')).toHaveCount(0);
 await expect(sources.getByRole('link',{name:'DOI for Chotewutmontri and Barkan (2021)'})).toHaveAttribute('href','https://doi.org/10.1093/plphys/kiab272');
 await expect(sources.getByRole('link',{name:'DOI for Emms and Kelly (2019)'})).toHaveAttribute('href','https://doi.org/10.1186/s13059-019-1832-y');
 for(const width of [1440,390]){
  await page.setViewportSize({width,height:844});
  const sizes=await sources.locator('.data-source-list li, .data-source-list :is(i,a), .source-citation, .source-citation a')
   .evaluateAll(elements=>[...new Set(elements.map(el=>getComputedStyle(el).fontSize))]);
  expect(sizes).toEqual(['12px']);
  await expect(sources.locator('summary')).toHaveCSS('font-size','14px');
  expect(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth)).toBe(true);
 }
 expect((await new AxeBuilder({page}).analyze()).violations).toEqual([]);

});

test('gene symbols and taxa retain their scientific formatting in plots, cards and downloaded SVG', {tag: '@prepared'},async({page})=>{
 await ready(page,pgrQueries);
 const legend=page.locator('.legend [data-species="Sv"] i');
 await expect(legend).toHaveText('Setaria viridis');
 await expect(legend).toHaveCSS('font-style','italic');
 await expect(page.locator('.gene-label [font-style="italic"]')).toHaveCount(0);
 await expect(page.locator('.gene-annotation tspan').first()).toHaveAttribute('font-style','italic');
 const metadata=await (await page.request.get('/api/v2/release')).json();
 const annotationIndex=metadata.annotation_index;
 for(const [dataset,style] of [['chote_rna','italic'],['chote_ribo','italic'],['bez','italic'],['friso','normal']]){
  const mark=page.locator(`.point[data-dataset="${dataset}"][data-query="PGR5"]`).first();
  await mark.focus();
  const identity=page.getByRole('tooltip').locator('p').first();
  await expect(identity).toContainText(/Zm00001d/);
  if(annotationIndex){
   await expect(identity.getByText(/^pgr5$/i)).toHaveCSS('font-style',style);
  }
 }
 await page.locator('#plot-tab-heatmap').click();
 await expect(page.locator('.heatmap-group svg text').filter({hasText:'Setaria viridis'}).first().locator('tspan')).toHaveAttribute('font-style','italic');
 await page.locator('#plot-tab-abundance_dots').click();
 for(const [study,style] of [['Chotewutmontri','italic'],['Nix','normal'],['Friso','normal']]){
  const panel=page.locator('.panel').filter({has:page.locator('.panel-title',{hasText:study})}).first();
  const locus=panel.locator('.abundance-locus').filter({hasText:/ - pgr5$/i}).first();
  await expect(locus).toHaveAttribute('font-style','normal');
  const names=locus.locator('tspan');
  await expect(names).toHaveCount(1);
  for(const name of await names.all())await expect(name).toHaveAttribute('font-style',style);
  await expect(panel.locator('svg').getByText(/^Abundance \(/)).toBeVisible();
 }
 const pending=page.waitForEvent('download');
 await page.locator('#download-figure').click();await page.locator('[data-format="svg"]').click();
 const svg=await readFile((await(await pending).path())!,'utf8');
 expect(svg).toMatch(/class="abundance-locus">Zm00001d031850 - <tspan[^>]*font-style="italic">pgr5<\/tspan><\/text>/i);
 expect(svg).toMatch(/class="abundance-locus">Zm00001d049883 - <tspan[^>]*font-style="normal">PGR5<\/tspan><\/text>/);
 expect(svg).toMatch(/font-style="italic">Setaria viridis<\/tspan>/);

});

const maizeCopies = ['Zm00001d011471', 'Zm00001d044060'];
for (const example of [
 {gene:'PGR5', loci:['Zm00001d031850','Zm00001d049883'], effects:[-0.24,0.12]},
 {gene:'SEVIR.5G251700', loci:maizeCopies, effects:[0.26,-0.04]},
 {gene:'Sobic.003G237400', loci:maizeCopies, effects:[0.26,-0.04]},
 {gene:maizeCopies[0], loci:[maizeCopies[0]], effects:[0.26]},
 {gene:maizeCopies[1], loci:[maizeCopies[1]], effects:[-0.04]},
]) {
 test(example.gene+' retains the source observations in plots and CSV', {tag: '@prepared'}, async({page,request})=>{
  const data={identifiers:[example.gene]};
  const raw=(await (await request.post('/api/v1/evidence',{data})).json()).results[0];
  const result=(await (await request.post('/api/v2/evidence',{data})).json()).results[0];
  const source=raw.points.filter((p:any)=>p.dataset_id==='bez');
  expect(source.map((p:any)=>p.feature_id)).toEqual(example.loci);
  expect(source.map((p:any)=>Number(p.effect.toFixed(2)))).toEqual(example.effects);
  await page.goto('/?genes='+example.gene);
  const marks=page.locator('.point[data-dataset="bez"]');
  await expect(marks).toHaveCount(source.length);
  const diamond=page.locator('.summary-point');
  await expect(diamond).toHaveAttribute('data-n',String(result.summary.n));
  expect(Number(await diamond.getAttribute('data-mean'))).toBeCloseTo(result.summary.mean,12);
  expect(Number(await diamond.getAttribute('data-se'))).toBeCloseTo(result.summary.se,12);
  const ids=await page.locator('.point').evaluateAll(nodes=>nodes.map(node=>node.getAttribute('data-observation')));
  expect(new Set(ids).size).toBe(ids.length);
  expect(ids.some(id=>id?.includes(':combined:'))).toBe(false);
  for(const p of source){
   const dot=marks.and(page.locator(`[data-observation="${p.observation_id}"]`));
   expect(Number(await dot.getAttribute('data-effect'))).toBe(p.effect);
   await dot.focus();
   await expect(page.getByRole('tooltip')).toContainText(p.feature_id);
   await page.keyboard.press('Escape');
  }
  if(example.gene==='Sobic.003G237400'){
   await page.locator('#details-menu > summary').click();
   const maize=page.locator('#species-options details[data-key="loci:Zm"]');
   await maize.locator('summary').click();
   const copy=maize.getByRole('checkbox',{name:new RegExp(maizeCopies[0])});
   await copy.uncheck();
   await expect(marks).toHaveCount(1);
   await expect(marks).toHaveAttribute('data-observation',source[1].observation_id);
   await copy.check();
   await expect(marks).toHaveCount(2);
   await page.locator('#details-menu > summary').click();
  }
  const download=page.waitForEvent('download');await page.locator('#download-csv').click();
  const rows=csvRows(await readFile((await (await download).path())!,'utf8'));
  const bez=rows.filter(row=>row[4]?.includes('Bezrutczyk'));
  expect(bez).toHaveLength(source.length);
  await page.locator('#plot-tab-heatmap').click();
  for(const p of source){
   const row=bez.find(row=>row[8]===p.feature_id)!;
   expect(row[1]).toBe(p.feature_id);
   expect(Number(row[3])).toBe(p.effect);
   expect([Number(row[5]),Number(row[6]),row[7]]).toEqual([p.m,p.bs,p.metric]);
   await expect(page.locator(`.heat-cell[data-observation="${p.observation_id}"]`)).toHaveCount(1);
  }
  await page.locator('#plot-tab-abundance_dots').click();
  const panel=page.locator('.panel').filter({has:page.locator('.panel-title',{hasText:'Bezrutczyk'})});
  const lanes=panel.locator('.abundance-locus');
  await expect(lanes).toHaveCount(source.length*2);
  expect((await lanes.allTextContents()).map(text=>text.split(' - ')[0])).toEqual(source.flatMap((p:any)=>[p.feature_id,p.feature_id]));
  for (const p of source){
   const m=panel.locator(`[data-measurement="${p.observation_id}:M"]`);
   await m.focus();
   await expect(page.getByRole('tooltip')).toContainText(p.feature_id);
   await expect(page.getByRole('tooltip')).toContainText('Mesophyll (M)');
   await expect(page.getByRole('tooltip')).toContainText('Bundle sheath (BS)');
   await page.keyboard.press('Escape');
  }
 });
}

test('a shared Friso measurement keeps both gene labels and its study provenance when one maize copy is queried', {tag: '@prepared'}, async({page})=>{
 const first='Zm00001d031850 - pgr5';
 await page.goto('/?genes=Zm00001d031850');
 await page.locator('#plot-tab-abundance_dots').click();
 const panel=(name:string)=>page.locator('.panel').filter({has:page.locator('.panel-title',{hasText:name})});
 for(const cell of ['M','BS']){
  await expect(panel('Friso').locator(`[data-label-for="friso:456:${cell}"] text`)).toHaveText([first,'Zm00001d049883 - PGR5']);
  await expect(panel('Friso').locator(`[data-measurement="friso:456:${cell}"]`)).toHaveCount(1);
 }
 await panel('Friso').locator('.measurement-point').first().focus();
 const tip=page.getByRole('tooltip');
 for(const id of ['Zm00001d031850','Zm00001d049883'])await expect(tip).toContainText(id);
 await expect(tip).toContainText(/pgr5/i);
 await expect(tip).toContainText('Source protein group: Group 97');
 await page.keyboard.press('Escape');
 await expect(panel('Borba').locator('.abundance-locus')).toHaveText(Array(2).fill(first));
 await expect(panel('Nix').locator('.abundance-locus')).toHaveText(Array(4).fill('SEVIR.6G259600 - PGR5'));
});

test('prepared qualification rejects a synthetic server before rendering', {tag: '@synthetic'}, async ({baseURL}) => {
 await expect(checkTarget(baseURL!, 'prepared', 'candidate')).rejects.toThrow('Expected a prepared reference with homology data');
});

test('the synthetic expression query filters, draws and exports its measured values', {tag: '@synthetic'}, async ({page}) => {
 const gene = 'ZmSYNTHETIC0';
 await page.goto('/?genes=' + gene);
 await expect(page.locator('#status')).toContainText('1 of 1 requests resolved');
 const menu = page.locator('#datasets-menu');
 await menu.locator('summary').first().click();
 await menu.locator('#no-datasets').click();
 await expect(page.locator('#download-csv')).toBeEnabled();
 const dataset = menu.locator('#dataset-chote_rna');
 await menu.locator('[data-key="dataset:rna_seq"] > summary').click();
 await dataset.check();
 await menu.locator('summary').first().click();
 await expect(page.locator('.point[data-dataset="chote_rna"]')).toHaveCount(1);
 const downloading = page.waitForEvent('download');
 await page.locator('#download-csv').click();
 const [header, ...rows] = csvRows(await readFile((await (await downloading).path())!, 'utf8'));
 expect(rows).toHaveLength(1);
 const row = Object.fromEntries(header.map((column, i) => [column, rows[0][i]]));
 expect(row).toMatchObject({Query: gene, Locus: gene, 'log2 (BS/M)': '1', 'M abundance': '2', 'BS abundance': '4'});
 await page.goto('/?genes=WIMP_UNKNOWN_LOCUS');
 await expect(page.locator('#status')).toContainText('0 of 1 requests resolved');
 await expect(page.locator('.point')).toHaveCount(0);
 await expect(page.locator('#download-csv')).toBeEnabled();
});

test('the 100-locus upload preserves shared proteins, measured zeros and one-sided abundances', {tag: '@prepared'}, async ({page}) => {
 const filename = fileURLToPath(new URL('./fixtures/wimp-visualisation-edge-cases.csv',import.meta.url));
 const input = (await readFile(filename, 'utf8')).trim().split(/\r?\n/).slice(1);
 expect(input).toHaveLength(100);
 expect(new Set(input).size).toBe(100);
 await page.goto('/');
 await expect(page.locator('#status')).toContainText('3 of 3 requests resolved');
 await page.locator('#upload').setInputFiles(filename);
 await expect(page.locator('#status')).toContainText('100 of 100 requests resolved', {timeout: 45000});
 await expect(page.locator('#identifiers')).toHaveValue(input.join('\n'));
 await page.locator('#plot-tab-abundance_dots').click();
 await expect(page.locator('.measurement-point').first()).toBeVisible();
 const downloading = page.waitForEvent('download');
 await page.locator('#download-csv').click();
 const [header, ...values] = csvRows(await readFile((await (await downloading).path())!, 'utf8'));
 const rows = values.map(row => Object.fromEntries(header.map((name, i) => [name, row[i]])));
 for (const [dataset, feature, genes, m, bs] of [
  ['Friso 2010', 'Group 182', ['Zm00001d016134','Zm00001d053432'], 4.059057213479367, 4.261596348865081],
  ['Nix et al. 2026 · 300 µmol m⁻² s⁻¹', 'A0A4U6VI21;A0A4U6VFU3', ['SEVIR.3G276200','SEVIR.3G315400'], 1326.081874265825, 45387.46574489513],
 ] as const) {
  const shared = rows.filter(r => r.Dataset === dataset && r['Source feature'] === feature && genes.some(g => g === r.Query));
  expect(shared.map(r => [r.Query, r.Locus, Number(r['M abundance']), Number(r['BS abundance'])]).sort()).toEqual(
   genes.map(g => [g, g, m, bs]).sort());
 }
 expect(rows.find(r => r.Query === 'Zm00001d012764' && r['Source feature'] === 'GRMZM2G118770')).toMatchObject({'M abundance': '0', 'BS abundance': '0.123655687'});
 expect(rows.find(r => r.Query === 'SEVIR.9G135300' && r.Dataset === 'Calace 2021')).toMatchObject({'M abundance': '', 'BS abundance': '4160943.9043450197'});
});

test('the Python profile keeps family records without offering a family viewer', {tag:'@synthetic'}, async ({page})=>{
 await page.route('**/api/v2/availability',async route=>{
  const response=await route.fetch();
  const data=await response.json();
  const family={id:'homologs',label:'Homologs',species:['Zm']};
  for(const v of [...data.views,...data.plant_options])v.plots.push(family);
  await route.fulfill({json:data});
 });
 await page.goto('/?genes=PGR5');
 await expect(page.getByRole('tab',{name:'Dot plot log₂ (BS/M)',exact:true})).toBeVisible();
 await expect(page.locator('#plot-tab-homologs')).toBeHidden();
});
