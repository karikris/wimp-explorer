import {readFile} from 'node:fs/promises';
import {expect,test} from '@playwright/test';
import {markAvailability} from '../src/scripts/mark-availability';
import type {ComparisonGroup} from '../src/scripts/annotation-comparison';

test('coverage counts new physical marks across queries and honours the other expansion and filters', {tag: '@both'},()=>{
  const point=(id:string,gene:string,effect:number|null)=>({observation_id:id,dataset_id:'ds',species:'Sv',gene_ids:[gene],effect,status:'quantified'});
  const a=point('a','direct',0), b=point('b','family',2);
  const entry={result:{direct_loci:['direct'],family_loci:['direct','family'],points:[a,b]},measurements:[]};
  const groups:ComparisonGroup[]=[{id:'og',name:'other',representative:{gene_id:'match',species:'Sv',orthogroup_id:'og'},genes:[{gene_id:'match',species:'Sv',agi:'AT',reference_symbol:null,queries:['direct'],orthogroup_id:'og',coverage:[['ds','Sv','a',1],['ds','Sv','b',1],['ds','Sv','c',2]]}]}];
  const support=(abundance:boolean,family:boolean,similar:boolean,excluded:string[]=[],selected=['ds'])=>markAvailability([entry,entry],groups,new Set(selected),new Set(['Sv']),new Set(excluded),abundance,family,similar,'og');
  expect(support(false,false,false).canAddFamily).toBe(true);
  expect(support(false,true,true).availableGroups).toHaveLength(0);
  expect(support(false,false,true).canAddFamily).toBe(false);
  expect(support(false,false,false,[],[]).availableGroups).toHaveLength(0);
  expect(support(true,false,false).availableGroups).toHaveLength(1);
  expect(support(true,false,false,['match']).availableGroups).toHaveLength(0);
});

test('the plot offers only extensions with visible evidence and retains one-sided abundances', {tag: '@prepared'},async({page})=>{
  await page.goto('/?genes=SEVIR.1G016600');
  await expect(page.locator('.summary-point')).toHaveCount(1);
  for(const id of ['family-overlay','similar-genes'])await expect(page.locator('#'+id)).toBeHidden();
  await page.goto('/?genes=SEVIR.4G143500');
  await expect(page.locator('#similar-genes')).toBeVisible();
  await expect(page.locator('#family-overlay')).toBeHidden();
  await page.locator('#similar-genes').check();
  await expect(page.locator('#similar-group option')).toHaveCount(1);
  await page.locator('#plot-tab-abundance_dots').click();
  await expect(page.locator('#similar-group option')).toHaveCount(2);
  await page.locator('#similar-group').selectOption('OG0022224');
  await expect(page.locator('#similar-group')).toHaveValue('OG0022224');
  await expect(page.locator('.abundance-section[data-orthogroup="OG0022224"] .measurement-point').first()).toBeVisible();
  await page.locator('#plot-tab-dots').click();
  await expect(page.locator('#similar-group')).toHaveValue('OG0004500');
  await expect(page.locator('#similar-group')).toBeHidden();
  await expect(page.locator('#similar-group option')).toHaveCount(1);
  await page.goto('/?genes=SEVIR.1G338000');
  await expect(page.locator('.summary-point')).toHaveCount(1);
  await page.locator('#plot-tab-abundance_dots').click();
  await page.locator('#datasets-menu > summary').click();
  await page.locator('#no-datasets').click();
  await page.locator('#dataset-options [data-key="dataset:protein"] summary').click();
  await page.locator('#dataset-nix2026_ribaq_hl').check();
  await page.locator('#datasets-menu > summary').click();
  await expect(page.locator('#plot-tab-heatmap')).toBeHidden();
  await page.locator('#plot-tab-abundance_dots').click();
  await expect(page.locator('.measurement-point')).toHaveCount(1);
  await expect(page.locator('.measurement-point')).toHaveAttribute('data-cell-type','M');
  const source=await (await page.request.post('/api/v2/measurements',{data:{identifiers:['SEVIR.1G338000'],datasets:['nix2026_ribaq_hl']}})).json();
  const value=source.measurements.find((m:any)=>m.cell_type==='M' && Number.isFinite(m.value));
  const pending=page.waitForEvent('download');await page.locator('#download-csv').click();
  const csv=await readFile((await (await pending).path())!,'utf8');
  const [header,row,...more]=csv.trimEnd().split('\r\n');
  expect(more).toEqual([]);
  expect(header.split(',').slice(5,8)).toEqual(['M abundance','BS abundance','Abundance unit']);
  expect(row.split(',').slice(3,8)).toEqual(['',expect.any(String),String(value.value),'',value.unit]);
});

test('PHP and the prepared worker select the same source cells for a plastid query',{tag:'@prepared'},async({page,context,request})=>{
 const {execFileSync}=await import('node:child_process');
 const gene='ZemaCp092';
 const real=await (await request.post('/api/v2/availability',{data:{identifiers:[gene]}})).json();
 expect(real.plot_support.homologs).toBeUndefined();
 await page.addInitScript(()=>{
  const Native=window.Worker;
  window.Worker=class extends Native {
   constructor(url:string|URL,options?:WorkerOptions){
    super(url,options);
    this.addEventListener('message',e=>{if(e.data.value)(window as any).fixtureReply=e.data.value;});
   }
  };
 });
 let expected:any;
 await context.route('**/api/v2/query',async route=>{
  const res=await route.fetch(),raw=await res.json(),r=raw.evidence.results[0];
  const src=raw.measurements.find((m:any)=>m.cell_type==='M' && m.value!=null);
  const point=r.points.find((p:any)=>p.observation_id===src.observation_id);
  r.points=[{...point,effect:0,effect_semantics:'direct',effect_display_eligible:true,status:'observed'}];
  const cell=(id:string,cell_type:string,value:number|null,sample_id:string,status='observed',unit='ppm')=>({
   ...src,measurement_id:id,observation_id:sample_id==='paired'?point.observation_id:null,
   cell_type,value,sample_id,status,unit,uncertainty:null
  });
  raw.measurements=[
   cell('m0','M',0,'paired'),cell('bs1','BS',1,'paired'),
   cell('m2','M',2,'solo'),cell('bs3','BS',3,'second'),cell('absent','M',null,'absent','missing'),
   cell('censored','BS',99,'qualified','censored'),
   cell('sample-m','M',4,'sample'),cell('sample-bs','BS',5,'sample'),
   cell('amb1','M',6,'amb'),cell('amb2','M',7,'amb'),cell('amb3','BS',8,'amb'),
   cell('mix1','M',9,'units'),cell('mix2','BS',10,'units','observed','TPM')];
  const bundle={...raw,evidence:{...raw.evidence,comparisons:{scatter:[],profiles:[]}}};
  const php=String.raw`require '../hosting/shared/backend.php';require '../hosting/shared/views.php';echo json_encode(\Wimp\Shared\plotSupportV2('direct_M_BS',json_decode(stream_get_contents(STDIN),true)));`;
  const support=JSON.parse(execFileSync(process.env.PHP_BIN||'php',['-r',php],{cwd:new URL("../",import.meta.url),input:JSON.stringify(bundle)}).toString());
  const cells=raw.measurements.filter((m:any)=>m.status==='observed');
  expect(support.abundance_dots.measurement_ids).toEqual(cells.map((m:any)=>m.measurement_id).sort());
  expect(support.homologs).toBeUndefined();
  expected={support,cells:raw.measurements,observation:point.observation_id};
  await route.fulfill({response:res,json:raw});
 });
 await page.goto('/?genes='+gene);
 await expect(page.locator('#status')).toContainText('1 of 1');
 await expect(page.locator('#plot-tab-homologs')).toBeHidden();
 await expect(page.locator('.point')).toHaveAttribute('data-effect','0');
 expect(await page.locator('.point').getAttribute('data-observation')).toBe(expected.observation);
 const reply=await page.evaluate(()=>(window as any).fixtureReply);
 expect(reply.plot_support).toEqual(expected.support);
 const sourceCells=(rows:any[])=>rows.map(m=>[m.measurement_id,m.observation_id,m.cell_type,m.status,m.value,m.unit]);
 expect(sourceCells(reply.measurements)).toEqual(sourceCells(expected.cells));
 await page.locator('#plot-tab-abundance_dots').click();
 const marks=await page.locator('.measurement-point').evaluateAll(nodes=>nodes.map(n=>({
  id:n.getAttribute('data-measurement'),cell:n.getAttribute('data-cell-type'),label:n.getAttribute('aria-label')
 })));
 expect(marks.map(m=>m.id).sort()).toEqual(expected.support.abundance_dots.measurement_ids);
 for(const m of expected.cells.filter((m:any)=>m.status==='observed')){
  expect(marks.find(mark=>mark.id===m.measurement_id)).toMatchObject({cell:m.cell_type,label:expect.stringContaining(m.value.toFixed(m.value<10?2:1))});
 }
 const pending=page.waitForEvent('download');await page.locator('#download-csv').click();
 const bytes=await readFile((await (await pending).path())!);
 const rows=JSON.parse(execFileSync('python3',['-c','import csv,json,sys;print(json.dumps(list(csv.DictReader(sys.stdin))))'],{input:bytes}).toString());
 expect(rows.map((r:any)=>[r.Sample,r['M abundance'],r['BS abundance'],r['Abundance unit'],r['BS status']])).toEqual([
  ['paired','0','1','ppm',''],['solo','2','','ppm',''],['second','','3','ppm',''],['qualified','','','ppm','censored'],
  ['sample','4','5','ppm',''],['amb','6','','ppm',''],['amb','7','','ppm',''],['amb','','8','ppm',''],
  ['units','9','','ppm',''],['units','','10','TPM','']]);
 await test.info().attach('source-to-plot',{body:JSON.stringify({expected,marks}),contentType:'application/json'});
 await test.info().attach('visible-rows',{body:bytes,contentType:'text/csv'});
});

test('filter choices follow supported observations and remain recoverable when deselected', {tag:'@prepared'},async({page,request})=>{
  const meta=await (await request.get('/api/v2/release')).json();
  const publicDatasets=meta.datasets.map((d:any)=>'dataset-'+d.dataset_id).sort();
  const gene='SEVIR.1G338000';
  const raw=await (await request.post('/api/v2/query',{data:{identifiers:[gene]}})).json();
  const result=raw.evidence.results[0],direct=new Set(result.direct_loci);
  const points=result.points.filter((p:any)=>p.effect_display_eligible!==false && Number.isFinite(p.effect) &&
    !['missing','not_detected','censored'].includes(p.status) && p.gene_ids.some((id:string)=>direct.has(id)));
  const datasets=[...new Set(points.map((p:any)=>'dataset-'+p.dataset_id))].sort();
  expect(datasets.length).toBeGreaterThan(0);
  const genes=[...new Set(result.points.filter((p:any)=>p.effect_display_eligible!==false && Number.isFinite(p.effect) &&
    !['missing','not_detected','censored'].includes(p.status)).flatMap((p:any)=>p.gene_ids))].sort();
  await page.goto('/?genes='+gene);
  await expect(page.locator('#status')).toContainText('1 of 1');
  await expect(page.locator('#similar-options')).toHaveCount(0);
  const datasetChoices=()=>page.locator('#dataset-options input[type="checkbox"]').evaluateAll(ns=>ns.map(n=>n.id).sort());
  const enabledChoices=()=>page.locator('#dataset-options input:enabled').evaluateAll(ns=>ns.map(n=>n.id).sort());
  await expect.poll(datasetChoices).toEqual(publicDatasets);
  await expect.poll(enabledChoices).toEqual(datasets);
  await expect(page.locator('#dataset-options input:disabled:checked')).toHaveCount(0);
  const geneChoices=()=>page.locator('#species-options input').evaluateAll(ns=>ns.map(n=>n.getAttribute('data-selection-key')!.slice(6)).sort());
  await expect.poll(geneChoices).toEqual(genes);
  await page.locator('#datasets-menu > summary').click();
  await page.locator('#no-datasets').click();
  await expect(page.locator('#status')).toContainText('No displayable evidence');
  await expect(page.locator('#dataset-selection-count')).toHaveText(`0 out of ${publicDatasets.length} Datasets selected`);
  await expect.poll(datasetChoices).toEqual(publicDatasets);
  await expect.poll(enabledChoices).toEqual(datasets);
  await expect(page.locator('#family-overlay')).toBeHidden();
  await expect(page.locator('#similar-genes')).toBeHidden();
  await page.locator('#all-datasets').click();
  await expect(page.locator('.point').first()).toBeVisible();
  await expect(page.locator('#dataset-selection-count')).toHaveText(`${datasets.length} out of ${publicDatasets.length} Datasets selected`);
  await expect.poll(geneChoices).toEqual(genes);
});

test('all public datasets stay visible with unsupported choices unchecked and disabled', {tag:'@prepared'},async({page,request})=>{
  const meta=await (await request.get('/api/v2/release')).json();
  const total=meta.datasets.length;
  await page.goto('/');
  await expect(page.locator('#dataset-selection-count')).toHaveText(`13 out of ${total} Datasets selected`);
  await page.locator('#datasets-menu > summary').click();
  const protein=page.locator('#dataset-options [data-key="dataset:protein"]');
  await expect(protein.locator('summary')).toHaveText('Proteomics 4 of 5 selected');
  await protein.locator('summary').click();
  const majeran=page.locator('#dataset-majeran08');
  await expect(majeran).toBeVisible();
  await expect(majeran).toBeDisabled();
  await expect(majeran).not.toBeChecked();
  await expect(majeran.locator('..')).toHaveAttribute('title','No values for the current query in this plot.');
  await protein.getByRole('button',{name:'Select all Proteomics datasets'}).click();
  await expect(majeran).toBeDisabled();
  await expect(majeran).not.toBeChecked();
  await expect(protein.locator('summary')).toHaveText('Proteomics 4 of 5 selected');
  await protein.getByRole('button',{name:'Clear Proteomics datasets'}).click();
  await expect(protein.locator('summary')).toHaveText('Proteomics 0 of 5 selected');
  await expect(page.locator('#dataset-selection-count')).toHaveText(`9 out of ${total} Datasets selected`);
  await protein.getByRole('button',{name:'Select all Proteomics datasets'}).click();
  await expect(page.locator('#dataset-selection-count')).toHaveText(`13 out of ${total} Datasets selected`);
  await page.locator('#identifiers').fill('ZemaCp092');
  await page.getByRole('button',{name:'Explore',exact:true}).click();
  await expect(majeran).toBeEnabled();
  await expect(majeran).toBeChecked();
  await expect(page.locator('.point[data-dataset="majeran08"]')).toHaveCount(2);
  await expect(page.locator('#dataset-options input')).toHaveCount(total);
  await expect(page.locator('#dataset-options input:disabled:checked')).toHaveCount(0);
});
