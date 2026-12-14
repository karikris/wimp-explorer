import {test,expect,type Page} from '@playwright/test';
import {readFile,writeFile} from 'node:fs/promises';
import {join} from 'node:path';
import {gunzipSync,gzipSync} from 'node:zlib';
import fixture from '../../tests/fixtures/selection-replay.json' with {type:'json'};
import {csvRows} from './csv-rows';

const release=process.env.WIMP_EXPECT_RELEASE??fixture.release_id, all=fixture.datasets, active='2026-12-05-all-public';
const {worker_populations:pop}=fixture;
type Row=(string|number)[];
type Selection={release_id:string,selection_revision:string|null,selection_mode:string,datasets:string[]};

// Read the provenance that the prepared worker actually sent to the Explorer.
test.beforeEach(async({page})=>{
 await page.addInitScript(()=>{
  const Native=window.Worker;
  window.Worker=class extends Native {
   constructor(...args:ConstructorParameters<typeof Worker>){
    super(...args);
    this.addEventListener('message',({data})=>{
     const replay=data?.value?.evidence?.selection_provenance;
     if(replay)Object.assign(window,{workerSelection:replay});
    });
   }
  };
 });
});

const workerSelection=(page:Page)=>page.evaluate(()=>(window as Window & {workerSelection?:Selection}).workerSelection);

async function evidenceFile(name:string,value:unknown){
 if(process.env.WIMP_SELECTION_EVIDENCE)await writeFile(join(process.env.WIMP_SELECTION_EVIDENCE,name+'.json'),JSON.stringify(value,null,2)+'\n');
}

async function download(page:Page,id:string){
 const event=page.waitForEvent('download');
 await page.locator(id).click();
 return readFile((await (await event).path())!,'utf8');
}

function compareNumber(actual:number|null,expected:number|null){
 if(expected===null)expect(actual).toBeNull();
 else{
  expect(actual).not.toBeNull();
  expect(Math.abs(actual!-expected)).toBeLessThanOrEqual(1e-12);
 }
}

async function check(page:Page, datasets:string[], mode:string, revision:string|null, names:{[name:string]:Row[]}){
 await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
 const boxes=await page.locator('#dataset-options input:checked').evaluateAll(nodes=>nodes.map(n=>n.id.slice('dataset-'.length)).sort());
 const available=await page.locator('#dataset-options input:enabled').evaluateAll(nodes=>nodes.map(n=>n.id.slice('dataset-'.length)));
 expect(available.every(id=>all.includes(id))).toBe(true);
 expect(boxes).toEqual(datasets.filter(id=>available.includes(id)));
 const replay=await workerSelection(page);
 const identifiers=Object.keys(names);
 const request={identifiers,release_id:release,replay,related:true,include_context_markers:true};
 const wanted:Selection={release_id:release,selection_revision:revision,selection_mode:mode,datasets};
 expect(replay).toEqual(wanted);
 const [columns,...lines]=csvRows(await download(page,'#download-csv'));
 const records=lines.map(line=>Object.fromEntries(columns.map((c,i)=>[c,line[i]])));
 for(const internal of ['Observation ID','Dataset ID','Contributes to summary'])expect(columns).not.toContain(internal);
 const detailed=await page.request.post('/api/v2/export?kind=observations&columns=full',{data:request});
 expect(detailed.ok()).toBe(true);
 const [fields,...detailRows]=csvRows(await detailed.text());
 const observations=new Map(detailRows.map(values=>{
  const record=Object.fromEntries(fields.map((field,i)=>[field,values[i]]));
  return [record.observation_id,record];
 }));
 const meta=await (await page.request.get('/api/v2/release')).json();
 const labels=new Map<string,string>(meta.datasets.map((d:{dataset_id:string;label:string})=>[d.dataset_id,d.label]));
 const groups=[];
 for(const [query,source] of Object.entries(names)){
  const rows=source.filter(r=>datasets.includes(String(r[1])));
  const ids=rows.map(r=>r[0]).sort();
  const points=await page.locator('.point').evaluateAll((nodes,q)=>nodes.filter(n=>n.getAttribute('data-query')===q).map(n=>({
   id:n.getAttribute('data-observation'),ds:n.getAttribute('data-dataset'),used:n.getAttribute('data-contributes-to-summary')==='true',effect:Number(n.getAttribute('data-effect'))
  })),query);
  expect(points.filter(p=>p.used).map(p=>p.id).sort()).toEqual(ids);
  // Join physical source IDs to the public CSV fields. Preserve duplicate projections and the alternate Majeran row.
  const csv=records.filter(r=>r.Query===query && r['log2 (BS/M)']!=='');
  const expectedCsv=points.map(p=>{
   const raw=observations.get(p.id!);
   expect(raw,'Original export row for '+p.id).toBeDefined();
   expect(raw!.dataset_id).toBe(p.ds);
   expect(Number(raw!.effect)).toBe(p.effect);
   return [labels.get(raw!.dataset_id),raw!.source_identifier||raw!.feature_id,p.effect];
  });
  expect(csv.map(r=>[r.Dataset,r['Source feature'],Number(r['log2 (BS/M)'])]).sort()).toEqual(expectedCsv.sort());
  const ds=[...new Set(rows.map(r=>r[1]))].sort();
  const values=ds.map(id=>{const matches=rows.filter(r=>r[1]===id);return matches.reduce((sum,r)=>sum+Number(r[2]),0)/matches.length;});
  const n=values.length,mean=n?values.reduce((a,b)=>a+b,0)/n:null;
  const se=n>1?Math.sqrt(values.reduce((v,x)=>v+(x-mean!)**2,0)/(n*(n-1))):null;
  const diamond=page.locator('.summary-point').and(page.getByRole('button',{name:new RegExp('^'+query+': mean')}));
  await expect(diamond).toHaveCount(n?1:0);
  let actualMean:null|number=null,actualSe:null|number=null;
  if(n){
   await expect(diamond).toHaveAttribute('data-n',String(n));
   function measured(value:string|null){return value===null||value===''?null:Number(value);}
   actualMean=measured(await diamond.getAttribute('data-mean'));actualSe=measured(await diamond.getAttribute('data-se'));
  }
  compareNumber(actualMean,mean);compareNumber(actualSe,se);
  groups.push({query,flags:points,observation_ids:points.filter(p=>p.used).map(p=>p.id).sort(),
   dataset_ids:ds,n,mean:actualMean,se:actualSe});
 }
 if(!datasets.length)expect(lines).toHaveLength(0);
 const replayPath='/?'+new URLSearchParams({genes:identifiers.join(','),selection:JSON.stringify(request)});
 return {selection:wanted,replayPath,columns,rows:lines.length,groups};
}

test('C15 replays default, explicit all, empty and subset worker CSV selections on warm and cold caches',{tag:'@prepared'},async({page,context})=>{
 const events:string[][]=[];
 context.on('request',r=>{if(r.url().endsWith('/api/v2/query')&&r.method()==='POST')events.push(r.postDataJSON().datasets);});
 const cases=[];
 for(const alias of ['ndhH','ZemaCp092']){
  const names={[alias]:pop.ZemaCp092.direct.rows};
  await page.goto('/?genes='+alias);
  await expect(page.locator('#status')).toContainText('1 of 1');
  cases.push(await check(page,all,'default',active,names));
  const cold=events.length;
  await page.locator('#datasets-menu > summary').click();
  await page.locator('#all-datasets').click();
  cases.push(await check(page,all,'explicit',active,names));
  await page.locator('#no-datasets').click();
  cases.push(await check(page,[],'explicit',active,names));
  for(const [assay,id] of [['rna_seq','denton'],['protein','majeran08']]){
   await page.locator('[data-key="dataset:'+assay+'"] > summary').click();
   await page.locator('#dataset-'+id).check();
  }
  cases.push(await check(page,['denton','majeran08'],'explicit',active,names));
  expect(events.length).toBe(cold);
  for(const saved of cases.slice(-4)){
   await page.goto(saved.replayPath);
   await expect(page.locator('#status')).toContainText('1 of 1');
   const {datasets,selection_mode}=saved.selection;
   expect(await check(page,datasets,selection_mode,active,names)).toEqual(saved);
  }
 }
 const legacy={release_id:release,datasets:['denton']};
 await page.goto('/?'+new URLSearchParams({genes:'ndhH',selection:JSON.stringify(legacy)}));
 await expect(page.locator('#status')).toContainText('1 of 1');
 cases.push(await check(page,['denton'],'explicit',null,{ndhH:pop.ZemaCp092.direct.rows}));
 await page.goto('/?'+new URLSearchParams({genes:'ndhH',selection:JSON.stringify({release_id:release})}));
 await expect(page.locator('#status')).toContainText('Original dataset selection is unknown');
 await expect(page.locator('#download-csv')).toBeDisabled();
 expect(events.every(ids=>JSON.stringify(ids)===JSON.stringify(all))).toBe(true);
 await evidenceFile('worker-replay',{release_id:release,raw_query_datasets:events,cases});
});

test('historical dataset policies, unrelated and mixed loci retain source-identified worker populations',{tag:'@prepared'},async({page})=>{
 const cases=[];
 const seed='SEVIR.1G000100';
 for(const rev of ['2026-12-03-nix-600-opt-in','2026-12-03-nix-600',active]){
  const selection={release_id:release,selection_revision:rev};
  const ids=all.filter(k=>rev!=='2026-12-03-nix-600-opt-in'||k!=='nix2026_ribaq_hl');
  await page.goto('/?'+new URLSearchParams({genes:seed,selection:JSON.stringify(selection)}));
  await expect(page.locator('#status')).toContainText('1 of 1');
  cases.push(await check(page,ids,'default',rev,{[seed]:pop[seed].direct.rows}));
 }
 for(const genes of [['ZemaCp090'],['ndhH',seed]]){
  await page.goto('/?genes='+genes.join(','));
  await expect(page.locator('#status')).toContainText(genes.length+' of '+genes.length);
  const names=Object.fromEntries(genes.map(g=>[g,pop[g==='ndhH'?'ZemaCp092':g as keyof typeof pop].direct.rows]));
  cases.push(await check(page,all,'default',active,names));
 }
 await evidenceFile('worker-policies-mixed',{release_id:release,cases});
});

test('the prepared landing rejects a stale selection snapshot and stale embedded defaults',{tag:'@prepared'},async({page,context})=>{
 await context.route('**/',async route=>{
  const response=await route.fetch(),html=await response.text();
  await route.fulfill({response,body:html.replace(/(<script type="application\/json" id="prep-release">)(.*?)(<\/script>)/s,(_,a,config,b)=>{
   const data=JSON.parse(config);data.metadata.selection_revision='superseded';
   data.metadata.datasets.forEach((d:{default_selected:boolean})=>d.default_selected=false);
   return a+JSON.stringify(data)+b;
  })});
 });
 let stale=false;
 await context.route('**/landing-*.json.gz',async route=>{
  const original=await route.fetch(),raw=JSON.parse(gunzipSync(await original.body()).toString());
  raw.selection_provenance.selection_revision='superseded';
  stale=true;await route.fulfill({status:200,contentType:'application/gzip',body:gzipSync(JSON.stringify(raw))});
 });
 const fresh=context.waitForEvent('response',{predicate:r=>r.url().endsWith('/api/v2/query')});
 await page.goto('/');
 expect((await (await fresh).json()).selection_provenance.selection_revision).toBe(active);
 expect(stale).toBe(true);
 await expect(page.locator('#status')).toContainText('3 of 3');
 expect(await workerSelection(page)).toEqual({release_id:release,selection_revision:active,selection_mode:'default',datasets:all});
});

test('diamond and primary dataset test use the identical contributor population',{tag:'@prepared'},async({page})=>{
 const gene='Zm00001d031850',reference=pop[gene],observed=[];
 await page.goto('/?genes='+gene);
 await expect(page.locator('#status')).toContainText('1 of 1');
 for(const scope of ['direct','expanded'] as const){
  if(scope==='expanded')await page.locator('#family-overlay').check();
  await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
  const diamond=page.locator('.summary-point'),test=page.locator('.p-value');
  const direct=await page.locator('.point[data-contributes-to-summary="true"]').evaluateAll(ns=>ns.map(n=>n.getAttribute('data-observation')).sort());
  expect(direct).toEqual(reference.direct.observation_ids);
  expect(Number(await diamond.getAttribute('data-n'))).toBe(reference.direct.n);
  compareNumber(Number(await diamond.getAttribute('data-mean')),reference.direct.mean);
  compareNumber(Number(await diamond.getAttribute('data-se')),reference.direct.se);
  const stat=await test.evaluate(n=>({label:n.getAttribute('aria-label'),observation_ids:JSON.parse(n.getAttribute('data-observations')!).sort(),
   dataset_ids:JSON.parse(n.getAttribute('data-datasets')!).sort(),mean:Number(n.getAttribute('data-mean')),se:Number(n.getAttribute('data-se')),n:Number(n.getAttribute('data-n'))}));
  expect(stat.observation_ids).toEqual(reference.direct.observation_ids);
  expect(stat.dataset_ids).toEqual(reference.direct.dataset_ids);
  expect(stat.n).toBe(reference.direct.n);compareNumber(stat.mean,reference.direct.mean);compareNumber(stat.se,reference.direct.se);
  await diamond.focus();
  const diamondLabel=await page.getByRole('tooltip').locator('strong').innerText();
  if(scope==='expanded'){expect(diamondLabel).toMatch(/ · Average$/);expect(stat.label).toContain('Query and direct orthologs');}
  observed.push({scope,diamond:{...reference.direct,label:diamondLabel,observation_ids:direct},test:stat});
  await page.keyboard.press('Escape');
 }
 await evidenceFile('worker-estimands',{release_id:release,gene,datasets:all,observed});
});

test('supported alpha and beta spellings coalesce while the unqualified family stays ambiguous',{tag:'@prepared'},async({page})=>{
 const checks=[];
 for(const group of fixture.normalization){
  const inputs=group.inputs.map(id=>id.trim());
  await page.goto('/?genes='+encodeURIComponent(inputs.join(',')));
  await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
  if(group.status==='ambiguous'){
   await expect(page.locator('#resolution')).toContainText(/choose a locus/i);
   await expect(page.locator('.summary-point')).toHaveCount(0);
   continue;
  }
  const label=group.symbol.endsWith('alpha')?'PGRL1α':'PGRL1β';
  await expect(page.locator('.gene-annotation')).toHaveText([label]);
  await expect(page.locator('.gene-label')).toContainText(group.targets[0]);
  await expect(page.locator('.summary-point')).toHaveCount(1);
  await expect(page.locator('.legend [data-species="Sv"] i')).toHaveText('Setaria viridis');
  const input=page.locator('#identifiers');
  await input.fill(inputs[1]);
  const suggestion=page.locator('#gene-suggestions button[data-selection-id="'+group.targets[0]+'"]');
  await suggestion.click();
  await expect(input).toHaveValue(group.targets[0]);
  await page.locator('#search button[type="submit"]').click();
  await expect(page.locator('.gene-label')).toContainText(group.targets[0]);
  checks.push({inputs,symbol:label,selected:await input.inputValue(),species:'Setaria viridis'});
 }
 await evidenceFile('worker-normalization',{release_id:release,checks});
});
