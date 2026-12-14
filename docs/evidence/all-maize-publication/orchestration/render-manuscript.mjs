import {readFile,writeFile,mkdir} from 'node:fs/promises';
import {resolve,join} from 'node:path';
import {pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
const [origin,release,output]=process.argv.slice(2);
const root=process.cwd();
const manifest=JSON.parse(await readFile(join(release,'manifest.json'),'utf8'));
const spec=JSON.parse(await readFile(join(root,'config/manuscript-gene-set-20261208.json'),'utf8'));
const metadata=await (await fetch(origin+'/api/v2/release')).json();
assert.equal(metadata.release_id,manifest.release_id);
assert.deepEqual(metadata.files,manifest.files);
await mkdir(output);
const {chromium}=await import(pathToFileURL(join(root,'web/node_modules/playwright/index.mjs')));
const browser=await chromium.launch();
const files={};
try {
 const page=await browser.newPage({viewport:{width:1440,height:1000},deviceScaleFactor:1});
 for(const figure of ['1','2']){
  const identifiers=spec.genes.filter(g=>g.figure===figure).map(g=>g.locus);
  const selection={release_id:manifest.release_id,selection_revision:metadata.selection_revision,selection_mode:'explicit',datasets:spec.selection.datasets};
  const url=new URL('/',origin);url.searchParams.set('genes',identifiers.join(','));
  url.searchParams.set('selection',JSON.stringify({selection_provenance:selection,release_id:manifest.release_id}));
  await page.goto(url.href);
  await page.waitForFunction(n=>document.querySelector('#status').textContent.startsWith(`${n} of ${n} requests resolved`),identifiers.length);
  assert.deepEqual(await page.locator('#panels .gene-label').allTextContents(),identifiers);
  await page.locator('#download-figure').click();
  const event=page.waitForEvent('download');await page.locator('[data-format="svg"]').click();
  const name='figure-'+figure+'.svg';await (await event).saveAs(join(output,name));
  const raw=await readFile(join(output,name));
  const extracted=await page.evaluate(xml=>{
   const doc=new DOMParser().parseFromString(xml,'image/svg+xml');
   if(doc.querySelector('parsererror'))throw Error('Invalid SVG');
   return {selection:JSON.parse(doc.querySelector('metadata').textContent),observations:[...doc.querySelectorAll('[data-observation]')].map(e=>e.getAttribute('data-observation')).sort()};
  },raw.toString('utf8'));
  assert.deepEqual(extracted.selection,selection);
  assert.ok(extracted.observations.length>0);
  files[name]={identifiers,sha256:createHash('sha256').update(raw).digest('hex'),bytes:raw.length,...extracted};
 }
 await writeFile(join(output,'render.json'),JSON.stringify({release_id:manifest.release_id,origin,browser:browser.version(),source_document:spec.source_document,files,passed:true,scope:'New all-public/direct-orthologue figure exports; original manuscript image bytes were unavailable.'},null,2)+'\n');
}finally{await browser.close();}
