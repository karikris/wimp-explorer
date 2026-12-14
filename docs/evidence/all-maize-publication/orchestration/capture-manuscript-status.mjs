import {readFile,writeFile} from 'node:fs/promises';
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';
import assert from 'node:assert/strict';
const [artifacts]=process.argv.slice(2);
const {chromium}=await import(pathToFileURL(join(process.cwd(),'web/node_modules/playwright/index.mjs')));
const browser=await chromium.launch();
const report={};
try{
 for(const backend of ['native','php']){
  const data=JSON.parse(await readFile(join(artifacts,backend+'-gene-set.json'),'utf8'));
  const page=await browser.newPage();
  const url=new URL('/',data.origin);url.searchParams.set('genes','SEVIR.4G143500,SEVIR.3G276100,SEVIR.1G016600');
  await page.goto(url.href);
  await page.waitForFunction(()=>document.querySelector('#status').textContent.startsWith('3 of 3 requests resolved'));
  const status=await page.locator('#status').innerText();
  assert.match(status,/153 records found/);
  report[backend]={origin:data.origin,status,matches_printed_153_records:true};
  await page.close();
 }
 await writeFile(join(artifacts,'figure1-record-count.json'),JSON.stringify({passed:true,readers:report,interpretation:'The interface counts evidence points plus M/BS measurement records; 153 is not the t-test sample size.'},null,2)+'\n',{flag:'wx'});
}finally{await browser.close();}
