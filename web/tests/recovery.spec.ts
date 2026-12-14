import {expect,test,type Page} from '@playwright/test';
import {readFile} from 'node:fs/promises';

async function submit(page:Page,value:string){
 await page.locator('#identifiers').fill(value);
 await page.locator('#search').evaluate((form:HTMLFormElement)=>form.requestSubmit());
}
async function emptyResult(page:Page,message:string){
 await expect(page.locator('#status')).toContainText(message);
 await expect(page.locator('#panels svg,#evidence-body tr,#resolution > *')).toHaveCount(0);
 await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
 for(const id of ['download-csv','download-figure'])await expect(page.locator('#'+id)).toBeDisabled();
 for(const id of ['family-overlay','similar-genes','similar-group'])await expect(page.locator('#'+id)).toBeHidden();
}
async function recovered(page:Page){
 const gene='Zm00001d046170';
 await submit(page,gene);
 await expect(page.locator('#status')).toContainText('1 of 1');
 await expect(page.locator('#download-figure')).toBeEnabled();
 await expect(page.getByRole('button',{name:'Download selection'})).toHaveCount(0);
 const pending=page.waitForEvent('download');
 await page.locator('#download-csv').click();
 const bytes=await readFile((await (await pending).path())!);
 const rows=bytes.toString().trim().split('\r\n').slice(1);
 expect(rows.length).toBeGreaterThan(0);
 expect(rows.every(row=>row.startsWith(gene+','))).toBe(true);
 await test.info().attach('download-csv',{body:bytes,contentType:'text/csv'});
}
test('worker startup and message decoding failures allow same-tab retries',{tag:'@prepared'},async({page})=>{
 await page.route(/query\.worker[^/]*\.js$/,route=>route.fulfill({contentType:'text/javascript',body:"throw Error('fixture worker startup');"}),{times:1});
 await page.addInitScript(()=>{
  const Native=window.Worker;
  window.Worker=class extends Native {
   postMessage(message:any){
    if((window as any).failDecode){
     (window as any).failDecode=false;
     queueMicrotask(()=>this.dispatchEvent(new MessageEvent('messageerror')));
    }else super.postMessage(message);
   }
  };
 });
 await page.goto('/');
 await emptyResult(page,'Retry the search');
 await recovered(page);
 await page.evaluate(()=>{(window as any).failDecode=true;});
 await submit(page,'SEVIR.4G143500');
 await emptyResult(page,'could not be decoded');
 await recovered(page);
});

test('late worker replies after blank and invalid submissions leave downloads cleared',{tag:'@prepared'},async({page})=>{
 await page.addInitScript(()=>{
  const Native=window.Worker;
  window.Worker=class extends Native {
   constructor(url:string|URL,options?:WorkerOptions){
    super(url,options);
    this.addEventListener('message',event=>{
     const state=window as any;
     if(!state.holdReply)return;
     event.stopImmediatePropagation();state.holdReply=false;
     state.releaseReply=()=>{this.dispatchEvent(new MessageEvent('message',{data:event.data}));state.releaseReply=null;};
    },true);
   }
  };
 });
 await page.goto('/');
 await expect(page.locator('#plot-tab-dots')).toBeEnabled();
 for(const invalid of ['', 'x'.repeat(201)]){
  await page.evaluate(()=>{(window as any).holdReply=true;});
  await submit(page,'SEVIR.4G143500');
  await page.waitForFunction(()=>!!(window as any).releaseReply);
  for(const id of ['family-overlay','similar-genes','similar-group'])await expect(page.locator('#'+id)).toBeHidden();
  await submit(page,invalid);
  const message=invalid?'Use up to 100':'Enter at least one gene';
  await emptyResult(page,message);
  await page.evaluate(()=>(window as any).releaseReply());
  await emptyResult(page,message);
  await recovered(page);
 }
});
