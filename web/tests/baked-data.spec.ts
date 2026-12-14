import {test,expect} from '@playwright/test';
import {createServer} from 'node:http';
import {execFile} from 'node:child_process';
import {promisify} from 'node:util';
import {mkdtemp,readFile,rm} from 'node:fs/promises';
import {tmpdir} from 'node:os';
import {fileURLToPath} from 'node:url';
import {join} from 'node:path';

test('served baked metadata preserves literal replacement characters',{tag:'@prepared'},async({page,baseURL})=>{
 const dir=await mkdtemp(join(tmpdir(),'wimp-bake-test-'));
 const metadata=await (await page.request.get('/api/v2/release')).json();
 metadata.datasets[0].label+=" $& $$ $` $' $1";
 const server=createServer(async(req,res)=>{
  try{
   if(req.url==='/api/v2/release'){res.setHeader('content-type','application/json');res.end(JSON.stringify(metadata));return;}
   if(req.url==='/'||req.url==='/baked'){
    res.setHeader('content-type','text/html');
    res.end(await readFile(req.url==='/'?new URL('../dist/index.html',import.meta.url):join(dir,'index.html')));return;
   }
   const chunks:Buffer[]=[];for await(const chunk of req)chunks.push(chunk);
   const upstream=await fetch(new URL(req.url!,baseURL),{method:req.method,headers:{'content-type':'application/json'},
    body:req.method==='POST'?Buffer.concat(chunks):undefined});
   res.writeHead(upstream.status,{'content-type':upstream.headers.get('content-type')||'application/octet-stream'});
   res.end(Buffer.from(await upstream.arrayBuffer()));
  }catch(error){res.writeHead(500);res.end(String(error));}
 });
 await new Promise<void>(resolve=>server.listen(0,'127.0.0.1',resolve));
 try{
  const address=server.address();if(!address||typeof address==='string')throw Error('Expected loopback port');
  const origin='http://127.0.0.1:'+address.port;
  await promisify(execFile)(process.execPath,[fileURLToPath(new URL('../scripts/bake-landing.mjs',import.meta.url)),origin,dir]);
  const html=await (await page.request.get(origin+'/baked')).text();
  const actual=await page.evaluate(html=>JSON.parse(new DOMParser().parseFromString(html,'text/html').querySelector('#prep-release')!.textContent!),html);
  expect(actual.metadata.datasets).toEqual(metadata.datasets);
  await test.info().attach('literal-label',{body:JSON.stringify({expected:metadata.datasets[0].label,actual:actual.metadata.datasets[0].label}),contentType:'application/json'});
 }finally{server.closeAllConnections();server.close();await rm(dir,{recursive:true,force:true});}
});
