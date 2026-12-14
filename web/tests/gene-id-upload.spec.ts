import {expect,test,type Page} from '@playwright/test';
import {parseGeneIdRows} from '../src/scripts/gene-id-upload';

const setaria='SEVIR.6G259600', maize='Zm00001d046170', sorghum='Sobic.007G226700';
const upload=(page:Page,name:string,contents:string)=>page.locator('#upload').setInputFiles({
 name,mimeType:name.endsWith('.csv')?'text/csv':'text/plain',buffer:Buffer.from(contents),
});

test('single-column files retain physical line numbers and the 100-ID limit', {tag: '@both'},()=>{
 expect(parseGeneIdRows('\uFEFF"gene_id"\r\n\r\n "'+setaria+'" \r'+maize)).toEqual([{id:setaria,line:3},{id:maize,line:4}]);
 expect(parseGeneIdRows(Array(100).fill(setaria).join('\n'))).toHaveLength(100);
 for(const [contents,error] of [
  ['gene_id\n\n','no gene IDs'],[Array(101).fill(setaria).join('\n'),'up to 100'],
  [setaria+',extra','single column'],[setaria+'\t'+maize,'single column'],
  ['"'+setaria,'single column'],['""','Line 1'],['A'.repeat(201),'Line 1'],
 ])expect(()=>parseGeneIdRows(contents)).toThrow(error);
});

test('one invalid entry rejects the whole file and a corrected file accepts loci in all three species', {tag: '@prepared'},async({page})=>{
 await page.goto('/?genes='+setaria);
 await expect(page.locator('#status')).toContainText('1 of 1 requests resolved');
 const before=await page.locator('#status').innerText();
 const diamond=await page.locator('.summary-point').getAttribute('data-mean');
 await upload(page,'genes.csv','gene_id\r\n'+maize+'\r\n\r\nPGR5\r\nZm00001d999999\r\nA0A4U6W5Q6\r\n');
 const error=page.getByRole('alert');
 for(const bad of ['line 4 (“PGR5”)','line 5 (“Zm00001d999999”)','line 6 (“A0A4U6W5Q6”)'])await expect(error).toContainText(bad);
 await expect(page.locator('#identifiers')).toHaveValue(setaria);
 await expect(page.locator('#status')).toHaveText(before);
 await expect(page.locator('.summary-point')).toHaveAttribute('data-mean',diamond!);
 await upload(page,'genes.csv',[maize,sorghum,setaria].join('\n'));
 await expect(page.locator('#identifiers')).toHaveValue([maize,sorghum,setaria].join('\n'));
 await expect(page.locator('#status')).toContainText('3 of 3 requests resolved');
 await expect(page.locator('.gene-label')).toHaveText([maize,sorghum,setaria]);
 await expect(page.locator('#upload-error')).toBeEmpty();
});

test('a catalogue outage leaves the current result available and the same file can be retried', {tag: '@prepared'},async({page})=>{
 await page.goto('/?genes='+setaria);
 await expect(page.locator('#status')).toContainText('1 of 1 requests resolved');
 await page.route('**/api/v2/gene-ids',route=>route.fulfill({status:503,json:{detail:'Catalogue unavailable'}}),{times:1});
 await upload(page,'genes.txt',maize);
 await expect(page.getByRole('alert')).toContainText('Catalogue unavailable');
 await expect(page.locator('#identifiers')).toHaveValue(setaria);
 await expect(page.locator('#download-csv')).toBeEnabled();
 await upload(page,'genes.txt',maize);
 await expect(page.locator('.gene-label')).toHaveText(maize);
 await expect(page.locator('#upload-error')).toBeEmpty();
});

test('a late upload response cannot replace a newer manual query', {tag: '@prepared'},async({page})=>{
 await page.goto('/?genes='+setaria);
 await expect(page.locator('#status')).toContainText('1 of 1 requests resolved');
 const received=Promise.withResolvers<void>(),resume=Promise.withResolvers<void>(),finished=Promise.withResolvers<void>();
 await page.route('**/api/v2/gene-ids',async route=>{
  const response=await route.fetch();
  received.resolve();
  await resume.promise;
  try{await route.fulfill({response});}finally{finished.resolve();}
 });
 await upload(page,'genes.txt',maize);
 await received.promise;
 await page.locator('#identifiers').fill('PEPC');
 await page.locator('#search button[type="submit"]').click();
 resume.resolve();await finished.promise;
 await expect(page.locator('.gene-label')).toHaveText('SEVIR.4G143500');
 await expect(page.locator('#identifiers')).toHaveValue('PEPC');
 await expect(page.locator('#upload-error')).toBeEmpty();
});
