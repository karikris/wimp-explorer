type GeneIdRow = {line:number, id:string};

export function parseGeneIdRows(contents:string):GeneIdRow[]{
 const rows:GeneIdRow[]=[];
 let first=true;
 for(const [index,raw] of contents.split(/\r\n|[\r\n]/).entries()){
  const line=index+1,field=raw.trim();
  if(!field)continue;
  const match=/^(?:"([^",\t]*)"|([^",\t]+))$/.exec(field);
  if(!match)throw new Error(`Use one gene ID per line in a single column. Check line ${line}.`);
  const id=(match[1]??match[2]).trim();
  if(first && /^(gene(?:[ _]id)?|identifier)$/i.test(id)){
   first=false;
   continue;
  }
  first=false;
  if(!id || id.length>200)throw new Error(`Line ${line} needs a gene ID of 1–200 characters.`);
  rows.push({line,id});
  if(rows.length>100)throw new Error('A file can contain up to 100 gene IDs.');
 }
 if(!rows.length)throw new Error('The file contains no gene IDs.');
 return rows;
}

export function requireKnownGeneIds(rows:GeneIdRow[], known:string[]):void{
 const valid=new Set(known);
 const invalid=rows.filter(row=>!valid.has(row.id));
 if(!invalid.length)return;
 const examples=invalid.slice(0,5).map(row=>`line ${row.line} (“${row.id}”)`);
 const more=invalid.length-examples.length;
 throw new Error('Uploads require exact gene IDs. Check '+examples.join(', ')+(more?` and ${more} more ${more===1?'entry':'entries'}`:'')+'.');
}
