import assert from 'node:assert/strict';
import ts from '../web/node_modules/typescript/lib/typescript.js';
import {readFileSync} from 'node:fs';

const ROOT = new URL('..', import.meta.url);

function moduleUrl(name, dependencies = {}) {
 let source = readFileSync(new URL('web/src/scripts/' + name + '.ts', ROOT), 'utf8');
 for (const [id, url] of Object.entries(dependencies)) source = source.replaceAll("'./" + id + "'", JSON.stringify(url));
 source=source.replace("import metadata from '../../../config/evidence-metadata.json' with {type:'json'};",'const metadata='+readFileSync(new URL('config/evidence-metadata.json', ROOT),'utf8')+';');
 source=source.replace("import unicodeLower from '../../../hosting/shared/unicode-lower.json' with {type:'json'};",'const unicodeLower='+readFileSync(new URL('hosting/shared/unicode-lower.json', ROOT),'utf8')+';');
 const js = ts.transpileModule(source, {compilerOptions:{module:ts.ModuleKind.ESNext, target:ts.ScriptTarget.ES2022}}).outputText;
 return 'data:text/javascript;base64,' + Buffer.from(js).toString('base64');
}
const names = moduleUrl('scientific-names');
const genes = moduleUrl('gene-labels', {'scientific-names': names});
const {identifierKey}=await import(genes);
for(const [input,key] of JSON.parse(readFileSync(new URL('tests/fixtures/unicode-identifier-keys.json', ROOT),'utf8')))assert.equal(identifierKey(input),key,input);
const csv = moduleUrl('visible-csv', {'gene-labels':genes,'mark-availability':moduleUrl('mark-availability'),'scientific-names':names,'annotation-comparison':moduleUrl('annotation-comparison')});
const {effectValueRows,visibleCsv} = await import(csv);
if(process.argv.includes('--import-fixture')){
 const labels=JSON.parse(readFileSync(0,'utf8'));
 const point={species:'Zm',dataset_id:'d',status:'observed',effect_semantics:'direct'};
 const rows=labels.map((label,i)=>({input:'query',status:'resolved',points:[{...point,feature_id:label,effect:-1.2345678901234567,observation_id:String(i)}]}));
 process.stdout.write(visibleCsv(rows,[],id=>id,id=>id));
 process.exit(0);
}
const {effectText,abundanceText,testResult} = await import(moduleUrl('evidence-display', {'visible-csv':csv,'scientific-names':names,'gene-labels':genes,'probability-format':moduleUrl('probability-format')}));
const point={dataset_id:'d',species:'Zm',feature_id:'=unsafe',effect:-1.2345678901234567,effect_semantics:'direct',status:'observed'};
const results=[
 {input:'PGR5',status:'resolved',points:[point,{...point,feature_id:'Zm00001d031850',effect:0},
  {...point,effect:null},{...point,effect:NaN},{...point,effect_display_eligible:false},
  {...point,effect_semantics:'marker'},{...point,status:'censored'}]},
 {input:'other',status:'ambiguous',points:[point]}
];
const species=()=> 'Maize',dataset=()=> 'Study, "source"';
assert.equal(effectValueRows(results,species,dataset).length,2);
const [header,...lines]=visibleCsv(results,[],species,dataset).split('\r\n');
const originalHeader='Query,Locus,Species,log2 (BS/M),Dataset,M abundance,BS abundance,Abundance unit,Source feature,Test rule,P-value,Q-value,Significance';
assert.equal(header,originalHeader+',Marker contrast');
assert.equal(lines.length,4);
assert.ok(lines[2].endsWith(',-1.2345678901234567'));
assert.ok(lines[0].startsWith(`PGR5,'=unsafe,Maize,-1.2345678901234567,"Study, ""source""",,,,'=unsafe,`));
assert.ok(lines[1].startsWith('PGR5,Zm00001d031850,Maize,0,"Study, ""source""",,,,Zm00001d031850,'));
const groupRows=effectValueRows([{input:'PGR5',status:'resolved',points:[
 {...point,dataset_id:'nix2026_ribaq_hl',species:'Sv',feature_id:'nix_ribaq_workbook_v1:84007c3b4568ea62dafdb72c',gene_ids:['SEVIR.6G259600']},
 {...point,dataset_id:'nix2026_ribaq_ml',species:'Sv',feature_id:'nix_ribaq_workbook_v1:plastid-group',gene_ids:['Sv:KT289405.1:ALF36136.1']},
 {...point,dataset_id:'friso',feature_id:'97.0',gene_ids:['Zm00001d031850','Zm00001d049883']},
 {...point,dataset_id:'friso',feature_id:'8.0',gene_ids:['ZemaCp032']},
]}],id=>id,id=>id);
assert.deepEqual(groupRows.map(row=>row[1]),[
 'SEVIR.6G259600','Sv:KT289405.1:ALF36136.1','Zm00001d031850; Zm00001d049883','ZemaCp032',
]);
const samplePoint={...point,feature_id:'A',observation_id:'o',contributes_to_summary:true,effect:0,gene_ids:['A']};
const base={species:'Zm',dataset_id:'d',feature_id:'A',gene_ids:['A'],observation_id:'o',unit:'TPM',status:'observed'};
const sample=(id,cell_type,value,overrides={})=>({...base,measurement_id:id,cell_type,value,...overrides});
const measurements=[sample('a','M',0),sample('b','BS',3.141592653589793),
 sample('c','M',7,{sample_id:'s1'}),sample('d','M',9,{sample_id:'s2'}),
 sample('e','M',null,{sample_id:'absent'}),sample('f','M',5,{observation_id:null,requested_identifiers:['q'],unit:'CPM',sample_id:'s3'}),
 sample('g','whole leaf',6,{observation_id:null,requested_identifiers:['q'],unit:'CPM',sample_id:'s4'})];
const q={input:'q',status:'resolved',points:[samplePoint],genes:[{gene_id:'A'}]};
const text=visibleCsv([q],measurements,id=>id,id=>id);
const [namesLine,...records]=text.trimEnd().split('\r\n');
const namesList=namesLine.split(',');
const exported=records.map(row=>Object.fromEntries(row.split(',').map((value,index)=>[namesList[index],value])));
assert.deepEqual(exported.map(r=>[r['log2 (BS/M)'],r['M abundance'],r['BS abundance'],r['Abundance unit'],r.Sample,r['Other abundance']]),[
 ['0','0','3.141592653589793','TPM','',''],['','7','','TPM','s1',''],['','9','','TPM','s2',''],
 ['','5','','CPM','s3',''],['','','','CPM','s4','6']]);
assert.equal(exported[4]['Cell type'],'whole leaf');
for (const column of ['Observation ID','Dataset ID','Contributes to summary']) {
 assert.equal(namesList.includes(column),false);
}
assert.equal(visibleCsv([{...q,points:[]}],[],id=>id,id=>id),originalHeader+'\r\n');
const zeroOnly=visibleCsv([{...q,points:[{...samplePoint,effect:null,m:0,bs:null,metric:'RPKM'}]}],[],id=>id,id=>id);
assert.ok(zeroOnly.includes('q,A,Zm,,d,0,,RPKM,'));
assert.deepEqual([1.05,-0.1292,-2.018,-0.3001,-0.001].map(effectText),['1.05','−0.13','−2.02','−0.30','0.00']);
assert.deepEqual([20,1.794,0].map(abundanceText),['20.0','1.79','0.00']);
assert.equal(testResult({...point,dataset_id:'tausta_p4cm',significance:'not_significant',q:0.8}),
 'edgeR FDR = 0.80 · not significant (FDR < 0.05)');
assert.match(testResult({...point,dataset_id:'tausta_p4cm',significance:'significant',q:0.049999}),/0\.049999 · significant/);
assert.match(testResult({...point,dataset_id:'nix2026_ribaq_ml',significance:'significant',q:0.05}),/q ≤ 0\.05/);
assert.match(testResult({...point,dataset_id:'calace',significance:'not_significant',p:0.001,q:2}),/p < 0\.05 and \|log₂ \(BS\/M\)\| ≥ 1/);
console.log('CSV precision, source loci, evidence precision and study-specific test rules verified.');

// Same sample name in another study, locus, observation or unit cannot establish a pair.
const sampleOnly={...q,points:[]};
const a=sample('left','M',0,{observation_id:null,sample_id:'plant-1'});
const b={...a,cell_type:'BS',measurement_id:'right',value:1};
const rowsFor=(items)=>visibleCsv([sampleOnly],items,id=>id,id=>id).trimEnd().split('\r\n').slice(1);
assert.equal(rowsFor([a,b]).length,1);
for(const changed of [{dataset_id:'other'},{species:'Sv'},{feature_id:'other'},{unit:'CPM'},
 {observation_id:'other'},{sample_id:'other'},{source_sample_index:2},{biological_replicate:2},{source_file:'other'},{source_sheet:'other'}]){
 assert.equal(rowsFor([a,{...b,...changed}]).length,2);
}
assert.equal(rowsFor([a,b,{...b,measurement_id:'extra'}]).length,3);
assert.equal(rowsFor([{...a,sample_id:null},{...b,sample_id:null}]).length,2);
for(const missing of [{sample_id:'',biological_replicate:''},{sample_id:null,biological_replicate:' '},{unit:''}]){
 assert.equal(rowsFor([{...a,...missing},{...b,...missing}]).length,2);
}
console.log('Verified one sample pair and separation by study, species, locus, unit, observation and sample metadata.');
