import {studyFeature} from './gene-labels';
import {usableValue} from './mark-availability';
import {scientificText} from './scientific-names';
import {matchReason,type AnnotationMatch} from './annotation-comparison';

type Source = {dataset_id:string; species:string; feature_id:string; gene_ids?:readonly string[]; source_identifier?:string};
type EffectPoint = Source & {
 observation_id?:string; effect:number|null; effect_semantics:string; effect_display_eligible?:boolean; status:string;
 m?:number|null; bs?:number|null; metric?:string; family_relationship?:string; protein_group?:string;
 source_json?:{protein_group?:string}; test_rule?:string; p?:number|null; q?:number|null; significance?:string;
};
type Query = {
 input:string; status:string; points:EffectPoint[]; annotation_match?:AnnotationMatch; genes?:{gene_id:string}[];
 lookup_provenance?:{requested_id:string;selection_id?:string}[];
};
type Measurement = Source & {
 measurement_id:string; observation_id?:string|null; requested_identifiers?:string[]; cell_type?:string;
 value:number|null; unit:string; status?:string; quantity_type?:string; condition?:string; material_id?:string;
 source_file?:string; source_sheet?:string; sample_id?:string|null; source_sample_index?:number|string|null; biological_replicate?:string|number|null; tissue?:string;
};
type Label = (id:string)=>string;
type ValueRow = [query:string,locus:string,species:string,value:number,dataset:string];

export function displayedLocus(point: Pick<Source,'dataset_id'|'feature_id'|'gene_ids'>):string {
 if(point.dataset_id==='friso' || point.dataset_id.startsWith('nix2026_ribaq_'))return point.gene_ids?.join('; ') ?? '';
 return point.feature_id;
}
const finite=(value:unknown):value is number=>typeof value==='number' && Number.isFinite(value);
function hasEffect(p:EffectPoint):p is EffectPoint & {effect:number}{
 return p.effect_semantics==='direct' && p.effect_display_eligible!==false && usableValue(p.effect,p.status);
}

export function effectValueRows(results:Query[],speciesName:Label,datasetLabel:Label):ValueRow[]{
 return results.filter(r=>r.status==='resolved').flatMap(r=>r.points.filter(hasEffect).map((p):ValueRow=>
  [scientificText(r.input),displayedLocus(p),speciesName(p.species),p.effect,datasetLabel(p.dataset_id)]));
}

type Abundance = Pick<Measurement,'cell_type'|'value'|'unit'|'status'|'quantity_type'|'condition'|'material_id'|'sample_id'|'source_sample_index'|'biological_replicate'|'tissue'>;
type Cell = string|number;
const headers=['Query','Locus','Species','log2 (BS/M)','Dataset','M abundance','BS abundance','Abundance unit',
 'Source feature','Test rule','P-value','Q-value','Significance'] as const;
type CsvRecord = Record<string,Cell>;
function sample(m:Pick<Abundance,'sample_id'|'source_sample_index'>){return m.sample_id || (m.source_sample_index ?? '');}
function identified(value:unknown){return value!=null && String(value).trim()!=='';}
// Within one source observation only an unambiguous M/BS pair shares a tooltip or CSV row.
export function pairedAbundances<T extends Partial<Abundance>>(measurements:T[]):T[][]{
 const batches=new Map<string,T[]>();
 for(const m of measurements){
  const key=JSON.stringify([m.unit,m.quantity_type,m.condition,m.material_id,m.tissue,m.sample_id,m.source_sample_index,m.biological_replicate]);
  const batch=batches.get(key) ?? [];
  batch.push(m);batches.set(key,batch);
 }
 return [...batches.values()].flatMap(batch=>
  batch.length===2 && batch.some(m=>m.cell_type==='M') && batch.some(m=>m.cell_type==='BS') ? [batch] : batch.map(m=>[m]));
}
function csvCell(value:Cell){
 const text=typeof value==='string' && /^(?:[\t\r\n]|\s*[=+@-])/u.test(value) ? "'"+value : String(value);
 return /[",\r\n]/.test(text)?'"'+text.replaceAll('"','""')+'"':text;
}

export function visibleCsv(results:Query[],measurements:Measurement[],speciesName:Label,datasetLabel:Label,
 datasetTestRule:(id:string)=>string|undefined=()=>undefined){
 const byObservation=new Map<string,Measurement[]>(), byQuery=new Map<string,Measurement[]>(), byLocus=new Map<string,Measurement[]>();
 function index(map:Map<string,Measurement[]>,key:string,m:Measurement){
  const list=map.get(key)??[];
  list.push(m);map.set(key,list);
 }
 for(const m of measurements){
  if(m.observation_id)index(byObservation,m.observation_id,m);
  if(m.requested_identifiers?.length){for(const id of m.requested_identifiers)index(byQuery,id,m);}
  else for(const id of m.gene_ids??[])index(byLocus,id,m);
 }
 const rows:CsvRecord[]=[];
 const optional=new Set<string>();
 function add(query:Query,source:Source,values:Abundance[],point?:EffectPoint){
  const pairs=pairedAbundances(values).map(pair=>pair.filter(m=>m.status==='censored' ||
   (finite(m.value) && !['missing','not_detected'].includes(m.status??'')))).filter(pair=>pair.length);
  const effect=point && hasEffect(point)?point.effect:null;
  const marker=point?.effect_semantics==='marker' && point.effect_display_eligible!==false && usableValue(point.effect,point.status);
  if(!pairs.length && effect===null && !marker)return;
  if(!pairs.length)pairs.push([]);
  for(const [index,pair] of pairs.entries()){
   const stat=index===0 && (effect!==null || marker)?point:undefined;
   const row:CsvRecord={
    Query:scientificText(query.input),Locus:displayedLocus(source),Species:speciesName(source.species),
    'log2 (BS/M)':index===0?effect??'':'',Dataset:datasetLabel(source.dataset_id),
    'Source feature':studyFeature(point??source),
    'Test rule':stat?(stat.test_rule ?? datasetTestRule(source.dataset_id) ?? ''):'', 'P-value':stat?.p??'', 'Q-value':stat?.q??'',Significance:stat?.significance??'',
   };
   function extra(key:string,value:Cell|null|undefined){if(value!=null && value!==''){row[key]=value;optional.add(key);}}
   if(marker && index===0)extra('Marker contrast',point!.effect);
   for(const m of pair){
    const cell=m.cell_type;
    const value=m.status==='censored'?null:m.value;
    if(cell==='M' || cell==='BS')row[cell+' abundance']=value??'';
    else {extra('Cell type',cell);extra('Other abundance',value);}
    row['Abundance unit']=m.unit;
    if(m.status && !['observed','quantified'].includes(m.status))extra((cell==='M'||cell==='BS'?cell+' ':'')+'status',m.status);
    extra('Quantity',m.quantity_type);extra('Condition',m.condition);
    if(m.material_id!==source.dataset_id)extra('Material',m.material_id);
    extra('Tissue',m.tissue);extra('Sample',sample(m));extra('Replicate',m.biological_replicate);
   }
   extra('Family relationship',point?.family_relationship);
   if(query.annotation_match)extra('Annotation match',matchReason(query.annotation_match)+' (comparison for '+query.annotation_match.queries.join('; ')+')');
   rows.push(row);
  }
 }
 for(const query of results){
  if(query.status!=='resolved')continue;
  const ids=new Set([query.input,...(query.lookup_provenance??[]).flatMap(r=>[r.requested_id,r.selection_id])]);
  const loci=new Set(query.genes?.map(g=>g.gene_id));
  for(const p of query.points){
   const native=p.observation_id && byObservation.get(p.observation_id);
   // Older observation-only responses carry the released cell values directly.
   const values=native || (p.effect_semantics==='direct'?[
    {cell_type:'M',value:p.m??null,unit:p.metric??'',status:p.status},
    {cell_type:'BS',value:p.bs??null,unit:p.metric??'',status:p.status},
   ].filter(m=>finite(m.value)):[]);
   add(query,p,values,p);
  }
  // Sample-only views can return measurements without a corresponding observation in this result.
  const seen=new Set(query.points.map(p=>p.observation_id));
  const samples=new Set([...ids].flatMap(id=>id?(byQuery.get(id)??[]):[]));
  for(const locus of loci)for(const m of byLocus.get(locus)??[])samples.add(m);
  const groups=new Map<string,Measurement[]>();
  for(const m of samples){
   if(m.observation_id && seen.has(m.observation_id))continue;
   const selected=m.gene_ids?.filter(id=>loci.has(id));
   const source={...m,gene_ids:selected?.length?selected:m.gene_ids};
   // Sample indices and replicate numbers can restart in a different source sheet.
   const identifiedSample=[m.sample_id,m.source_sample_index,m.biological_replicate].some(identified);
   const mayPair=identified(m.observation_id) || (identifiedSample && identified(m.unit));
   const key=JSON.stringify([m.dataset_id,m.species,m.feature_id,m.source_identifier,m.source_file,m.source_sheet,
    [...(m.gene_ids??[])].sort(),m.observation_id,
    mayPair ? null : m.measurement_id]);
   const group=groups.get(key)??[];
   group.push(source);groups.set(key,group);
  }
  for(const group of groups.values()){
   add(query,group[0],group);
  }
 }
 const columns=[...headers,...['Marker contrast','Quantity','Condition','Material','Tissue','Sample','Replicate','Cell type','Other abundance','M status','BS status','status','Family relationship','Annotation match'].filter(key=>optional.has(key))];
 return [columns.join(','),...rows.map(row=>columns.map(k=>csvCell(row[k]??'')).join(','))].join('\r\n')+'\r\n';
}
