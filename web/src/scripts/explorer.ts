import {renderFilterAccordion} from './filter-controls';
import {downloadBlob,measureTextWidth,svg,svgNS} from './svg-kit';
import {identifierKey} from './gene-labels';
import {appendScientific, type NameContext} from './scientific-names';
import {decimalText, assayHeading, EFFECT_LABEL, effectText, heatmapColour, observationCard, scientificText} from './evidence-display';
import {bindTooltip, closeTooltip} from './tooltip';
import {homologWorkspace} from './homologs';
import {comparisonLocusName, dotRowIdentity, geneLabel, maizeQueryNames, measuredPlotIdentity, type MaizeNames, type LocusLabel, type PlotGene} from './gene-labels';
import {dotRowLabel, dotViewBoxLeft} from './dot-row-label';
import {abundanceObservations, familyObservations} from './family-observations';
import {effectValueRows,visibleCsv} from './visible-csv';
import {markerNode,markerIcon,cellMarkers} from './markers';
import registry from '../../../config/visualisations.json';
import landingGenes from '../../../config/landing-genes.json';
import {measurementPlots} from './evidence-views';
import {datasetPoints,positionDots,type Point} from './plot';
import {findGenes, type CatalogueGene} from './catalogue';
import {parseGeneIdRows, requireKnownGeneIds} from './gene-id-upload';
import {bindPlotTabs} from './plot-tabs';
import {usableValue} from './mark-availability';
import {datasetTests,decemberDatasetMeans,probabilityText,type DatasetTests} from './dataset-statistics';
import {type AnnotationMatch,type FamilyLocus,type HomologGroup} from './annotation-comparison';
import {comparisonController} from './comparison-controls';
import {bulkSelection,coreSpecies,speciesNames,markerStyle,type Plant} from './selection';
type Dataset={dataset_id:string,label:string,species:string,assay:string,dataset_type?:string,evidence_class?:string,publication_status?:string,reference?:string,citation?:string,citation_doi?:string,citation_url?:string,preprint_version?:string,preprint_date?:string,source_authority?:string,abundance_unit?:string,note?:string,test_rule?:string,default_selected?:boolean|null,experiment_family?:string,processing_version?:string,analysis_role?:string};
type Gene=CatalogueGene & PlotGene & {ortholog_types?:string[]};
type Route={requested_id:string,selection_id?:string,matched_symbol?:string|null,resolved_wimp_ids:string[],v5_gene_ids:string[],mapping_status:string,mapping_sources:string[]};
type Result={evidence_policy?:string,lookup_provenance?:Route[],input:string,status:string,seed_genes?:string[],direct_loci?:string[],family_loci?:string[],evolutionary_groups?:string[],homolog_groups?:HomologGroup[],annotation_match?:AnnotationMatch,genes:Gene[],candidates?:Gene[],points:Point[],mapping_caveat?:string|null,summary:{mean:number|null,se:number|null,n:number,observation_ids:string[],tests?:DatasetTests}};
type ComparisonOptions={canAddFamily:boolean,groups:{id:string,label:string}[],selected?:string};
type Comparison=ComparisonOptions & {byPlot:{effects:ComparisonOptions,abundances:ComparisonOptions},genes:AnnotationMatch[],representative?:FamilyLocus,plotHeading?:string};
let comparison:Comparison|undefined;
const expressionFilters={overlay:false,similar:false,similar_group:''};
type DatasetSelection={release_id:string,selection_revision:string|null,selection_mode:'default'|'explicit',datasets:string[]};
type Evidence={selection_provenance:DatasetSelection,release_id:string,staging:boolean,results:Result[],comparisons?:Record<string,any>,experiment_notices?:{experiment_family:string,dataset_ids:string[],message:string}[]};
type ViewOption={id:string,label:string,plots:{id:string,label:string}[]};
let availableViews:ViewOption[]=[];const rememberedPlots=new Map<string,string>();
const implementedPlots=new Set(registry.map(p=>p.id));
const $=<T extends HTMLElement>(id:string)=>document.getElementById(id) as T;
let species:Record<string,{name:string}>=Object.fromEntries(Object.entries(speciesNames).map(([id,name])=>[id,{name}]));
let plants:Plant[]=[],datasetGroups:{group_id:string,label:string}[]=[],evidenceClass='direct_M_BS';
type SampleMeasurement={observation_id?:string,source_loci?:PlotGene[],requested_identifiers?:string[],status?:string,measurement_id:string,dataset_id:string,species:string,feature_id:string,source_identifier:string,description:string,value:number|null,unit:string,tissue:string,condition:string,material_id:string,sample_id:string,biological_replicate:string,pool_size:number,source_file:string,source_sheet:string,source_row:number,source_column:number,gene_ids:string[],cell_type?:string,uncertainty?:number|null,uncertainty_type?:string,n?:number|null,quantity_type?:string,detail?:string,source_sample_index?:number|string|null,source_chart?:string,source_formula?:string,source_point_index?:number|string,source_figure?:string,source_slide?:number|string,associated_PPR?:string,source_region?:string};
let contextMeasurements:SampleMeasurement[]=[];
let downloadCsv='';
let activeRevision:string|null=null;
let savedSelection:DatasetSelection|null=null;
let selectionWarning='';
let explicitDatasets=false;
function editDatasets(ids:Set<string>){
 selectedDatasets=ids;
 savedSelection=null;
 explicitDatasets=true;
}
function datasetSelection():DatasetSelection{
 return savedSelection??{release_id:releaseId,selection_revision:activeRevision,
  selection_mode:explicitDatasets?'explicit':'default',datasets:[...selectedDatasets].sort()};
}
let maizeNames:MaizeNames=new Map();
let datasets:Dataset[]=[],releaseId='',mappingRelease='',plotLabelRevision='',contributorRevision='',identifiers:string[]=[],data:Evidence|null=null;
type SearchToken={selection:string, original:string, display?:string, preset?:boolean, matchedSymbol?:string};
let draftTokens:SearchToken[]=[], submittedTokens:SearchToken[]=[];
let uploadRequest:AbortController|null=null;
function clearUpload(){
 uploadRequest?.abort();
 uploadRequest=null;
 $('upload-error').textContent='';
}
const canonicalQueryIds=new Map<string,string>();
const tokenText=(t:SearchToken)=>t.preset?t.original:t.display??t.selection;
function chosenToken(g:Gene,original:string):SearchToken{
 const term=g.match_term?.trim();
 const exact=term && ['symbol','alias'].includes(g.match_field??'') && identifierKey(term)===identifierKey(original);
 return {selection:g.selection_id||g.gene_id,original,display:g.gene_id,matchedSymbol:exact?term:undefined};
}
const splitQueries=(text:string)=>text.split(/[,\n\r]+/).map(s=>s.trim()).filter(Boolean);
function readTokens(values:string[], previous:SearchToken[]=[]):SearchToken[]{
 const remaining=previous.slice();
 return values.map(selection=>{
  const found=remaining.findIndex(t=>tokenText(t)===selection);
  return found<0?{selection,original:selection}:remaining.splice(found,1)[0];
 });
}
function submitSearch(tokens:SearchToken[]){
 clearUpload();
 submittedTokens=tokens.slice();
 identifiers=tokens.map(t=>t.selection);
 return load(true);
}
function tokensForResult(result:Result){
 const keys=new Set([result.input,...(result.lookup_provenance||[]).map(r=>r.selection_id||r.requested_id)]);
 return submittedTokens.filter(t=>keys.has(t.selection));
}
function landingToken(result:Result){
 const tokens=tokensForResult(result);
 return !result.annotation_match && tokens.every(t=>t.preset)?tokens[0]:undefined;
}
function originalQueries(result:Result):string[]{
 const routes=result.lookup_provenance || [];
 const selections=new Map(routes.map(r=>[r.selection_id||r.requested_id,r.requested_id]));
 const tokens=tokensForResult(result);
 const originals=tokens.map(t=>canonicalQueryIds.get(t.selection) ?? (t.original===t.selection?(selections.get(t.selection)||t.original):t.original));
 return [...new Set(originals.length?originals:routes.length?routes.map(r=>canonicalQueryIds.get(r.selection_id||r.requested_id)??r.requested_id):[result.input])];
}
function applyCanonicalQueryIds(results:Result[]){
 canonicalQueryIds.clear();
 for(const r of results)if(r.status==='resolved')for(const route of r.lookup_provenance||[]){
  if(route.resolved_wimp_ids.length===1 && route.v5_gene_ids.some(id=>id.toLowerCase()===route.requested_id.toLowerCase())){
   canonicalQueryIds.set(route.selection_id||route.requested_id,route.resolved_wimp_ids[0]);
  }
 }
 if(!canonicalQueryIds.size)return;
 const display=(id:string)=>canonicalQueryIds.get(id)??id;
 for(const r of results)if(r.status==='resolved')r.input=display(r.input);
 for(const plant of plantOptions)for(const gene of plant.genes)gene.query=display(gene.query);
 for(const m of contextMeasurements)if(m.requested_identifiers)m.requested_identifiers=[...new Set(m.requested_identifiers.map(display))];
}
const excludedSpecies=new Set<string>(),excludedLoci=new Set<string>();
let plantOptions: {id:string,label:string,plots:{id:string,label:string,species:string[]}[],genes:(Gene&{query:string})[]}[]=[];
let filterOptions:Record<string,{gene_ids:string[],dataset_ids:string[]}>={};
let plotSupport:Record<string,{species:string[],observation_ids:string[],measurement_ids:string[]}>={};
let displayedSpecies=new Set<string>(),hasPlotSupport=false;
let selectedSpecies=new Set(coreSpecies),selectedDatasets=new Set<string>();
let controller:AbortController|null=null,loading=false,viewMode='dots';
let lastExpressionPlot='dots';
const plotTabs=bindPlotTabs($('plot-tabs'),plot=>{
 viewMode=plot;
 rememberedPlots.set(evidenceClass,plot);
 if(plot && plot!=='homologs')lastExpressionPlot=plot;
 updatePlotControls();
 if(comparison && plot!=='homologs'){
  const support=comparison.byPlot[plot==='abundance_dots'?'abundances':'effects'];
  if(loading || (expressionFilters.overlay && !support.canAddFamily) || comparison.selected!==support.selected){
   void load(false,true);
   return;
  }
  comparison={...comparison,...support};
 }
 buildControls();
 render();
});
const datasetLabel=(id:string)=>datasets.find(d=>d.dataset_id===id)?.label||id;
function abundanceHeading(id:string,plant:string){
 const dataset=datasets.find(d=>d.dataset_id===id);
 const type=assayHeading(dataset?.dataset_type)||'Source measurement';
 const label=dataset?.label||id;
 return [label.endsWith(' '+type)?label.slice(0,-type.length-1):label,species[plant]?.name||plant,type].join(' · ');
}
const speciesName=(id:string)=>species[id]?.name||id;
function values(){return effectValueRows(data?.results||[],speciesName,datasetLabel);}
function styleFor(id:string){return markerStyle(plants.find(p=>p.species===id)!,selectedSpecies,plants);}

function el<K extends keyof HTMLElementTagNameMap>(tag:K,text?:string,names?:NameContext){const n=document.createElement(tag);if(text)appendScientific(n,text,names);return n;}
function releaseDate(id:string){return /^\d{4}-\d{2}-\d{2}(?=-|$)/.exec(id)?.[0];}
function say(text:string){$('status').textContent=scientificText(text);}
async function api(path:string,body?:unknown,signal?:AbortSignal){const r=await fetch(`/api/${['evidence','release','measurements','availability','selection','gene-ids'].includes(path)?'v2':'v1'}/${path}`,body?{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body),signal}:{signal});if(!r.ok){const e=await r.json().catch(()=>({detail:'Service unavailable'}));throw new Error(typeof e.detail==='string'?e.detail:`Request failed (${r.status})`);}return r.json();}
function selection(replay=savedSelection){return {identifiers,species:[...selectedSpecies],...(replay?{replay}:explicitDatasets?{datasets:[...selectedDatasets]}:{}),loci:null,excluded_loci:[...excludedLoci],include_plant_options:true,related:true,include_context_markers:evidenceClass==='direct_M_BS',release_id:releaseId,evidence_class:evidenceClass};}
let worker:Worker|undefined;
const pendingQueries=new Map<number,{resolve:(value:any)=>void,reject:(error:Error)=>void}>();
function preparedWorker(){
 if(worker)return worker;
 const instance=new Worker(new URL('./query.worker.ts',import.meta.url),{type:'module'});
 worker=instance;
 function fail(reason:string){
  if(instance!==worker)return;
  instance.terminate();worker=undefined;
  for(const request of pendingQueries.values())request.reject(new Error(reason));
 }
 instance.onerror=event=>{event.preventDefault();fail(event.message||'Prepared worker failed');};
 instance.addEventListener('messageerror',()=>fail('Prepared worker response could not be decoded'));
 instance.onmessage=({data})=>{
  if(!data || typeof data.id!=='number'){fail('Invalid prepared worker response');return;}
  const request=pendingQueries.get(data.id);
  if(data.error)request?.reject(new Error(data.error));else request?.resolve(data.value);
 };
 return instance;
}
const bootstrap=document.querySelector<HTMLScriptElement>('#prep-release');
const landing=bootstrap?JSON.parse(bootstrap.textContent!):null;
let prepared=false, withComparisons=false;
let sequence=0;
function localQuery(signal:AbortSignal){
 const id=++sequence;
 const initial=landing && JSON.stringify(identifiers)===JSON.stringify(landing.identifiers);
 return new Promise<any>((resolve,reject)=>{
  const instance=preparedWorker();
  const cleanup=()=>{pendingQueries.delete(id);signal.removeEventListener('abort',abort);};
  const abort=()=>{cleanup();reject(new DOMException('Cancelled','AbortError'));};
  pendingQueries.set(id,{resolve:value=>{cleanup();resolve(value);},reject:error=>{cleanup();reject(error);}});
  signal.addEventListener('abort',abort,{once:true});
  try{instance.postMessage({id,selection:{...selection(),selection_provenance:datasetSelection(),active_selection_revision:activeRevision,available_datasets:datasets.map(d=>d.dataset_id).sort(),mapping_release:mappingRelease,plot_label_revision:plotLabelRevision,contributor_policy_revision:contributorRevision,plot:lastExpressionPlot,with_comparisons:withComparisons,...expressionFilters},bootstrap:initial?landing.bundle:null,plots:registry});}catch(error){cleanup();reject(error);}
 });
}
async function load(newQuery=false,keepTabFocus=false){
 closeTooltip();controller?.abort();
 const invalid=!identifiers.length?'Enter at least one gene.':
  identifiers.length>100||identifiers.some(x=>x.length>200)?'Use up to 100 identifiers, each no longer than 200 characters.':'';
 if(invalid){clearResults();say(invalid);return;}
 controller=new AbortController();const active=controller;loading=true;comparisonController.hide();downloads(true);if(!keepTabFocus)plotTabs.setBusy(true);$('panels').setAttribute('aria-busy','true');say('Finding genes and cell-specific evidence…');
 try{
  await metadataReady;
  if(active.signal.aborted)return;
  selectedSpecies=new Set(plants.filter(p=>!p.reference_only&&!excludedSpecies.has(p.species)).map(p=>p.species));
  const availability=prepared?await localQuery(active.signal):await api('availability',selection(),active.signal);
  if(active.signal.aborted)return;
  availableViews=availability.views.map((v:ViewOption)=>({...v,plots:v.plots.filter(p=>implementedPlots.has(p.id))})).filter((v:ViewOption)=>v.plots.length);
  plantOptions=(availability.plant_options||[]).map((v:(typeof plantOptions)[number])=>({...v,plots:v.plots.filter(p=>implementedPlots.has(p.id))}));

  const choices=availableViews.find(v=>v.id===evidenceClass)?.plots||[];
  const recoverable=plantOptions.find(v=>v.id===evidenceClass)?.plots||[];
  if(choices.length===1&&choices[0].id==='homologs'){
   // Keep a route back to the expression filters when they hide every measurement.
   choices.push({id:'',label:'Expression plots'});
   if(!newQuery&&viewMode!=='homologs')viewMode='';
  }
  if(!choices.some(p=>p.id===viewMode)&&(newQuery||!recoverable.some(p=>p.id===viewMode)))viewMode=choices.find(p=>p.id===rememberedPlots.get(evidenceClass))?.id||choices.find(p=>p.id==='dots')?.id||choices[0]?.id||recoverable.find(p=>p.id===viewMode)?.id||recoverable[0]?.id||'';
  updatePlotControls();
  const next:Evidence=availability.selected_view===evidenceClass&&availability.evidence?availability.evidence:await api('evidence',selection(),active.signal);
  const unresolved=next.results.filter(r=>r.status==='unknown');let cursor=0;await Promise.all(Array.from({length:Math.min(4,unresolved.length)},async()=>{while(cursor<unresolved.length){const r=unresolved[cursor++];try{const candidates=await findGenes(r.input,releaseId,12,mappingRelease);if(candidates.length){r.status='ambiguous';r.candidates=candidates;}}catch{/* Exact identifiers remain available if optional suggestions fail. */}}}));
  const absolute=availability.selected_view===evidenceClass&&availability.measurements?{measurements:availability.measurements}:await api('measurements',selection(),active.signal);if(active.signal.aborted)return;data=next;contextMeasurements=absolute.measurements;plotSupport=availability.plot_support||{};filterOptions=availability.filter_options||{};hasPlotSupport=availability.plot_support!==undefined;
  applyCanonicalQueryIds(next.results);
  const chosen=new Map(submittedTokens.flatMap(t=>t.matchedSymbol?[[t.selection,t.matchedSymbol] as const]:[]));
  maizeNames=plotLabelRevision?maizeQueryNames(next.results.filter(r=>r.status==='resolved'),chosen):new Map();
  downloadCsv=visibleCsv(next.results,contextMeasurements,speciesName,datasetLabel,id=>datasets.find(d=>d.dataset_id===id)?.test_rule);
  comparison=availability.comparison;
  buildControls();
  document.documentElement.classList.remove('custom-query');$('results').hidden=false;render();
  const requests=(rs:Result[])=>rs.filter(r=>!r.annotation_match).reduce((n,r)=>n+(r.lookup_provenance?.length||1),0);
  const recordCount = next.results.reduce((count, result) => count + result.points.length, contextMeasurements.length);
  const warning=selectionWarning?selectionWarning+' ':'';
  selectionWarning='';
  say(`${warning}${requests(next.results.filter(r=>r.status==='resolved'))} of ${requests(next.results)} requests resolved · ${recordCount} ${recordCount === 1 ? 'record' : 'records'} found${!renderedRecords().length?' · No displayable evidence for this selection.':''}${next.staging?' · DEVELOPMENT STAGING: orthology not yet complete':''}`);
 }catch(error){if(!active.signal.aborted){$('results').hidden=true;clearResults();say('Evidence refresh failed: '+(error as Error).message+'. Retry the search.');}}
 finally{if(!active.signal.aborted){loading=false;$('panels').removeAttribute('aria-busy');downloads(!data);plotTabs.setBusy(false);$<HTMLButtonElement>('download-figure').disabled=!$('panels').querySelector('.panel > svg');$<HTMLButtonElement>('download-csv').disabled=!data || !downloadCsv;}}
}
function clearResults(){
 loading=false;data=null;downloadCsv='';contextMeasurements=[];comparison=undefined;
 plantOptions=[];availableViews=[];filterOptions={};displayedSpecies.clear();canonicalQueryIds.clear();
 updatePlotControls();buildControls();render();document.querySelector('.legend')?.replaceChildren();
 $('view-heading').textContent='';$('panels').removeAttribute('aria-busy');
 plotTabs.setBusy(false);downloads(true);
}
function updatePlotControls(){
 plotTabs.show(availableViews.find(v=>v.id===evidenceClass)?.plots||[],viewMode);
 $('abundance-uncertainty-note').hidden=viewMode!=='abundance_dots';
}
function expressionComparisonControls(){
 const canAddFamily=!!comparison?.canAddFamily,canCompare=!!comparison?.groups.length;
 if(!canAddFamily)expressionFilters.overlay=false;
 if(!comparison?.selected)expressionFilters.similar=false;
 const showSimilarDetails=Boolean(comparison && expressionFilters.similar);
 if(showSimilarDetails && comparison!.selected)expressionFilters.similar_group=comparison!.selected;
 comparisonController.bind({
  showAll:canAddFamily,
  showSimilar:canCompare,
  allChecked:expressionFilters.overlay,
  similarChecked:expressionFilters.similar,
  groups:showSimilarDetails?comparison!.groups.map(g=>({id:g.id,label:g.label})):undefined,
  selectedGroup:showSimilarDetails?comparison!.selected:undefined,
  onAllChange:checked=>{expressionFilters.overlay=checked;void load();},
  onSimilarChange:checked=>{expressionFilters.similar=checked;void load();},
  onGroupChange:groupId=>{expressionFilters.similar_group=groupId;void load();},
 });
}
function downloads(disabled:boolean){for(const id of ['download-csv','download-figure'])$<HTMLButtonElement>(id).disabled=disabled;}
function buildControls(){
 const opened=new Set([...document.querySelectorAll<HTMLDetailsElement>('#controls details[data-key][open]')].map(d=>d.dataset.key));
 const focused=(document.activeElement as HTMLElement)?.dataset.selectionKey;
 const options=plantOptions.find(v=>v.id===evidenceClass);
 const filters=filterOptions[viewMode||lastExpressionPlot];
 const availableDatasets=new Set(filters?.dataset_ids??(data?datasets.map(d=>d.dataset_id):[]));
 // Retain selection preferences across queries and plots, but only check datasets with values.
 const datasetChecked=(id:string)=>availableDatasets.has(id)&&selectedDatasets.has(id);
 const eligible=new Set(options?.plots.find(p=>p.id===viewMode)?.species||renderedRecords().map(p=>p.species));
 const visible=plants.filter(p=>!p.reference_only&&eligible.has(p.species)).sort((a,b)=>a.name.localeCompare(b.name));
 const candidates=options?.genes||((data?.results||[]).flatMap(r=>r.genes.map(g=>({...g,query:r.input}))));
 let selectedPlantCount=0;
 const plantGroups=visible.map(plant=>{
  const id=plant.species;
  const genes=[...new Map(candidates.filter(g=>g.species===id && (!filters || filters.gene_ids.includes(g.gene_id))).map(g=>[g.gene_id,g])).values()];
  const isSelected=(gene:Gene)=>!excludedSpecies.has(id)&&!excludedLoci.has(gene.gene_id);
  const selectedCount=genes.filter(isSelected).length;
  if(!excludedSpecies.has(id)&&(!genes.length||selectedCount>0))selectedPlantCount++;
  const key='loci:'+id;
  return {
   key, selectionKey:key, heading:plant.name+(plant.common_name?' · '+plant.common_name:''), unit:'genes' as const,
   total:genes.length, selectedCount:()=>genes.filter(isSelected).length, open:opened.has(key),
   onBulk:(select:boolean)=>{
    if(select){excludedSpecies.delete(id);for(const g of genes)excludedLoci.delete(g.gene_id);}
    else excludedSpecies.add(id);
    buildControls();void load();
   },
   items:genes.map(g=>({
    checked:isSelected(g),
    label:`${g.query} · ${geneLabel(g,maizeNames.get(g.query)?.get(g.gene_id))}${g.relationship?' · '+g.relationship:''}`,
    names:{names:[g.query,...g.names||[],...maizeNames.get(g.query)?.get(g.gene_id)??[],g.refgen_v5_symbol??'',g.plot_code??'']},
    selectionKey:'locus:'+g.gene_id,
    onChange:(select:boolean)=>{
     if(select){
      if(excludedSpecies.delete(id))for(const member of genes)excludedLoci.add(member.gene_id);
      excludedLoci.delete(g.gene_id);
     }else excludedLoci.add(g.gene_id);
     buildControls();void load();
    },
   })),
  };
 });
 renderFilterAccordion($('species-options'),plantGroups,{
  emptyText:'No plants have displayable cell-specific evidence for this selection.',
  preserveScroll:true,
 });
 $('plant-selection-count').textContent=`${selectedPlantCount} out of ${visible.length} Plants selected`;
 $('dataset-selection-count').textContent=`${datasets.filter(d=>datasetChecked(d.dataset_id)).length} out of ${datasets.length} Datasets selected`;
 const datasetAccordion=datasetGroups.map(group=>{
  const entries=datasets.filter(d=>d.dataset_type===group.group_id);
  const members=entries.filter(d=>availableDatasets.has(d.dataset_id)).map(d=>d.dataset_id);
  const key='dataset:'+group.group_id;
  return {
   key, selectionKey:key, heading:assayHeading(group.group_id)??group.label, unit:'datasets' as const,
   total:entries.length, selectedCount:()=>members.filter(id=>selectedDatasets.has(id)).length,
   open:opened.has(key), bulkAlways:true,
   onBulk:(select:boolean)=>{editDatasets(bulkSelection(selectedDatasets,members,select));buildControls();void load();},
   items:entries.map(d=>{
    let after:HTMLElement|undefined;
    if(d.citation&&!d.dataset_id.startsWith('nix2026_ribaq_')){
     after=el('details');after.className='dataset-reference';after.append(el('summary','Reference and source'));appendReference(after,d);
    }
    return {
     checked:datasetChecked(d.dataset_id),
     disabled:!availableDatasets.has(d.dataset_id),
     title:availableDatasets.has(d.dataset_id)?undefined:'No values for the current query in this plot.',
     label:d.label+(d.publication_status==='preprint'?' · Preprint':'')+' · '+(species[d.species]?.name||d.species),
     selectionKey:'dataset:'+d.dataset_id,
     id:'dataset-'+d.dataset_id,
     after,
     onChange:(checked:boolean)=>{editDatasets(bulkSelection(selectedDatasets,[d.dataset_id],checked));buildControls();void load();},
    };
   }),
  };
 });
 renderFilterAccordion($('dataset-options'),datasetAccordion.filter(g=>g.items.length),{preserveScroll:true});
 if(focused)$('controls').querySelector<HTMLElement>(`[data-selection-key="${CSS.escape(focused)}"]`)?.focus({preventScroll:true});
}
function appendReference(parent:HTMLElement,d?:Dataset){
 if(!d)return;
 if(d.publication_status==='preprint')parent.append(el('p',`Preprint · version ${d.preprint_version||'unspecified'}${d.preprint_date?' · '+d.preprint_date:''}`));
 if(d.citation)parent.append(el('p',d.citation));
 if(d.citation_url&&/^https:\/\/doi\.org\/10\./.test(d.citation_url)){const a=el('a','Read source');a.href=d.citation_url;a.target='_blank';a.rel='noopener noreferrer';parent.append(a);}
 if(d.source_authority)parent.append(el('p',d.source_authority));
}

type PlotRow=Result & {comparisonFamily?:string;representative?:PlotGene;pointOrigins?:Map<string,string[]>};
function familyPlotRow(family:string,members:Result[]):PlotRow {
 const observations=familyObservations(members);
 const pointOrigins=new Map(observations.map(({point,loci})=>[point.observation_id,loci]));
 const candidate=comparison?.representative;
 const representative=candidate?.orthogroup_id===family?candidate:undefined;
 const gene=representative && members.find(r=>r.input===representative.gene_id)?.genes.find(g=>g.gene_id===representative.gene_id);
 const points=observations.map(entry=>entry.point);
 return {...members[0],input:family,comparisonFamily:family,representative:gene??representative,pointOrigins,points,
  summary:{mean:null,se:null,n:0,observation_ids:[]}};
}
function rowOrigins(row:PlotRow){
 return row.lookup_provenance?.map(r=>r.selection_id||r.requested_id)??[row.input];
}
function effectRowLabel(row:PlotRow,labelRight?:number){
 if(row.representative)return dotRowLabel([row.representative.gene_id],comparisonLocusName(row.representative),labelRight);
 const preset=landingToken(row);
 if(preset)return dotRowLabel([preset.selection],{lines:[preset.original],names:[preset.original]},labelRight);
 const {loci,annotation}=dotRowIdentity(row);
 return dotRowLabel(loci,annotation,labelRight);
}
const matchFields:Record<string,string>={
 id:'identifier',symbol:'symbol',alias:'alias',gene_name:'gene name',arabidopsis_agi:'A. thaliana AGI',
 arabidopsis_symbol:'A. thaliana symbol',arabidopsis_description:'A. thaliana description',
 swiss_prot_name:'Swiss-Prot name',mercator_family:'Mercator family',mercator_term:'Mercator term',
 literature_name:'literature name',assembly_description:'assembly description',orthology_name:'ortholog name',
};
function suggestionSource(source?:string|null){
 if(source==='RefGen_5')return 'maize';
 return source==='Weissmann 2021'?'Weissmann':source;
}
function suggestionButton(g:Gene){
 const button=el('button');button.type='button';button.dataset.selectionId=g.gene_id;
 const line=el('span');line.className='suggestion-fields';button.append(line);
 const symbol='symbol' in g?g.symbol:(g.names||[]).join(', ')||null;
 const fields=[
  {value:species[g.species]?.name||g.species,title:'Species'},
  {value:g.gene_id,title:'Identifier'},
  {value:symbol,title:['Symbol',suggestionSource(g.symbol_source)].filter(Boolean).join(' · '),gene:true},
  {value:g.gene_name,title:['Gene name',suggestionSource(g.gene_name_source)].filter(Boolean).join(' · ')},
  {value:g.swiss_prot_name,title:'Swiss-Prot name'},
  {value:g.mercator_family,title:'Mercator family'},
 ];
 for(const field of fields){
  const value=field.value?.trim();if(!value)continue;
  if(line.childNodes.length)line.append(' · ');
  const part=el('span',value,field.gene?{names:[value]}:undefined);
  part.title=field.title;line.append(part);
 }
 if(g.match_term && g.match_field && g.match_field!=='id'){
  const field=matchFields[g.match_field]||'name';
  const source=suggestionSource(g.match_source);
  const native=['symbol','gene_name','alias','literature_name'].includes(g.match_field);
  const reason=native&&source?source+' '+field:field;
  const visible=fields.some(f=>f.value===g.match_term);
  button.append(el('small','Matched '+reason+(visible?'':' · '+g.match_term)));
 }else if(!g.match_field && g.match_source && g.match_term){
  button.append(el('small',g.match_source+' · '+g.match_term));
 }else if(!('symbol' in g) && g.description){
  button.append(el('small',g.description));
 }
 return button;
}
function suggestionGroups(box:HTMLElement,genes:Gene[],choose:(gene:Gene)=>void){
 const groups=new Map<string|null,Gene[]>();
 for(const gene of genes){
  const family=gene.orthogroup_id??null;
  const members=groups.get(family);
  if(members)members.push(gene);else groups.set(family,[gene]);
 }
 for(const [family,members] of groups){
  let container=box;
  if(genes.length>1 && (family || groups.size>1)){
   const section=el('fieldset');section.className='suggestion-group';
   const legend=el('legend');
   const heading=family?(members.length>1?members[0].gene_id+' orthogroup':'Individual match'):'No recorded orthogroup';
   legend.append(el('span',heading));
   if(family){
    const id=el('span',family);id.className='suggestion-family-id';
    legend.append(' · ',id);
   }
   section.append(legend);box.append(section);container=section;
  }
  for(const g of members){
   const button=suggestionButton(g);button.onclick=()=>choose(g);container.append(button);
  }
 }
}
function effectCard(point:Point,identity:LocusLabel,scientificP=false){
 const dataset=datasets.find(d=>d.dataset_id===point.dataset_id);
 const lines=observationCard(point,identity,datasetLabel(point.dataset_id),dataset?.abundance_unit,{scientificP});
 if(point.dataset_id.startsWith('nix2026_ribaq_'))lines.push('Measured in Setaria viridis');
 const relationship=point.family_relationship;
 return relationship?[...lines,'Family overlay · '+relationship]:lines;
}
const compactStats=matchMedia('(max-width:600px)');
compactStats.addEventListener('change',()=>{if(data && !loading && viewMode==='dots')render();});
function testText(p:number|null,detail=false){
 if(p===null)return 'p unavailable';
 const value=probabilityText(p,detail);
 return value.startsWith('<')?'p '+value:'p = '+value;
}
function statisticCard(title:string,tests:DatasetTests){
 const lines=[title];
 const layers=[['All data',tests.all] as const,...tests.assays.map(({type,test})=>[assayHeading(type)??type,test] as const)];
 for(const [label,stat] of layers){
  const count=stat.n+' '+(stat.n===1?'dataset':'datasets');
  if(!stat.n){lines.push(label+' · No contributing datasets');continue;}
  const sensitivity=stat===tests.all?' · '+tests.grouped.n+' study groups · grouped '+testText(tests.grouped.p,true):'';
  lines.push(label+' · '+count+' · Mean '+effectText(stat.mean)+' · '+testText(stat.p,true)+sensitivity);
 }
 return lines;
}
function summaryCard(result:Result,tests?:DatasetTests){
 const {mean,se,n}=result.summary;
 const stats=result.summary.tests??tests;
 return [
  result.input+' · Average',
  `Mean ${EFFECT_LABEL}: ${effectText(mean)}`,
  se===null?'SE not reported':(result.evidence_policy==='december-8020'?'SE across datasets: ':'SE across visible observations: ')+effectText(se),
  result.evidence_policy==='december-8020'?`${n} datasets, weighted equally`:`${n} visible observations, weighted equally`,
  ...(stats?['Dataset test · '+testText(stats.all.p,true)]:[]),
 ];
}
function pointShape(p:Pick<Point,'species'|'effect_semantics'|'dataset_type'>,x:number,y:number){
 const st=styleFor(p.species);return markerNode(st,x,y,p.effect_semantics==='marker'||p.dataset_type==='single_cell_rna'?'white':st.color);
}
function renderedRecords():Record<string,any>[]{
 if(!data||!viewMode)return [];
 const support=plotSupport[viewMode];
 if(hasPlotSupport&&!support)return [];
 const abundance=viewMode==='abundance_dots';
 const rows:Record<string,any>[]=abundance?contextMeasurements:data.results.flatMap(r=>r.points);
 const ids=support?new Set(abundance?support.measurement_ids:support.observation_ids):null;
 return rows.filter(p=>(!ids||ids.has(abundance?p.measurement_id:p.observation_id))
   && (abundance||p.effect_display_eligible!==false) && usableValue(abundance?p.value:p.effect,p.status));
}
function usesCellLegend(){return ['abundance_dots','heatmap'].includes(viewMode);}
function speciesLegend(){
 const legend=document.querySelector<HTMLElement>('.legend')!;legend.replaceChildren();legend.setAttribute('aria-label','Plot legend');
 for(const plant of plants.filter(p=>displayedSpecies.has(p.species))){
  const st=styleFor(plant.species),label=el('span'),symbol=svg('svg',{width:20,height:20,viewBox:'0 0 20 20','aria-hidden':'true'});
  symbol.append(markerNode(st,10,10));label.dataset.species=plant.species;label.append(symbol);appendScientific(label,st.label);legend.append(label);
 }
 if(usesCellLegend())for(const {label,colour} of cellMarkers){
  const item=el('span');item.append(markerIcon(svg('circle',{cx:9,cy:9,r:4,fill:colour})),label);legend.append(item);
 }
 if(viewMode==='dots'&&evidenceClass==='direct_M_BS'&&data?.results.some(r=>r.summary.mean!==null)){
  const item=el('span'),symbol=svg('svg',{width:20,height:20,viewBox:'0 0 20 20','aria-hidden':'true'});
  item.className='mean-key';
  symbol.append(svg('path',{d:'M 10 4 L 16 10 L 10 16 L 4 10 Z',fill:'currentColor',stroke:'currentColor','stroke-width':1.5}));
  item.append(symbol,document.createTextNode('Average'));legend.append(item);
 }
 if(viewMode==='dots'&&renderedRecords().some(p=>p.effect_semantics==='marker'||p.dataset_type==='single_cell_rna')){
  const item=el('span'),symbol=markerIcon(svg('circle',{cx:9,cy:9,r:5,fill:'white',stroke:'currentColor','stroke-width':1.5}));
  item.append(symbol,document.createTextNode('Single-cell RNA-seq'));legend.append(item);
 }
}
let closeHomologs: (() => void) | undefined;
function render(){
 drawResults();
 $<HTMLButtonElement>('download-figure').disabled=!$('panels').querySelector('.panel > svg');
 $('figure-formats').hidden=true;$('download-figure').setAttribute('aria-expanded','false');
}
function drawResults(){
 closeHomologs?.();closeHomologs=undefined;
 closeTooltip();const panels=$('panels');panels.replaceChildren();$('resolution').replaceChildren();$('evidence-body').replaceChildren();
 const homologs=viewMode==='homologs';
 if(!homologs)expressionComparisonControls();
 $('controls').classList.toggle('homolog-controls',homologs);
 $('species-options').hidden=homologs;
 $('plant-selection-count').hidden=homologs;
 $('homolog-options').hidden=!homologs;
 $('homolog-selection-count').hidden=!homologs;
 document.querySelector<HTMLElement>('.evidence-table')!.hidden=viewMode!=='dots';
 if(!data)return;
 const resolved=data.results.filter(r=>r.status==='resolved');
 for(const r of data.results.filter(r=>r.status!=='resolved')){
  const topic=/^Zm00001eb/i.test(r.input)?(identifiers.length>1?'Input '+(identifiers.indexOf(r.input)+1):''):r.input;
  const note=el('div',(topic?topic+': ':'')+(r.status==='ambiguous'?(topic?'choose a locus':'Choose a locus'):r.status==='reference_only'?'No WIMP data for this gene':r.status)+'. ');note.className='resolution';
  if(r.status==='reference_only')note.append(el('span',r.candidates?.[0]?.description||''));
  if(r.status!=='reference_only')suggestionGroups(note,r.candidates||[],g=>{
   draftTokens=submittedTokens.map(t=>t.selection===r.input?chosenToken(g,t.original):t);
   searchInput.value=draftTokens.map(tokenText).join(', ');
   void submitSearch(draftTokens);
  });
  $('resolution').append(note);
 }
 if(viewMode==='homologs'){
  $('view-heading').textContent='Homologs';document.querySelector('.legend')?.replaceChildren();
  const queries=resolved.filter(r=>!r.annotation_match).flatMap(r=>{
   const seed=r.genes.find(g=>g.gene_id===r.input)||r.genes.find(g=>g.species==='Zm'&&g.relationship==='query / curated locus')||r.genes.find(g=>g.relationship==='query / curated locus')||r.genes[0];
   const groupId=seed?.orthogroup_id??(r.evolutionary_groups?.length===1?r.evolutionary_groups[0].split(':').pop():undefined);
   return seed?[{name:landingToken(r)?.original??r.input,gene:seed.gene_id,genes:r.genes,maizeNames:maizeNames.get(r.input),groupId,comparisons:r.homolog_groups}]:[];
  });
  closeHomologs=homologWorkspace(panels,queries,releaseId);
  return;
 }
 const records=renderedRecords();displayedSpecies=new Set(records.map(p=>p.species));speciesLegend();
 const allowed=new Set(records.map(p=>String(p.measurement_id||p.observation_id)));
 const catalogueGenes=new Map(resolved.flatMap(r=>r.genes).map(g=>[g.gene_id,g]));
 const sourcesByObservation=new Map(contextMeasurements.filter(m=>m.observation_id && m.source_loci).map(m=>[m.observation_id,m.source_loci]));
 function effectIdentity(point:Point,origins:string[]){
  return measuredPlotIdentity({...point,requested_identifiers:origins},catalogueGenes,maizeNames,sourcesByObservation.get(point.observation_id));
 }
 const matchedMeasurements=contextMeasurements.filter(m=>allowed.has(m.measurement_id));
 const drawingResults=resolved.map(r=>({...r,points:r.points.filter(p=>allowed.has(p.observation_id))}));
 $('view-heading').textContent=scientificText(registry.find(p=>p.id===viewMode)?.label||'Cell-type enrichment');

 for(const notice of data.experiment_notices||[]){const note=el('p',notice.message);note.className='resolution experiment-notice';note.dataset.experiment=notice.experiment_family;$('resolution').append(note);}
 for(const r of resolved)if(r.mapping_caveat){const caveat=el('p',`${r.input}: ${r.mapping_caveat}`);caveat.className='resolution';$('resolution').append(caveat);}
 const finite=records.filter(p=>typeof p.effect==='number'&&Number.isFinite(p.effect)).map(p=>Math.abs(p.effect));
 const limit=Math.ceil(Math.max(7,...finite)/2)*2;
 const effectRows=drawingResults.filter(row=>row.points.length);
 const primary=effectRows.filter(r=>!r.annotation_match);
 const compared=new Map<string,Result[]>();
 for(const row of drawingResults){
  const family=row.annotation_match?.orthogroup_id;
  if(family){const members=compared.get(family)||[];members.push(row);compared.set(family,members);}
 }
 if(records.length && viewMode==='heatmap'){
  makeHeatmap(primary,compared);
 }else if(records.length && viewMode==='dots'){
  const groups:PlotRow[][]=Array.from({length:Math.ceil(primary.length/8)},(_,i)=>primary.slice(i*8,i*8+8));
  for(const [family,members] of compared)if(members.some(r=>r.points.length))groups.push([familyPlotRow(family,members)]);
  for(const rows of groups){
   makePanel(rows,limit);
  }
 }
 if(viewMode==='dots'){
  for(const [gene,locus,plant,value,dataset] of values()){
   const row=el('tr');
   row.append(el('td',gene,{names:[gene],protein:datasets.find(d=>d.label===dataset)?.dataset_type==='protein'}));
   for(const text of [locus,plant,effectText(value),dataset])row.append(el('td',text));
   $('evidence-body').append(row);
  }
 }
 if(viewMode==='abundance_dots')measurementPlots(panels,matchedMeasurements,datasetLabel,styleFor,abundanceHeading,catalogueGenes,maizeNames,abundanceObservations(resolved));
 if(!records.length){
  const notice=el('p','No displayable evidence for this selection.');
  if(['dots','heatmap'].includes(viewMode) && availableViews.find(v=>v.id===evidenceClass)?.plots.some(p=>p.id==='abundance_dots') && contextMeasurements.some(m=>usableValue(m.value,m.status))){
   const button=el('button','View abundances');button.type='button';
   button.onclick=()=>$<HTMLButtonElement>('plot-tab-abundance_dots').click();
   notice.append(' ',button);
  }
  panels.append(notice);
 }

 function makeHeatmap(queries:PlotRow[],families?:ReadonlyMap<string,Result[]>){
  const familyRows=Array.from(families??[],([id,members])=>familyPlotRow(id,members));
  const rows=[...queries,...familyRows].map(r=>({...r,label:effectRowLabel(r),family:families?r.comparisonFamily:undefined}));
  const active=plants.filter(p=>displayedSpecies.has(p.species));const col=150,left=130,top=70,cellHeight=22,cellStep=24;
  const assayOf=(p:Point)=>p.effect_semantics==='marker'?'single_cell_markers':datasets.find(d=>d.dataset_id===p.dataset_id)?.dataset_type||'unknown';
  const assays=[...new Set(rows.flatMap(r=>r.points).map(assayOf))];
  const rightAssays=['single_cell_rna','protein','single_cell_markers','ribo_seq'];
  const columnAssays=[assays.filter(a=>!rightAssays.includes(a)),rightAssays.filter(a=>assays.includes(a))].filter(a=>a.length);
  if(!columnAssays.length)return;
  const group=el('div');group.className='heatmap-group';group.dataset.columns=String(columnAssays.length);
  for(const assays of columnAssays){
   const column=el('div');column.className='heatmap-column';group.append(column);
   for(const assay of assays){
   const section=el('section');section.className='panel';
   const heading=el('p');
   heading.append(el('strong',assayHeading(assay)||datasetGroups.find(g=>g.group_id===assay)?.label||assay));
   const comparisonFamily=queries[0]?.comparisonFamily;
   if(comparisonFamily){section.dataset.orthogroup=comparisonFamily;heading.append(' · '+comparisonFamily);}
   section.append(heading);
   const assayRows=rows.filter(row=>row.points.some(p=>assayOf(p)===assay));
   const subheaders=assayRows.map((r,i)=>r.family!==assayRows[i-1]?.family?r.family:undefined);
   const subheaderHeight=30;
   const cells=assayRows.map(row=>active.map(plant=>datasetPoints(row.points.filter(p=>p.species===plant.species&&assayOf(p)===assay))));
   const heights=cells.map((columns,i)=>Math.max(assayRows[i].label.height,Math.max(1,...columns.map(points=>points.length))*cellStep+10));
   const width=left+active.length*col-dotViewBoxLeft,height=top+heights.reduce((a,b)=>a+b,0)+subheaders.filter(Boolean).length*subheaderHeight+20;
   const graph=svg('svg',{viewBox:`${dotViewBoxLeft} 0 ${width} ${height}`,role:'group','aria-label':assay+' individual-observation heatmap'});
   graph.append(svg('rect',{x:dotViewBoxLeft,width,height,fill:'white'}));
   active.forEach((p,j)=>{graph.append(markerNode(styleFor(p.species),left+j*col+8,31,assay==='single_cell_markers'?'white':styleFor(p.species).color,4));graph.append(svg('text',{x:left+j*col+20,y:35,fill:'#222','font-size':12},p.name));});
   let y=top;
   let sectionBody:SVGElement=graph;
   for(const [i,r] of assayRows.entries()){
    const family=subheaders[i];
    if(family){
     const title='Orthofamily: '+family;
     sectionBody=svg('g',{role:'group','aria-label':title,'data-orthogroup':family});
     sectionBody.append(svg('text',{class:'orthofamily-heading',x:dotViewBoxLeft+8,y:y+20,fill:'#294237','font-size':14,'font-weight':600},title));
     graph.append(sectionBody);y+=subheaderHeight;
    }
    const row=svg('g',{class:'heatmap-row',role:'group','aria-label':r.representative?.gene_id??r.input});
    sectionBody.append(row);
    r.label.draw(row,y+r.label.height/2);
    for(const [j,plant] of active.entries()){
     const points=cells[i][j];
     const ordered=points.map(p=>p.effect).sort((a,b)=>a-b), middle=Math.floor(ordered.length/2);
     const median=ordered.length?(ordered.length%2?ordered[middle]:(ordered[middle-1]+ordered[middle])/2):0;
     points.sort((a,b)=>median>0?b.effect-a.effect:a.effect-b.effect);
     (points.length?points:[null]).forEach((p,k)=>{
      const cellY=y+k*cellStep;
      const cell=svg('g',{'class':p?'heat-cell':'heat-unavailable','data-species':plant.species});
      if(p){
       const origins=r.pointOrigins?.get(p.observation_id);
       const identity=effectIdentity(p,origins??rowOrigins(r));
       cell.dataset.query=origins?.[0]??r.input;cell.dataset.observation=p.observation_id;
       cell.setAttribute('tabindex','0');cell.setAttribute('role','button');
       cell.setAttribute('aria-label',scientificText(`${identity.lines.join('; ')}, ${plant.name}, ${datasetLabel(p.dataset_id)}, effect ${effectText(p.effect)}`));
       bindTooltip(cell,()=>effectCard(p,identity),{names:identity.names,protein:datasets.find(d=>d.dataset_id===p.dataset_id)?.dataset_type==='protein'});
      }else{
       cell.setAttribute('role','img');cell.setAttribute('aria-label',plant.name+', unavailable');
      }
      cell.append(svg('rect',{x:left+j*col,y:cellY,width:col-4,height:cellHeight,fill:p?heatmapColour(p.effect):'#eee',stroke:'#637c6d'}));
      cell.append(svg('text',{x:left+j*col+5,y:cellY+15,fill:p?'#172d24':'#444','font-size':11},p?effectText(p.effect):'Unavailable'));
      row.append(cell);
     });
    }
    y+=heights[i];
   }
   section.append(graph);column.append(section);
   }
  }
  $('panels').append(group);
 }
 function makePanel(rows:PlotRow[],extent:number){
  const section=el('section');section.className='panel';
  if(rows[0].comparisonFamily){section.dataset.orthogroup=rows[0].comparisonFamily;section.append(el('p',comparison?.plotHeading??('Orthofamily: '+rows[0].comparisonFamily)));}
  // Extend the label gutter to the left so the effect scale and point offsets stay exact.
  const statistics=rows.map(r=>{
   if(viewMode!=='dots')return undefined;
   if(r.summary.tests)return r.summary.tests;
   if(r.evidence_policy==='december-8020'){
    const contributors=new Set(r.summary.observation_ids);
    return datasetTests(decemberDatasetMeans(r.comparisonFamily?r.points:r.points.filter(p=>contributors.has(p.observation_id)),id=>catalogueGenes.get(id)?.species));
   }
   return r.summary.tests;
  });
  const showStats=statistics.some(Boolean);
  const statsAvailable=showStats || (viewMode==='dots' && data!.results.some(r=>!r.annotation_match && r.summary.tests));
  const stacked=statsAvailable && compactStats.matches;
  const w=stacked?Math.max(240,panels.clientWidth):760;
  const minX=stacked?0:dotViewBoxLeft,left=stacked?Math.max(105,Math.min(144,Math.round(w*.34)+6)):130;
  const right=stacked?12:20,top=38,bottom=55;
  const frameWidth=w-minX+(statsAvailable && !stacked?94:0);
  if(statsAvailable)section.classList.add('statistics-panel');
  const labels=rows.map(row=>effectRowLabel(row,stacked?left-8:undefined));
  const x=(v:number)=>left+(v+extent)/(2*extent)*(w-left-right),zero=x(0);
  const hasDiamond=viewMode==='dots' && evidenceClass==='direct_M_BS';
  const layouts=rows.map(r=>positionDots(r.points,x,hasDiamond && r.summary.mean!==null?x(r.summary.mean):null));
  const heights=layouts.map((layout,i)=>Math.max(70,layout.height,labels[i].height+(showStats && stacked?32:0)));
  const h=top+heights.reduce((sum,height)=>sum+height,0)+bottom;
  const graph=svg('svg',{viewBox:`${minX} 0 ${frameWidth} ${h}`,role:'group','aria-label':`Dot plot for ${rows.flatMap(r=>r.comparisonFamily?[r.comparisonFamily]:originalQueries(r)).join(', ')}`});
  graph.append(svg('rect',{x:minX,width:frameWidth,height:h,fill:'white'}));
  graph.append(svg('text',{x:stacked?left:x(-extent/2),y:22,'text-anchor':stacked?'start':'middle',fill:'#222','font-family':'Arial, sans-serif','font-size':stacked && w-left-right<185?10.5:stacked?12:16},evidenceClass==='direct_M_BS'?'Mesophyll (−)':'Negative source effect'));
  graph.append(svg('text',{x:stacked?w-right:x(extent/2),y:22,'text-anchor':stacked?'end':'middle',fill:'#222','font-family':'Arial, sans-serif','font-size':stacked && w-left-right<185?10.5:stacked?12:16},evidenceClass==='direct_M_BS'?'Bundle sheath (+)':'Positive source effect'));
  if(showStats)graph.append(svg('text',{x:stacked?left-8:w+2,y:22,'text-anchor':stacked?'end':'start',fill:'#294237','font-family':'Arial, sans-serif','font-size':14,'font-weight':600},rows.every(r=>r.comparisonFamily)?'p (similar)':'p (all data)'));
  let y=top;
  rows.forEach((r,i)=>{
   const rowHeight=heights[i],mid=y+rowHeight/2;
   graph.append(svg('rect',{x:left,y,width:w-left-right,height:rowHeight,fill:'#f7f7f7',stroke:'#333','stroke-width':.8}));
   labels[i].draw(graph,showStats && stacked?mid-16:mid);
   const {marks}=layouts[i];
   for(const {point:p,x:px,dy} of marks){
    const origins=r.pointOrigins?.get(p.observation_id);
    const identity=effectIdentity(p,origins??rowOrigins(r));
    const shape=pointShape(p,px,mid+dy);shape.classList.add('point');shape.setAttribute('tabindex','0');shape.setAttribute('role','button');shape.setAttribute('data-query',origins?.[0]??r.input);shape.setAttribute('data-observation',p.observation_id);shape.setAttribute('data-category',styleFor(p.species).key);shape.setAttribute('data-dataset',p.dataset_id);shape.setAttribute('data-species',p.species);shape.setAttribute('data-count','1');shape.setAttribute('data-effect',String(p.effect));shape.setAttribute('data-se','');shape.setAttribute('aria-label',scientificText(`${identity.lines.join('; ')}, ${species[p.species].name}, ${datasetLabel(p.dataset_id)}, effect ${effectText(p.effect)}${p.cluster?', single-cell context: '+p.cluster:''}`));
    shape.setAttribute('data-contributes-to-summary',String(p.contributes_to_summary));
    bindTooltip(shape,()=>effectCard(p,identity,viewMode==='dots'),{names:identity.names,protein:datasets.find(d=>d.dataset_id===p.dataset_id)?.dataset_type==='protein'});graph.append(shape);
   }
   const tests=statistics[i];
   if(hasDiamond&&r.summary.mean!==null){const mean=r.summary.mean,se=r.summary.se;const group=svg('g',{tabindex:0,role:'button','class':'summary-point','data-mean':mean,'data-se':se??'','data-n':r.summary.n,'aria-label':`${r.input}: mean ${effectText(mean)}, ${se===null?'SE not reported':'SE ' + effectText(se)}, ${r.summary.n} ${r.evidence_policy==='december-8020'?'datasets':'observations'}. Show summary details`});
    const mx=x(mean);group.append(svg('path',{d:`M ${mx} ${mid-8} L ${mx+8} ${mid} L ${mx} ${mid+8} L ${mx-8} ${mid} Z`,fill:'#111'}));
    bindTooltip(group,()=>summaryCard(r,tests),{names:[r.input]});graph.append(group);
   }
   if(showStats && tests){
    const {p,n}=tests.all,label=r.comparisonFamily?'Orthofamily: '+r.comparisonFamily:
     r.input+(r.points.some(p=>p.family_overlay)?' · Query and direct orthologs':'');
    const text=p===null?'—':probabilityText(p);
    const cell=svg('g',{class:'p-value',tabindex:0,role:'button','data-query':r.input,'data-p':p??'','data-n':n,
     'data-mean':tests.all.mean??'','data-se':tests.all.se??'','data-datasets':JSON.stringify(tests.dataset_ids),
     'data-observations':JSON.stringify(tests.observation_ids),
     'aria-label':label+' · '+testText(p)+'. Show statistics','font-family':'Arial, sans-serif'});
    const px=stacked?left-8:w+2, py=stacked?mid+labels[i].height/2-4:mid+5, anchor=stacked?'end':'start';
    cell.append(svg('rect',{x:stacked?2:px-4,y:py-14,width:stacked?px:90,height:34,fill:'transparent'}));
    cell.append(svg('text',{x:px,y:py,'text-anchor':anchor,'font-size':14,'font-weight':p!==null && p<0.05?700:400,fill:'#213a2d'},text));
    bindTooltip(cell,()=>{
     const lines=statisticCard(r.comparisonFamily?label:r.input,tests);
     if(!r.comparisonFamily && r.points.some(p=>p.family_overlay)){
      const expanded=datasetTests(decemberDatasetMeans(r.points,id=>catalogueGenes.get(id)?.species));
      lines.push(...statisticCard('Including homologs',expanded));
     }
     return lines;
    });graph.append(cell);
   }
   y+=rowHeight;
  });
  graph.append(svg('line',{x1:zero,x2:zero,y1:top,y2:h-bottom,stroke:'#333','stroke-dasharray':'2 5'}));
  const step=extent>16?Math.ceil(extent/4):2;
  for(let tick=-Math.floor(extent/step)*step;tick<=extent;tick+=step){const px=x(tick);graph.append(svg('line',{x1:px,x2:px,y1:h-bottom,y2:h-bottom+5,stroke:'#333'}));graph.append(svg('text',{x:px,y:h-bottom+23,'text-anchor':'middle',fill:'#222','font-family':'Arial, sans-serif','font-size':13},decimalText(tick)));}
  graph.append(svg('text',{x:(left+w-right)/2,y:h-5,'text-anchor':'middle',fill:'#222','font-family':'Arial, sans-serif','font-size':15},EFFECT_LABEL));
  section.append(graph);panels.append(section);
 }
}
function wrapLegend(label:string){
 const lines:string[]=[];let line='';
 for(const word of label.split(/\s+/)){for(let part=word;part;){const segment=part.slice(0,24);part=part.slice(24);if(line&&line.length+segment.length+1>24){lines.push(line);line='';}line+=(line?' ':'')+segment;if(part){lines.push(line);line='';}}}
 if(line)lines.push(line);return lines;
}
function figureLegend(width:number){
 const group=svg('g',{class:'figure-legend',role:'group','aria-label':'Plot legend','font-family':'Arial, sans-serif','font-size':12});
 let x=20,y=40,rowHeight=0;
 for(const item of document.querySelectorAll<HTMLElement>('.legend > span')){
  const labelText=item.textContent!.trim();
  const lines=wrapLegend(labelText);
  const icon=item.querySelector('svg')!.cloneNode(true) as SVGSVGElement;
  const labelX=Number(icon.getAttribute('width'))+5;
  const itemWidth=labelX+Math.max(...lines.map(line=>measureTextWidth(line,12)));
  if(x>20 && x+itemWidth>width-20){x=20;y+=rowHeight+8;rowHeight=0;}
  const colour=getComputedStyle(item).color;
  const key=svg('g',{transform:`translate(${x} ${y})`,color:colour,fill:colour});
  if(item.dataset.species){key.classList.add('species-legend');key.setAttribute('data-species',item.dataset.species);}
  const label=svg('text',{x:labelX,y:14});
  let offset=0;
  lines.forEach((line,i)=>{
   const space=labelText[offset]===' '?' ':'';
   label.append(svg('tspan',{x:labelX,dy:i?14:0},space+line));
   offset+=space.length+line.length;
  });
  key.append(icon,label);group.append(key);
  x+=itemWidth+20;rowHeight=Math.max(rowHeight,Number(icon.getAttribute('height')),lines.length*14);
 }
 return {group,bottom:y+rowHeight};
}
function save(blob:Blob,name:string){downloadBlob(blob,name,10000);}
const searchInput=$<HTMLTextAreaElement>('identifiers');let suggestionTimer:ReturnType<typeof setTimeout>,suggestionVersion=0;
const linkedGenes=new URLSearchParams(location.search).get('genes');
if(linkedGenes!==null)searchInput.value=linkedGenes;
draftTokens=readTokens(splitQueries(searchInput.value),linkedGenes===null
 ?landingGenes.map(({label,gene_id})=>({selection:gene_id,original:label,preset:true}))
 :[]);
function activeTerm(){const text=searchInput.value,pos=searchInput.selectionStart;let start=pos,end=pos;while(start>0&&!/[,\n\r]/.test(text[start-1]))start--;while(end<text.length&&!/[,\n\r]/.test(text[end]))end++;return {start,end,term:text.slice(start,end).trim()};}
function clearSuggestions(){suggestionVersion++;clearTimeout(suggestionTimer);$('gene-suggestions').replaceChildren();}
searchInput.addEventListener('beforeinput',()=>{
 const {selectionStart:start,selectionEnd:end}=searchInput;
 if(start===end)return;
 // Replacing a chosen ID, even with the same spelling, starts a new query for that token.
 const parts=[...searchInput.value.matchAll(/[^,\n\r]+/g)].filter(m=>m[0].trim());
 draftTokens=draftTokens.map((token,i)=>{
  const part=parts[i];
  return part && part.index!<end && part.index!+part[0].length>start?{selection:tokenText(token),original:tokenText(token)}:token;
 });
});
searchInput.addEventListener('input',()=>{
 clearUpload();
 draftTokens=readTokens(splitQueries(searchInput.value),draftTokens);
 clearSuggestions();const version=suggestionVersion;
 suggestionTimer=setTimeout(async()=>{
  const {start,end,term}=activeTerm();if(term.length<2)return;
  try{
   await metadataReady;
   if(version!==suggestionVersion)return;
   const genes=await findGenes(term,releaseId,12,mappingRelease);if(version!==suggestionVersion)return;
   if(!genes.length)return;const box=$('gene-suggestions');box.append(el('p','Suggested loci — choose one, or explore a curated name directly:'));
   suggestionGroups(box,genes,g=>{
    clearUpload();
    const index=splitQueries(searchInput.value.slice(0,start)).length;
    draftTokens=readTokens(splitQueries(searchInput.value),draftTokens);
    draftTokens[index]=chosenToken(g,draftTokens[index]?.original||term);
    searchInput.value=searchInput.value.slice(0,start)+g.gene_id+searchInput.value.slice(end);
    clearSuggestions();searchInput.focus();
   });
  }catch{/* Search by exact identifier remains available. */}
 },250);
});
$('search').addEventListener('submit',e=>{e.preventDefault();clearSuggestions();draftTokens=readTokens(splitQueries(searchInput.value),draftTokens);void submitSearch(draftTokens);});

$<HTMLInputElement>('upload').onchange=async event=>{
 const input=event.currentTarget as HTMLInputElement,file=input.files?.[0];
 if(!file)return;
 input.value='';
 clearUpload();
 const pending=new AbortController();
 uploadRequest=pending;
 try{
  if(file.size>1000000)throw new Error('Upload must be no larger than 1 MB.');
  await metadataReady;
  if(pending.signal.aborted)return;
  const rows=parseGeneIdRows(await file.text());
  if(pending.signal.aborted)return;
  const ids=rows.map(row=>row.id);
  const result=await api('gene-ids',{identifiers:ids,release_id:releaseId},pending.signal);
  if(pending.signal.aborted)return;
  if(result.release_id!==releaseId || !Array.isArray(result.gene_ids))throw new Error('Could not verify gene IDs for this release. Please retry the upload.');
  requireKnownGeneIds(rows,result.gene_ids);
  clearSuggestions();
  draftTokens=readTokens(ids);
  searchInput.value=ids.join('\n');
  await submitSearch(draftTokens);
 }catch(error){
  if(!pending.signal.aborted)$('upload-error').textContent=(error as Error).message;
 }finally{
  if(uploadRequest===pending)uploadRequest=null;
 }
};
$('all-datasets').onclick=()=>{editDatasets(new Set(datasets.map(d=>d.dataset_id)));buildControls();void load();};
$('no-datasets').onclick=()=>{editDatasets(new Set());buildControls();void load();};
$('download-csv').onclick=()=>{
 if(loading||!data||!downloadCsv)return;
 save(new Blob([downloadCsv],{type:'text/csv;charset=utf-8'}),'wimp-evidence.csv');
};
function closeFigureMenu(){
 $('figure-formats').hidden=true;$('download-figure').setAttribute('aria-expanded','false');
}
document.addEventListener('keydown',event=>{
 if(event.key==='Escape' && !$('figure-formats').hidden){closeFigureMenu();$('download-figure').focus();}
});
document.addEventListener('click',event=>{
 if(event.target instanceof Node && !$('figure-formats').contains(event.target) && !$('download-figure').contains(event.target))closeFigureMenu();
});
$('download-figure').onclick=()=>{const menu=$('figure-formats');menu.hidden=!menu.hidden;$('download-figure').setAttribute('aria-expanded',String(!menu.hidden));};
for(const button of document.querySelectorAll<HTMLButtonElement>('[data-format]'))button.onclick=async()=>{
 const panels=[...document.querySelectorAll<SVGSVGElement>('.panel > svg')];if(!panels.length)return;
 const abundance=viewMode==='abundance_dots';
 const columns=panels.some(p=>p.closest('.heatmap-group')?.childElementCount===2)||panels.filter(p=>!p.closest('.heatmap-group')).length>1?2:1;
 const w=Math.max(...panels.map(p=>p.viewBox.baseVal.width)),gap=24;
 const heatmap=viewMode==='heatmap'&&panels.some(p=>p.querySelector('.heat-cell'));
 const captions:string[]=[];
 if(heatmap){
  captions.push('Each coloured cell is one source observation; intensity reflects its absolute effect.','Median ≤ 0: smallest first. Median > 0: largest first.');
 }else if(viewMode!=='dots'||evidenceClass!=='direct_M_BS'){
  captions.push('Marks retain source values and reported aggregates; no cross-study averages.');
 }
 const plotLabel=availableViews.find(view=>view.id===evidenceClass)?.plots.find(plot=>plot.id===viewMode)?.label ?? $('view-heading').textContent ?? '';
 const figureTitle='Where Is My Protein? · '+plotLabel;
 const noteText=abundance?($('abundance-uncertainty-note').textContent||''):'';
 const minTextWidth=Math.max(
  40+Math.ceil(measureTextWidth(figureTitle,19)),
  noteText?40+Math.ceil(measureTextWidth(noteText,12)):0,
  ...captions.map(caption=>40+Math.ceil(measureTextWidth(caption,12))),
 );
 const width=Math.max(columns*w+(columns-1)*gap,minTextWidth),legend=figureLegend(width);
 const heightWithTitle=(p:SVGSVGElement)=>p.viewBox.baseVal.height+(p.parentElement?.querySelector('p')?30:0);
 let y=legend.bottom+16+(abundance?22:0);
 const positions:{x:number,y:number}[]=[];
 for(let i=0;i<panels.length;){
  const group=panels[i].closest('.heatmap-group');
  if(group){
   const start=y;let bottom=y;
   [...group.children].forEach((column,c)=>{
    let next=start;
    for(const p of column.querySelectorAll<SVGSVGElement>('.panel > svg')){positions.push({x:c*(w+gap),y:next});next+=heightWithTitle(p)+gap;i++;}
    bottom=Math.max(bottom,next);
   });
   y=bottom;
  }else{
   let max=0;
   for(let c=0;c<columns&&i<panels.length&&!panels[i].closest('.heatmap-group');c++,i++){positions.push({x:c*(w+gap),y});max=Math.max(max,heightWithTitle(panels[i]));}
   y+=max+gap;
  }
 }
 const root=svg('svg',{xmlns:svgNS,width,height:y+captions.length*22,viewBox:[0,0,width,y+captions.length*22].join(' ')});root.append(svg('rect',{width:'100%',height:'100%',fill:'white'}));
 root.append(svg('text',{x:20,y:26,'font-family':'Arial, sans-serif','font-size':19,fill:'#173f35'},figureTitle));
 const metadata=svg('metadata');
 metadata.textContent=JSON.stringify(data?.selection_provenance);root.append(metadata,legend.group);
 if(abundance)root.append(svg('text',{x:20,y:legend.bottom+16,'font-family':'Arial, sans-serif','font-size':12},noteText));
 panels.forEach((p,i)=>{
  const g=svg('g',{transform:`translate(${positions[i].x},${positions[i].y})`});
  const clone=p.cloneNode(true) as SVGSVGElement,title=p.parentElement?.querySelector('p');
  clone.setAttribute('width',String(p.viewBox.baseVal.width));clone.setAttribute('height',String(p.viewBox.baseVal.height));
  if(title){
   clone.setAttribute('y','30');
   if(abundance&&p.dataset.species)g.append(markerNode(styleFor(p.dataset.species),14,14));
   g.append(svg('text',{x:abundance?28:10,y:18,'font-weight':title.querySelector('strong')?'bold':'normal','font-family':'Arial, sans-serif','font-size':12},title.textContent||'',{names:identifiers}));
  }
  for(const node of clone.querySelectorAll('[tabindex],[data-query],[data-tooltip-mark]')){
   node.removeAttribute('tabindex');node.removeAttribute('data-query');node.removeAttribute('data-tooltip-mark');node.removeAttribute('aria-describedby');
   if(node.getAttribute('role')==='button')node.removeAttribute('role');
  }
  g.append(clone);root.append(g);
 });
 captions.forEach((caption,i)=>root.append(svg('text',{x:20,y:y+10+i*22,'font-family':'Arial, sans-serif','font-size':12},caption)));
 const xml=new XMLSerializer().serializeToString(root),blob=new Blob([xml],{type:'image/svg+xml;charset=utf-8'});
 if(button.dataset.format==='svg')save(blob,'wimp-figure.svg');
 else{
  const request=controller,plot=viewMode,image=new Image(),url=URL.createObjectURL(blob);
  try{
   image.src=url;await image.decode();
   const canvas=el('canvas');canvas.width=image.width*2;canvas.height=image.height*2;
   const context=canvas.getContext('2d');if(!context)throw Error('Canvas unavailable');
   context.scale(2,2);context.drawImage(image,0,0);
   const png=await new Promise<Blob|null>(resolve=>canvas.toBlob(resolve,'image/png'));
   if(!png)throw Error('Image encoding failed');
   if(request===controller&&!request?.signal.aborted&&plot===viewMode)save(png,'wimp-figure.png');
  }catch{if(request===controller&&!request?.signal.aborted&&plot===viewMode)say('Image export failed. Try SVG.');}
  finally{URL.revokeObjectURL(url);}
 }
 $('figure-formats').hidden=true;$('download-figure').setAttribute('aria-expanded','false');
};
const metadataReady=(async()=>{const release=await api('release');plotLabelRevision=release.plot_label_revision||'';contributorRevision=release.contributor_policy_revision||'';mappingRelease=release.mapping_release||release.annotation_catalogue?.versions?.mapping_release||'';prepared=!!release.prepared_reference && release.service_features?.prepared_query!==false;
 if(release.service_features?.homolog_workspace===false)implementedPlots.delete('homologs');
 withComparisons=prepared && release.annotation_index>=3;datasets=release.datasets;
 const notes=$('source-notes');
 notes.replaceChildren(...datasets.filter(d=>d.note && d.dataset_id!=='calace').map(d=>{
  const note=el('p',d.label+' · '+d.note);
  if(d.dataset_id==='tausta_p9cm')note.append(' ',$<HTMLTemplateElement>('li-leaf-tip-reference').content.cloneNode(true));
  return note;
 }));
 plants=release.species;datasetGroups=release.dataset_groups;species=Object.fromEntries(plants.map(p=>[p.species,p]));releaseId=release.release_id;selectedDatasets=new Set(datasets.filter(d=>d.default_selected!==false).map(d=>d.dataset_id));const date=releaseDate(releaseId);$('release-summary').textContent=`${datasets.length} cell-specific datasets${date?' · Release '+date.split('-').reverse().join('.'):''}`;
 activeRevision=release.selection_revision??null;
 const input=new URLSearchParams(location.search).get('selection');
 if(input!==null){
  let saved;
  try { saved=JSON.parse(input); } catch {selectionWarning='Could not read the saved selection. Using the query defaults.';say(selectionWarning);return;}
  if(!saved || typeof saved!=='object' || Array.isArray(saved) ||
     [saved.species,saved.excluded_loci].some(v=>v!==undefined && (!Array.isArray(v) || !v.every(id=>typeof id==='string')))){
   selectionWarning='Invalid saved selection. Using the query defaults.';say(selectionWarning);return;
  }
  const request={identifiers:draftTokens.map(t=>t.selection),release_id:saved.release_id,
   replay:saved.replay??saved.selection_provenance??saved};
  // The server resolves historical records against the release before the worker uses the cache.
  savedSelection=(await api('selection',request)).selection_provenance as DatasetSelection;
  selectedDatasets=new Set(savedSelection.datasets);
  for(const p of plants)if(saved.species&&!saved.species.includes(p.species))excludedSpecies.add(p.species);
  for(const id of saved.excluded_loci??[])excludedLoci.add(id);
  if(saved.evidence_class)evidenceClass=saved.evidence_class;
  expressionFilters.overlay=saved.overlay===true;expressionFilters.similar=saved.similar===true;
  expressionFilters.similar_group=saved.similar_group??'';
  if(implementedPlots.has(saved.plot))viewMode=lastExpressionPlot=saved.plot;
 }
})();
void submitSearch(draftTokens);
