import unicodeLower from '../../../hosting/shared/unicode-lower.json' with {type:'json'};
import metadata from '../../../config/evidence-metadata.json' with {type:'json'};

export type GeneIdentity={gene_id:string,names?:string[]};

export type PlotGene = GeneIdentity & {
 species?:string, compartment?:string, description?:string, annotation_source?:string, relationship?:string,
 symbol?:string|null, gene_name?:string|null, plot_code?:string|null,
 refgen_v5_symbol?:string, direct_orthologue_of?:string[],
 display_label?:string|null, display_label_source?:string|null,
};
export type GeneIndex = ReadonlyMap<string, PlotGene>;
export type LocusLabel = {lines:string[], names:string[]};
export type FeatureIdentity = {
 gene_ids?:readonly string[], species?:string, dataset_id?:string, feature_id?:string,
 quantity_type?:string, dataset_type?:string,
 source_identifier?:string, protein_group?:string, source_json?:{protein_group?:string},
 source_loci?:readonly PlotGene[], requested_identifiers?:readonly string[],
};
const namedSources = ['Weissmann 2021', 'Nix', 'RefGen_5', 'MaizeGDB v4', 'A. thaliana best hit'];
const rowSources = [...namedSources, 'Swiss-Prot', 'Mercator4'];

function nameOf(gene:PlotGene|undefined, sources:readonly string[]){
 const source = gene?.display_label_source ?? gene?.annotation_source ?? '';
 const label = (gene?.display_label ?? gene?.description)?.trim();
 if(!label || label===gene?.gene_id || !sources.includes(source))return undefined;
 const name = namedSources.includes(source) ? label.replace(/^A\. thaliana best hit:\s*/, '') : '';
 return {label, name, source};
}

type DotRowResult = {
 input:string, genes:PlotGene[], seed_genes?:string[], direct_loci?:string[],
 lookup_provenance?:{requested_id:string, selection_id?:string, matched_symbol?:string|null, resolved_wimp_ids?:string[]}[],
};

export function identifierKey(value:string){
 const trimmed=value.replace(/^[\p{White_Space}\u001c-\u001f]+|[\p{White_Space}\u001c-\u001f]+$/gu,'');
 const lower:Readonly<Record<string,string>>=unicodeLower;
 const folded=/[^\x00-\x7f]/u.test(trimmed)
  ? trimmed.replace(/(\p{Cased}\p{Case_Ignorable}*)Σ(?!\p{Case_Ignorable}*\p{Cased})/gu,'$1ς')
    .replace(/[A-Z]|[^\x00-\x7f]/gu,c=>lower[c]??(c<='Z'?c.toLowerCase():c))
  : trimmed.toLowerCase();
 return folded.replace(/α/g,'alpha').replace(/β/g,'beta').replace(/γ/g,'gamma')
  .replace(/([a-z0-9])[\p{White_Space}\u001c-\u001f_-]+(?=(?:alpha|beta|gamma)(?![\p{L}\p{N}_]))/gu,'$1');
}

function uniqueSymbols(values:readonly string[]){
 const seen=new Set<string>();
 return values.filter(value=>{
  const key=identifierKey(value);
  if(seen.has(key))return false;
  seen.add(key);
  return true;
 });
}

function nameKey(value:string){
 return identifierKey(value.normalize('NFKC')).replace(/[\s;._-]+/g,'');
}

export type MaizeNames = ReadonlyMap<string,ReadonlyMap<string,readonly string[]>>;

export function maizeQueryNames(rows:DotRowResult[], chosen:ReadonlyMap<string,string>=new Map()):MaizeNames{
 const byQuery=new Map<string,Map<string,string[]>>();
 for(const row of rows){
  const genes=new Map(row.genes.map(g=>[g.gene_id,g]));
  const seeds=new Set(row.seed_genes);
  const routes=row.lookup_provenance?.length?row.lookup_provenance:[{requested_id:row.input}];
  for(const route of routes){
   const selection=route.selection_id || route.requested_id;
   const anchors=(route.resolved_wimp_ids ?? [...seeds]).filter(id=>seeds.has(id));
   const byGene=new Map<string,string[]>();
   for(const g of row.genes){
    if(g.species!=='Zm' || !g.refgen_v5_symbol)continue;
    const linked=anchors.includes(g.gene_id)?[g.gene_id]:anchors.filter(id=>g.direct_orthologue_of?.includes(id));
    const names=linked.map(id=>chosen.get(selection) || route.matched_symbol || genes.get(id)?.plot_code);
    const codes=uniqueSymbols(names.filter((name):name is string=>!!name));
    if(codes.length)byGene.set(g.gene_id,codes);
   }
   byQuery.set(selection,byGene);
   byQuery.set(route.requested_id,byGene);
  }
  // A verified v5 input may already have been rewritten to its canonical v4 locus for display.
  const first=routes[0];
  if(!byQuery.has(row.input))byQuery.set(row.input,byQuery.get(first.selection_id||first.requested_id)!);
 }
 return byQuery;
}

function maizeCopyName(gene:PlotGene, codes:readonly string[]=[]){
 const ref=gene.refgen_v5_symbol;
 if(!ref || gene.species!=='Zm')return undefined;
 const leading=uniqueSymbols(codes.length?codes:[gene.plot_code || ref]).filter(code=>identifierKey(code)!==identifierKey(ref));
 const text=leading.length?leading.join(' / ')+' ('+ref+')':ref;
 return {text,names:[...new Set([...leading,ref])]};
}

// An explicit null is a reviewed absence. Older releases omit the field.
function reviewedPlotCode(gene:PlotGene,species=gene.species){
 // Maize plastid loci have curated assignments outside the nuclear RefGen copy-name policy.
 if(species==='Zm' && gene.compartment==='organellar' && gene.plot_code)return gene.plot_code;
 if((species!=='Sb' && species!=='Sv') || gene.plot_code===undefined)return undefined;
 const code=gene.plot_code?.trim();
 return code && code!==gene.gene_id?code:'';
}

export function comparisonLocusName(gene:PlotGene|undefined):LocusLabel{
 const copy=gene && maizeCopyName(gene);
 if(copy)return {lines:[copy.text],names:copy.names};
 const name=(gene?.plot_code===undefined?gene?.symbol:gene.plot_code)?.trim();
 return name && name!==gene?.gene_id?{lines:[name],names:[name]}:{lines:[],names:[]};
}

function reviewedDescription(gene:PlotGene){
 const value=(gene.display_label || gene.gene_name || gene.description)?.trim();
 return value && value!==gene.gene_id?value:undefined;
}

export function geneLabel(gene:PlotGene,codes?:readonly string[]){
 const reviewed=reviewedPlotCode(gene);
 if(reviewed==='')return [gene.gene_id,reviewedDescription(gene)].filter(Boolean).join(' · ');
 if(reviewed!==undefined)return gene.gene_id+' ('+reviewed+')';
 const copy=maizeCopyName(gene,codes);
 const names=uniqueSymbols((gene.names||[]).filter(Boolean));
 if(copy){
  const aliases=names.filter(name=>!copy.names.some(code=>identifierKey(code)===identifierKey(name)));
  return gene.gene_id+' - '+copy.text+(aliases.length?' · '+aliases.join(', '):'');
 }
 if(gene.species==='Zm' && gene.plot_code && !names.length)return gene.gene_id+' ('+gene.plot_code+')';
 return gene.gene_id+(names.length?' ('+names.join(', ')+')':'');
}

function locusName(gene:PlotGene){
 const reviewed=reviewedPlotCode(gene);
 if(reviewed===''){
  const label=reviewedDescription(gene);return label?{label,names:[]}:undefined;
 }
 if(reviewed!==undefined)return {label:reviewed,names:[reviewed]};
 const copy=maizeCopyName(gene);
 if(copy)return {label:copy.text,names:copy.names};
 const native=[gene.symbol,gene.gene_name].map(value=>value?.trim()).find(value=>value && value!==gene.gene_id);
 if(native)return {label:native,names:gene.symbol?.trim()===native?[native]:[]};
 const label=(gene.display_label || gene.description)?.trim();
 if(!label || label===gene.gene_id)return undefined;
 const source=gene.display_label_source || gene.annotation_source || '';
 return {label,names:namedSources.includes(source)?[label.replace(/^A\. thaliana best hit:\s*/,'')]:[]};
}

export function dotRowIdentity(row:DotRowResult){
 const seeds=new Set(row.seed_genes ?? row.genes.filter(g=>g.relationship==='query / curated locus').map(g=>g.gene_id));
 const byId=new Map(row.genes.map(g=>[g.gene_id,g]));
 const names=row.genes.filter(g=>seeds.has(g.gene_id)).flatMap(g=>[...(g.names || []),g.symbol]);
 const routes=row.lookup_provenance?.length?row.lookup_provenance:[{requested_id:row.input}];
 const matched=routes.map(route=>{
  const term=route.selection_id || route.requested_id;
  if(route.matched_symbol===null || byId.has(term))return undefined;
  const key=nameKey(route.matched_symbol ?? term);
  return names.find(name=>name && nameKey(name)===key) || route.matched_symbol;
 });
 // A specific locus takes precedence when two inputs resolve to the same row.
 const shortName=matched.every(Boolean)?matched[0]:undefined;
 const direct=new Set(row.direct_loci ?? row.genes.map(g=>g.gene_id));
 const setaria=row.genes.filter(g=>g.species==='Sv' && (seeds.has(g.gene_id) || direct.has(g.gene_id)));
 const loci=shortName && setaria.length ? [...new Set(setaria.map(g=>g.gene_id))].sort() : [...seeds].sort();
 const labels=shortName?[{label:shortName,names:[shortName]}]:loci.flatMap(id=>{
  const gene=byId.get(id);
  const assignment=gene && locusName(gene);
  return assignment?[assignment]:[];
 });
 const annotation={lines:[...new Set(labels.map(a=>a.label))],names:[...new Set(labels.flatMap(a=>a.names).filter(Boolean))]};
 return {loci,annotation};
}

export function studyFeature(p:FeatureIdentity):string{
 const ids=[p.protein_group,p.source_json?.protein_group,p.source_identifier,p.feature_id];
 const id=ids.find(id=>id && !/^nix_ribaq_workbook_v\d+:|:combined:/i.test(id)) || '';
 const display=(metadata.studyDisplay as Record<string,{groupPrefix?:string}>)[p.dataset_id || ''];
 if(display?.groupPrefix && /^\d+(?:\.0+)?$/.test(id))return display.groupPrefix+id.replace(/\.0+$/,'');
 return id;
}

function measuredGenes(point:FeatureIdentity, genes:GeneIndex):PlotGene[]{
 if(point.source_loci)return point.source_loci.map(g=>({...genes.get(g.gene_id),...g}));
 const ids=point.gene_ids?.length?point.gene_ids:[point.feature_id].filter((id):id is string=>!!id && genes.has(id));
 return [...new Set(ids)].map<PlotGene>(id=>genes.get(id)??{gene_id:id})
  .filter(g=>!point.species || !g.species || g.species===point.species);
}

export const isProteinAbundance=(point:FeatureIdentity)=>point.quantity_type==='protein_abundance'||point.dataset_type==='protein';
export type AbundanceLocus = {id:string,symbol:string,names?:string[],memberIds?:string[]};

export function abundanceLaneLabels(point:FeatureIdentity, genes:GeneIndex, queries?:MaizeNames, expandSourceGroups=false):AbundanceLocus[]{
 const mapped=new Map(measuredGenes(point,genes).map(g=>[g.gene_id,g]));
 const sourceGroup=expandSourceGroups && point.source_loci?.length;
 if(!mapped.size || (mapped.size>1 && !isProteinAbundance(point) && !sourceGroup))return [{id:studyFeature(point) || 'Locus unavailable',symbol:''}];
 const ids=[...mapped.keys()].sort();
 const origins=(point.requested_identifiers??[]).map(q=>queries?.get(q));
 const entries=ids.map(id=>{
  const gene=mapped.get(id)!;
  const codes=[...new Set(origins.flatMap(origin=>origin?.get(id)??[]))];
  const copy=maizeCopyName({...gene,species:gene.species??point.species},codes);
  const native=reviewedPlotCode(gene,gene.species??point.species)??(gene.symbol===undefined && gene.names?.length===1?gene.names[0]:gene.symbol);
  return {id,copy,codes,ref:gene.refgen_v5_symbol,native:native?.trim()};
 });
 // Only a complete source mapping and a query supported for every copy can label a shared measurement.
 const common=entries[0].codes[0];
 if(ids.length>1 && point.source_loci?.length && entries.every(e=>e.copy && e.codes.length===1 && e.codes[0]===common)
    && new Set(entries.map(e=>e.ref)).size===ids.length && origins.some(origin=>ids.every(id=>origin?.get(id)?.includes(common)))){
  const copies=entries.map(e=>e.ref!);
  return [{id:studyFeature(point)||JSON.stringify(ids),symbol:common+' ('+copies.join(', ')+')',names:[common,...copies],memberIds:ids}];
 }
 return entries.map(({id,copy,native})=>copy?{id,symbol:copy.text,names:copy.names}:{id,symbol:native && native!==id?native:''});
}

export function measuredPlotIdentity(point:FeatureIdentity,genes:GeneIndex,queries?:MaizeNames,sourceLoci?:readonly PlotGene[]){
 const identity=measuredIdentity(point,genes);
 if(!queries?.size || point.species!=='Zm')return identity;
 const labels=abundanceLaneLabels(sourceLoci?{...point,source_loci:sourceLoci}:point,genes,queries);
 const extra=labels.filter(l=>l.memberIds || (l.names?.length??0)>1);
 if(extra.length){
  identity.lines.push(...extra.map(l=>l.memberIds?l.symbol:l.id+' - '+l.symbol));
  identity.names.push(...extra.flatMap(l=>l.names!));
 }
 return identity;
}

export function measuredIdentity(point:FeatureIdentity, genes:GeneIndex):LocusLabel{
 const lines:string[]=[], names:string[]=[];
 for(const gene of measuredGenes(point,genes)){
  const assignment=nameOf(gene,point.source_loci?rowSources:namedSources);
  const code=reviewedPlotCode(gene,gene.species??point.species);
  if(code===''){
   const description=reviewedDescription(gene);
   lines.push(description && description!==gene.gene_id?gene.gene_id+' · '+description:gene.gene_id);
   continue;
  }
  const label=assignment?.label || code;
  lines.push(label?gene.gene_id+' · '+label:gene.gene_id);
  if(assignment?.name)names.push(assignment.name);
  if(code && code!==assignment?.name){
   if(assignment && code!==assignment.label)lines.push(gene.gene_id+' - '+code);
   names.push(code);
  }
 }
 if(!lines.length){
  const id=studyFeature(point);
  lines.push(id && !/^\d+(?:\.\d+)?$/.test(id)?id:'Locus unavailable');
 }
 return {lines,names};
}
