import {measureTextWidth, svg as node} from './svg-kit';
import {isRegion,usableValue} from './mark-availability';
import {appendScientific} from './scientific-names';
import {abundanceUnits} from './abundance-units';
import {abundanceText,cellValueText,observationCard,scientificText,sourceFeatureLine,unitText} from './evidence-display';
import {pairedAbundances} from './visible-csv';
import {abundanceLaneLabels,isProteinAbundance,measuredPlotIdentity,type MaizeNames,studyFeature,type AbundanceLocus,type GeneIndex,type LocusLabel} from './gene-labels';
import {bindTooltip} from './tooltip';
import type {AbundanceObservation,AbundanceSection} from './family-observations';
import {markerNode,markerIcon,cellMarkers} from './markers';
import type {MarkerStyle} from './selection';
type SpeciesStyle=(species:string)=>MarkerStyle;
// Render only capabilities admitted by the selection-specific API.
export type Measurement=Record<string,any>;
function labelRight(group:SVGElement){
 let right=0;
 for(const label of group.querySelectorAll('text:not(.abundance-subheading)')){
  const x=Number(label.getAttribute('x')??0);
  const weight=label.getAttribute('font-weight')||'normal';
  const size=Number(label.getAttribute('font-size')||11);
  let width=0;
  for(const run of label.childNodes){
   if(run instanceof Element && run.localName==='title')continue;
   const style=(run instanceof Element && run.getAttribute('font-style')) || label.getAttribute('font-style') || 'normal';
   width+=measureTextWidth(run.textContent||'',size,weight,style);
  }
  const anchor=label.getAttribute('text-anchor');
  right=Math.max(right,x+width*(anchor==='end'?0:anchor==='middle'?0.5:1));
 }
 return Math.ceil(right);
}
function title(text:string){const p=document.createElement('p');p.className='panel-title';appendScientific(p,text);return p;}
function panel(parent:HTMLElement,label:string,width:number,height:number){const section=document.createElement('section');section.className='panel';section.append(title(label));const graph=node('svg',{viewBox:`0 0 ${width} ${height}`,role:'group','aria-label':label});graph.append(node('rect',{width,height,fill:'white'}));section.append(graph);parent.append(section);return graph;}
const locusLineHeight=12;
function abundanceLabelLines(loci:AbundanceLocus[]){
 return loci.flatMap(({id,symbol,names,memberIds})=>memberIds
  ? [...memberIds.map(text=>({text,names:[] as string[]})),{text:symbol,names:names??[symbol]}]
  : [{text:symbol?id+' - '+symbol:id,names:names??[symbol]}]);
}
function abundanceDotLabel(loci:AbundanceLocus[]){
 const first=loci[0];
 const ids=first.memberIds ?? (loci.length>1 && first.symbol && loci.every(locus=>locus.symbol===first.symbol)
  ? loci.map(locus=>locus.id) : undefined);
 if(!ids)return {lines:abundanceLabelLines(loci)};
 return {lines:ids.map(text=>({text,names:[]})),caption:{text:'- '+first.symbol,names:first.names??[first.symbol]}};
}
function abundanceLabelText(line:{text:string,names:string[]},baseline:number,protein:boolean){
 return node('text',{x:5,y:baseline,'font-size':11,'font-style':'normal',class:'abundance-locus'},line.text,{names:line.names,protein});
}
function abundanceLabelBlock(lines:ReturnType<typeof abundanceLabelLines>,centerY:number,protein:boolean){
 const block=node('g') as SVGGElement;
 const firstBaseline=centerY+4-(lines.length-1)*locusLineHeight/2;
 lines.forEach((line,i)=>block.append(abundanceLabelText(line,firstBaseline+i*locusLineHeight,protein)));
 return block;
}
function interactive(mark:Element,record:Measurement,label:string,genes:GeneIndex,content:(identity:LocusLabel)=>string[],queries?:MaizeNames){
 const identity=measuredPlotIdentity(record,genes,queries);
 mark.setAttribute('tabindex','0');mark.setAttribute('role','button');mark.classList.add('measurement-point');
 mark.setAttribute('data-measurement',record.measurement_id||record.observation_id||'');
 mark.setAttribute('aria-label',scientificText(identity.lines.join('; ')+', '+label));
 bindTooltip(mark,()=>content(identity),{names:identity.names,protein:record.quantity_type==='protein_abundance'||record.dataset_type==='protein'});
}
function groups(rows:Measurement[]){
 const out=new Map<string,Measurement[]>();
 for(const m of rows){
  const key=JSON.stringify([m.dataset_id,m.species,m.quantity_type,m.unit,m.material_id]);
  const list=out.get(key)??[];
  list.push(m);out.set(key,list);
 }
 return out;
}
type LaneSection={section?:AbundanceSection,rows:Measurement[]};
function abundanceSections(rows:Measurement[],observations:ReadonlyMap<string,AbundanceObservation>):LaneSection[]{
 const primary:LaneSection={rows:[]};
 const additions=new Map<string,{section:AbundanceSection,rows:Measurement[]}>();
 for(const m of rows){
  const section=observations.get(m.observation_id)?.section;
  if(!section){primary.rows.push(m);continue;}
  const key=section.kind+':'+section.value;
  const group=additions.get(key)??{section,rows:[]};
  group.rows.push(m);additions.set(key,group);
 }
 const sorted=[...additions.values()].sort((a,b)=>{
  const x=a.section,y=b.section;
  return x.kind===y.kind?x.value.localeCompare(y.value):x.kind==='relationship'?-1:1;
 });
 return primary.rows.length?[primary,...sorted]:sorted;
}

export function measurementPlots(parent:HTMLElement,measurements:Measurement[],datasetLabel:(id:string)=>string,styleFor:SpeciesStyle,panelHeading:(id:string,species:string)=>string,genes:GeneIndex,queries:MaizeNames,observations:ReadonlyMap<string,AbundanceObservation>=new Map()){
 const byObservation=new Map<string,Measurement[]>();
 for(const measurement of measurements){
  if(!measurement.observation_id)continue;
  const pair=byObservation.get(measurement.observation_id) || [];
  pair.push(measurement);
  byObservation.set(measurement.observation_id,pair);
 }
 const partners=new Map<Measurement,Measurement>();
 for(const batch of byObservation.values())for(const pair of pairedAbundances(batch)){
  if(pair.length===2){partners.set(pair[0],pair[1]);partners.set(pair[1],pair[0]);}
 }
 function card(m:Measurement,identity:LocusLabel){
  const point=observations.get(m.observation_id);
  const dataset=datasetLabel(m.dataset_id);
  const other=partners.get(m);
  const pair=other?(m.cell_type==='M'?[m,other]:[other,m]):[m];
  const values=pair.map(item=>cellValueText(
   item.cell_type==='M'?'Mesophyll (M)':item.cell_type==='BS'?'Bundle sheath (BS)':'Value',
   item.value,unitText(item.unit),item.uncertainty,item.n??item.source_reported_n,item.n_semantics,item.uncertainty_type,
  ));
  const lines=point?observationCard(point,identity,dataset,m.unit,{abundances:other?values:undefined}):[dataset,...identity.lines,...values,
   'Effect and test result not reported for this measurement',sourceFeatureLine(m,identity)];
  const feature=studyFeature(point??m);
  if(isProteinAbundance(m) && m.source_loci?.length>1 && feature && !sourceFeatureLine(point??m,identity))lines.push('Source protein group: '+feature);
  if(m.dataset_id.startsWith('nix2026_ribaq_'))lines.push('Measured in Setaria viridis');
  if(!point && m.annotation_match)lines.push(m.annotation_match);
  const relationship=point?point.family_relationship:m.family_relationship;
  return relationship?[...lines,'Family overlay · '+relationship]:lines;
 }
 const rows=measurements.filter(m=>usableValue(m.value,m.status)&&!isRegion(m));
 for(const subset of groups(rows).values()){
  const first=subset[0],heading=panelHeading(first.dataset_id,first.species);
  const ordered=[...subset].sort((a,b)=>a.feature_id.localeCompare(b.feature_id)||(a.cell_type||'').localeCompare(b.cell_type||'')
   ||String(a.sample_id||a.measurement_id).localeCompare(String(b.sample_id||b.measurement_id)));
  const sections:LaneSection[]=abundanceSections(ordered,observations);
  let cursor=18,left=260;
  const graph=panel(parent,heading,left+500,1);
  const labels=node('g') as SVGGElement;
  graph.dataset.species=first.species;graph.dataset.dataset=first.dataset_id;
  graph.dataset.quantity=first.quantity_type;graph.dataset.unit=first.unit;graph.dataset.material=first.material_id??'';
  const icon=markerIcon(markerNode(styleFor(first.species),9,9));
  icon.classList.add('species-symbol');graph.previousElementSibling?.prepend(icon);
  labels.setAttribute('font-family','Arial, sans-serif');graph.append(labels);
  const lanes:{m:Measurement,y:number,host:SVGElement}[]=[];
  const sharedNames:{block:SVGGElement,caption:SVGElement}[]=[];
  for(const {section,rows} of sections){
   const host=node('g',{class:'abundance-section',role:'group','aria-label':'Query genes'});
   labels.append(host);
   if(section){
    const family=section.kind==='orthofamily';
    const heading=family?'Orthofamily: '+section.value:'Relationship: '+section.value[0].toUpperCase()+section.value.slice(1);
    host.setAttribute(family?'data-orthogroup':'data-relationship',section.value);
    host.setAttribute('aria-label',heading);
    host.append(node('text',{class:'abundance-subheading',x:5,y:cursor,'font-size':14,'font-weight':600,fill:'#294237'},heading));
    cursor+=26;
   }
   for(const m of rows){
    let y=cursor;
    const {lines,caption}=abundanceDotLabel(abundanceLaneLabels(m,genes,queries,true));
    const extraHeight=(lines.length-1)*locusLineHeight;
    y+=extraHeight/2;
    cursor+=extraHeight;
    const protein=isProteinAbundance(m);
    const block=abundanceLabelBlock(lines,y,protein);
    block.setAttribute('data-label-for',m.measurement_id);
    host.append(block);
    if(caption){
     block.setAttribute('font-family','Arial, sans-serif');
     sharedNames.push({block,caption:abundanceLabelText(caption,y+4,protein)});
    }
    lanes.push({m,y,host});
    cursor+=32;
   }
  }
  // Measure the stacked IDs together, before adding any captions to their blocks.
  const captionXs=sharedNames.map(({block})=>labelRight(block)+5);
  sharedNames.forEach(({block,caption},i)=>{
   caption.setAttribute('x',String(captionXs[i]));
   block.append(caption);
  });
  left=Math.max(left,labelRight(labels)+12);
  const height=cursor+62;
  graph.setAttribute('viewBox',`0 0 ${left+500} ${height}`);
  graph.firstElementChild!.setAttribute('width',String(left+500));
  graph.firstElementChild!.setAttribute('height',String(height));
  const interval=(m:Measurement)=>typeof m.uncertainty==='number'&&Number.isFinite(m.uncertainty)&&m.uncertainty>=0&&['SE','SD'].includes(m.uncertainty_type)?m.uncertainty:null;
  const lo=Math.min(0,...ordered.map(m=>m.value-(interval(m)??0)));
  const hi=Math.max(1,...ordered.map(m=>m.value+(interval(m)??0)));
  const width=left+500,x=(v:number)=>left+(v-lo)/(hi-lo)*(width-left-130);
  lanes.forEach(({m,y,host})=>{
   host.append(node('line',{x1:x(0),x2:x(m.value),y1:y,y2:y,stroke:'#dce4db'}));
   const uncertainty=interval(m);
   if(uncertainty!==null){
    host.append(node('line',{x1:x(m.value-uncertainty),x2:x(m.value+uncertainty),y1:y,y2:y,stroke:'#637c6d','stroke-width':2}));
   }
   const colour=m.cell_type==='M'?cellMarkers[0].colour:cellMarkers[1].colour;
   const mark=markerNode({...styleFor(m.species),color:colour},x(m.value),y,m.effect_semantics==='marker'?'white':colour);mark.setAttribute('data-cell-type',m.cell_type);mark.setAttribute('data-uncertainty',String(uncertainty??0)); interactive(mark,m,[m.cell_type,m.condition,abundanceText(m.value)+' '+unitText(m.unit)].filter(Boolean).join(', '),genes,identity=>card(m,identity),queries);host.append(mark);
   if(isProteinAbundance(m)){
    const feature=studyFeature(observations.get(m.observation_id)??m);
    if(feature)mark.setAttribute('aria-description',datasetLabel(m.dataset_id)+' · '+feature);
   }
   host.append(node('text',{x:x(m.value+(uncertainty??0))+8,y:y+4,'font-size':10},`${abundanceText(m.value)}${uncertainty!==null?' ± '+abundanceText(uncertainty)+' '+m.uncertainty_type:''}`));
  });
  const axis=height-55;
  graph.append(node('line',{x1:x(lo),x2:x(hi),y1:axis,y2:axis,stroke:'#54665e'}));
  for(let i=0;i<=4;i++){
   const tick=lo+(hi-lo)*i/4,px=x(tick);
   graph.append(node('line',{x1:px,x2:px,y1:axis,y2:axis+5,stroke:'#54665e'}),node('text',{x:px,y:axis+19,'text-anchor':'middle','font-size':11},abundanceText(tick)));
  }
  const unit=unitText(first.unit);
  const axisLabel=node('text',{x:(x(lo)+x(hi))/2,y:axis+41,'text-anchor':'middle','font-size':12},`Abundance (${unit})`);
  if(abundanceUnits[unit]) axisLabel.append(node('title',{},abundanceUnits[unit]));
  graph.append(axisLabel);
 }
}
