import type {Point} from './plot';

type Member = {input:string, points:Point[], annotation_match?:{orthogroup_id:string|null}};
type Source = {member:Member, point:Point};
export type AbundanceSection = {kind:'relationship'|'orthofamily',value:string};
export type AbundanceObservation = Point & {section?:AbundanceSection};

// Separate locus queries can return the same study observation with different mapping links.
function observationSources(members:Member[]){
 const observations=new Map<string,Source[]>();
 for(const member of members)for(const point of member.points){
  const sources=observations.get(point.observation_id)??[];
  sources.push({member,point});
  observations.set(point.observation_id,sources);
 }
 return observations;
}

function mergedPoint(sources:Source[]){
 const first=sources[0].point;
 if(sources.length===1)return first;
 return {...first,gene_ids:[...new Set(sources.flatMap(s=>s.point.gene_ids))],
  annotation_match:[...new Set(sources.map(s=>s.point.annotation_match).filter(Boolean))].join(' / ')};
}

export function familyObservations(members:Member[]){
 return Array.from(observationSources(members).values(),sources=>({
  point:mergedPoint(sources),loci:[...new Set(sources.map(s=>s.member.input))],
 }));
}

export function abundanceObservations(members:Member[]){
 const index=new Map<string,AbundanceObservation>();
 for(const [id,sources] of observationSources(members)){
  const point=mergedPoint(sources);
  const primary=sources.filter(s=>!s.member.annotation_match);
  // A measurement reachable from the original selection keeps its original lane.
  if(primary.some(s=>!s.point.family_overlay)){
   index.set(id,{...point,family_overlay:false,family_relationship:''});
  }else if(primary.length){
   const relationships=primary.flatMap(s=>(s.point.family_relationship || 'relationship unresolved').split(' / '));
   const value=[...new Set(relationships)].sort().join(' / ');
   index.set(id,{...point,family_relationship:value,section:{kind:'relationship',value}});
  }else{
   const families=[...new Set(sources.flatMap(s=>s.member.annotation_match?.orthogroup_id??[]))].sort();
   index.set(id,{...point,section:families.length?{kind:'orthofamily',value:families.join(', ')}:undefined});
  }
 }
 return index;
}
