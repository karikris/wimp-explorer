import type {ComparisonGroup} from './annotation-comparison';

type Point = {gene_ids:string[]; species:string; dataset_id:string; observation_id:string; status:string; effect:number|null; effect_display_eligible?:boolean};
export type CoverageMeasurement = Omit<Point,'effect'> & {measurement_id:string;value:number|null;cell_type?:string;feature_kind?:string;quantity_type?:string};
type Entry = {result:{points:Point[]; direct_loci?:string[];family_loci?:string[]}; measurements:CoverageMeasurement[]};
export function usableValue(value:unknown,status?:string):boolean {
  return typeof value==='number' && Number.isFinite(value) && !['missing','not_detected','censored'].includes(status||'');
}

export const isRegion=(m:{feature_kind?:string;quantity_type?:string})=>m.feature_kind==='rna_region' ||
  ['small_RNA_footprint_signal','long_RNA_signal','small_to_long_RNA_ratio'].includes(m.quantity_type??'');

export function supportsAbundance(m:{cell_type?:string;feature_kind?:string;quantity_type?:string;value?:unknown;status?:string}){
  return (m.cell_type==='M'||m.cell_type==='BS') && !isRegion(m) && usableValue(m.value,m.status);
}

export function markAvailability(entries:Entry[], groups:ComparisonGroup[], datasets:Set<string>, species:Set<string>,
  excluded:Set<string>, abundance:boolean, wantFamily:boolean, wantSimilar:boolean, preferredGroup:string) {
  const direct=new Set<string>(), family=new Set<string>();
  for(const {result,measurements} of entries){
    const directLoci=new Set(result.direct_loci), familyLoci=new Set(result.family_loci);
    const rows=abundance ? measurements : result.points;
    for(const row of rows){
      if(!datasets.has(row.dataset_id) || !species.has(row.species))continue;
      const measurement='measurement_id' in row;
      if(measurement ? !supportsAbundance(row) : row.effect_display_eligible===false || !usableValue(row.effect,row.status))continue;
      const loci=row.gene_ids.filter(id=>!excluded.has(id));
      const id=measurement?row.measurement_id:row.observation_id;
      if(loci.some(id=>directLoci.has(id)))direct.add(id);
      else if(loci.some(id=>familyLoci.has(id)))family.add(id);
    }
  }
  const groupMarks=new Map<string,Set<string>>();
  for(const group of groups){
    const marks=new Set<string>();
    for(const hit of group.genes){
      if(excluded.has(hit.gene_id))continue;
      for(const [dataset,plant,oid,mask] of hit.coverage||[]){
        if(!datasets.has(dataset)||!species.has(plant))continue;
        if(!abundance && (mask&1))marks.add(oid);
        if(abundance && (mask&2))marks.add(oid+':M');
        if(abundance && (mask&4))marks.add(oid+':BS');
      }
    }
    if([...marks].some(id=>!direct.has(id) && !(wantFamily && family.has(id))))groupMarks.set(group.id,marks);
  }
  const availableGroups=groups.filter(group=>groupMarks.has(group.id));
  const group=wantSimilar ? availableGroups.find(g=>g.id===preferredGroup)??availableGroups[0] : undefined;
  const other=group && groupMarks.get(group.id);
  const canAddFamily=[...family].some(id=>!direct.has(id) && !other?.has(id));
  return {canAddFamily,availableGroups,group};
}
