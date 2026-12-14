import type {PlotGene} from './gene-labels';

export type FamilyLocus = Pick<PlotGene,'gene_id'|'plot_code'|'refgen_v5_symbol'> & {
  species: string;
  orthogroup_id: string | null;
};
export type FamilyMember = FamilyLocus & {
  coverage?: [dataset: string, species: string, observation: string, mask: number][];
};
export type ReferenceHit = FamilyMember & {agi:string; reference_symbol:string|null};
export type AnnotationMatch = FamilyMember & {agi:string|null; reference_symbol:string|null; queries:string[]};
export type ComparisonGroup = {id: string; name: string; genes: AnnotationMatch[]; representative: FamilyLocus};
export type HomologGroup = {id: string; gene: string; references: string[]};
type Query = {input: string; seed_genes?: string[]; evolutionary_groups?: string[]};

export function referenceName(hit: Pick<AnnotationMatch,'agi'|'reference_symbol'>) {
  return hit.reference_symbol ? `${hit.reference_symbol} (${hit.agi})` : hit.agi || '';
}

export function matchReason(hit: AnnotationMatch) {
  if(!hit.agi)return `Member of OrthoFinder family ${hit.orthogroup_id}`;
  return `Shared A. thaliana best hit ${referenceName(hit)} · ${hit.orthogroup_id}`;
}

const plantPriority:Record<string,number> = {Sv:0, Zm:1, Sb:2};

function representative(matches: FamilyLocus[], anchors: FamilyLocus[]): FamilyLocus {
  const matching = new Set(matches.map(hit=>hit.gene_id));
  const ranked=[...matches,...anchors].sort((a,b)=>{
    const byPlant=(plantPriority[a.species]??3)-(plantPriority[b.species]??3);
    const byMatch=Number(matching.has(b.gene_id))-Number(matching.has(a.gene_id));
    return byPlant || byMatch || (a.gene_id<b.gene_id?-1:a.gene_id>b.gene_id?1:0);
  });
  const {gene_id,species,orthogroup_id,plot_code,refgen_v5_symbol}=ranked[0];
  return {gene_id,species,orthogroup_id,plot_code,refgen_v5_symbol};
}

export function comparisonGroups(queries: Query[], hits: ReferenceHit[], members: FamilyMember[] = [], anchors: FamilyLocus[] = []): ComparisonGroup[] {
  const byGene = new Map(hits.map(hit => [hit.gene_id, hit]));
  const queryFamilies = new Set<string>();
  const queriesByAgi = new Map<string, Set<string>>();
  for (const query of queries) {
    for (const group of query.evolutionary_groups || []) {
      queryFamilies.add(group.split(':').pop()!);
    }
    for (const seed of query.seed_genes || []) {
      const hit = byGene.get(seed);
      if (!hit?.orthogroup_id) continue;
      queryFamilies.add(hit.orthogroup_id);
      const origins = queriesByAgi.get(hit.agi) ?? new Set<string>();
      origins.add(query.input);
      queriesByAgi.set(hit.agi, origins);
    }
  }
  const families = new Map<string, AnnotationMatch[]>();
  for (const hit of byGene.values()) {
    const family = hit.orthogroup_id;
    const origins = queriesByAgi.get(hit.agi);
    if (!family || queryFamilies.has(family) || !origins) continue;
    const members = families.get(family) ?? [];
    members.push({...hit, queries: [...origins]});
    families.set(family, members);
  }
  const membersByFamily = new Map<string,Map<string,FamilyMember>>();
  for(const member of members){
    const family=member.orthogroup_id;
    if(!family || !families.has(family) || !member.coverage?.length)continue;
    const loci=membersByFamily.get(family) ?? new Map();
    loci.set(member.gene_id,member);
    membersByFamily.set(family,loci);
  }
  const anchorsByFamily=new Map<string,FamilyLocus[]>();
  for(const locus of anchors){
    if(!locus.orthogroup_id || !families.has(locus.orthogroup_id))continue;
    const candidates=anchorsByFamily.get(locus.orthogroup_id)??[];
    candidates.push(locus);
    anchorsByFamily.set(locus.orthogroup_id,candidates);
  }
  return [...families].sort(([a], [b]) => a.localeCompare(b)).map(([id, genes]) => {
    const display = representative(genes, anchorsByFamily.get(id)??[]);
    const reference = genes[0];
    const shared = genes.every(gene => gene.agi === reference.agi);
    const name = shared ? (reference.reference_symbol || reference.agi) + ' annotation matches' : 'Annotation matches';
    const origins=[...new Set(genes.flatMap(gene=>gene.queries))];
    const matchedIds=new Set(genes.map(gene=>gene.gene_id));
    for(const member of membersByFamily.get(id)?.values() || []){
      if(!matchedIds.has(member.gene_id))genes.push({...member,agi:null,reference_symbol:null,queries:origins});
    }
    genes.sort((a,b)=>a.gene_id.localeCompare(b.gene_id));
    return {id, name, genes, representative:display};
  });
}

export function homologGroups(query: Query, hits: ReferenceHit[]): HomologGroup[] {
  return comparisonGroups([query], hits).map(({id, genes}) => ({
    id,
    gene: genes[0].gene_id,
    references: [...new Set(genes.map(referenceName))],
  }));
}
