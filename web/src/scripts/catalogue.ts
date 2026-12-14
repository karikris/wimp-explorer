export type CatalogueGene = {
 gene_id:string, species:string, description:string, names?:string[], component?:string, annotation_source?:string,
 symbol?:string|null, gene_name?:string|null, symbol_source?:string|null, gene_name_source?:string|null,
 swiss_prot_name?:string|null, mercator_family?:string|null,
 match_source?:string, match_field?:string, match_term?:string, orthologue_anchor?:string, orthogroup_id?:string|null,
 selection_id?:string, v5_gene_id?:string, resolved_wimp_id?:string|null, mapping_sources?:string[], mapping_status?:string,
};
const cache=new Map<string,Promise<CatalogueGene[]>>();
export async function findGenes(term:string,release:string,limit=12,mappingRelease=""){
 const q=term.trim();if(q.length<2)return [];
 const key=JSON.stringify([release,mappingRelease,q,limit]);
 if(!cache.has(key)){
  if(cache.size>=32)cache.delete(cache.keys().next().value!);
  cache.set(key,(async()=>{
   const params=new URLSearchParams({q,release_id:release,limit:String(limit)});
   const response=await fetch('/api/v2/search?'+params);
   if(!response.ok)throw new Error('Gene search unavailable');
   const data:{release_id:string,matches:CatalogueGene[]}=await response.json();
   if(data.release_id!==release)throw new Error('Gene search release mismatch');
   return data.matches;
  })().catch(error=>{cache.delete(key);throw error;}));
 }
 return cache.get(key)!;
}
