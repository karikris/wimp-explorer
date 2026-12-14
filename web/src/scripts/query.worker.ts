// The worker owns the unfiltered records. Only the current selection is sent to the UI.
import {comparisonGroups,homologGroups,matchReason,type ReferenceHit,type FamilyMember,type FamilyLocus,type AnnotationMatch} from './annotation-comparison';
import {markAvailability,supportsAbundance,usableValue,type CoverageMeasurement} from './mark-availability';
import {contributorPolicyRevision,datasetTests,decemberDatasetMeans,moments,type DatasetTests} from './dataset-statistics';
import type {Point} from './plot';
type Row = Record<string, any>;
const cache = new Map<
  string,
  { result: Row; measurements: (Row & CoverageMeasurement)[]; hits: ReferenceHit[]; members:FamilyMember[]; anchors:FamilyLocus[]; bytes: number }
>();
let cachedBytes = 0,
  generation = 0;
let active: AbortController | undefined;
const visible = (p: Row) =>
  p.effect_display_eligible !== false && usableValue(p.effect,p.status);

function selectedResult(
  r: Row,
  datasets: Set<string>,
  species: Set<string>,
  excluded: Set<string>,
  overlay: boolean,
  comparison: boolean,
):Row {
  const direct = new Set(r.direct_loci || []);
  const genes = new Map<string, Row>(
    (r.genes || []).map((g: Row) => [g.gene_id, g]),
  );
  const points: Point[] = [];
  for (const p of r.points) {
    const ids = p.gene_ids.filter((g: string) => !excluded.has(g));
    if (!datasets.has(p.dataset_id) || !species.has(p.species) || !ids.length)
      continue;
    const eligible = ids.some((g: string) => direct.has(g));
    if (!eligible && !overlay) continue;
    points.push({
      ...p,
      gene_ids: ids.filter((g: string) => overlay || direct.has(g)),
      family_overlay: !eligible,
      family_relationship: eligible
        ? ''
        : Array.from(
            new Set(ids.map((g: string) => genes.get(g)?.relationship)),
          ).join(' / '),
      contributes_to_summary: false,
    });
  }
  let tests:DatasetTests|undefined;
  let summary;
  if(comparison){
    summary=moments([]);
  }else if(r.evidence_policy==='december-8020'){
    const directPoints=points.filter(p=>!p.family_overlay).map(p=>({...p,gene_ids:p.gene_ids.filter(id=>direct.has(id))}));
    const directDatasets=decemberDatasetMeans(directPoints,id=>genes.get(id)?.species);
    const used=new Set(directDatasets.flatMap(d=>d.sources.map(s=>s.observation)));
    for(const p of points)p.contributes_to_summary=used.has(p.observation_id);
    tests=datasetTests(directDatasets);
    const {mean,se,n}=tests.all;
    summary={mean,se,n};
  }else{
    const contributors=points.filter(p=>visible(p));
    for(const p of contributors)p.contributes_to_summary=true;
    summary=moments(contributors.map(p=>p.effect!));
  }
  const sourceIds = new Set(points.map((p) => p.observation_id));
  const translation_effects = (r.translation_effects || []).filter((p: Row) =>
    sourceIds.has(p.observation_id.replace(/:TE$/, '')),
  );
  return {
    ...r,
    translation_effects,
    points,
    summary: {
      ...summary,
      ...(tests && {tests}),
      observation_ids: points.filter(p=>p.contributes_to_summary).map(p=>p.observation_id),
    },
  };
}

self.onmessage = async ({ data }) => {
  const current = ++generation;
  active?.abort();
  active = new AbortController();
  const signal=active.signal;
  const { selection: s, id, bootstrap } = data;
  try {
    const available:string[]=s.available_datasets;
    const selection=s.selection_provenance;
    const cachePolicy=JSON.stringify([s.active_selection_revision,available]);
    const key = (name:string,locusOnly=false) => JSON.stringify([s.release_id,s.mapping_release||"",s.plot_label_revision||"",s.contributor_policy_revision||"",cachePolicy,name,locusOnly]);
    const matchesRevision=(raw:Row)=>raw.selection_provenance?.release_id===s.release_id &&
      raw.evidence?.selection_provenance?.selection_revision===raw.selection_provenance.selection_revision &&
      raw.evidence.selection_provenance.release_id===s.release_id &&
      raw.evidence.selection_provenance.selection_mode==='explicit' &&
      JSON.stringify(raw.evidence.selection_provenance.datasets)===JSON.stringify(available) &&
      raw.selection_provenance.selection_revision===s.active_selection_revision &&
      raw.selection_provenance.selection_mode==='explicit' &&
      JSON.stringify(raw.selection_provenance.datasets)===JSON.stringify(available) &&
      (raw.plot_label_revision||'')===(s.plot_label_revision||'') &&
      (raw.contributor_policy_revision||'')===(s.contributor_policy_revision||'') &&
      (!raw.evidence?.results?.some((r:Row)=>r.evidence_policy==='december-8020') || raw.contributor_policy_revision===contributorPolicyRevision);
    const queries=[...new Set<string>(s.identifiers)];
    async function loadEntries(names:string[],locusOnly=false){
      const missing=names.filter(name=>!cache.has(key(name,locusOnly)));
      const chunks: string[][] = [];
      for (let i = 0; i < missing.length; i += 4)
        chunks.push(missing.slice(i, i + 4));
      for (const chunk of chunks) {
        let raw;
        if (!locusOnly && bootstrap && chunks.length === 1) {
          try {
            const res = await fetch(bootstrap, { signal });
            if (res.ok && res.body)
              raw = await new Response(
                res.body.pipeThrough(new DecompressionStream('gzip')),
              ).json();
          } catch (e) {
            if (signal.aborted) throw e;
          }
        }
        if (raw && !matchesRevision(raw)) raw=undefined;
        if (raw && s.with_comparisons && (!Array.isArray(raw.comparison_family_members) || !Array.isArray(raw.comparison_family_anchors))) raw=undefined;
        if (!raw) {
          const res = await fetch('/api/v2/query', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({
              identifiers: chunk,
              datasets: available,
              release_id: s.release_id,
              ...(locusOnly?{related:false}:{include_comparison_support:s.with_comparisons}),
            }),
            signal,
          });
          if (!res.ok)throw Error((await res.json().catch(()=>null))?.detail || 'Query failed (HTTP '+res.status+')');
          raw = await res.json();
        }
        if (current !== generation) return;
        if (raw.evidence.release_id !== s.release_id || !matchesRevision(raw))
          throw Error('Release changed; refresh the page');
        const hits:ReferenceHit[]=raw.comparison_hits||[];
        const familyMembers:FamilyMember[]=[...hits,...(raw.comparison_family_members || [])];
        const familyAnchors:FamilyLocus[]=raw.comparison_family_anchors||[];
        const hitsById=new Map(hits.map(hit=>[hit.gene_id,hit]));
        for (const result of raw.evidence.results) {
          // A shared source observation can map to different loci for each query.
          const lociByObservation = new Map<string, string[]>(
            result.points.map((p: Row) => [p.observation_id, p.gene_ids]),
          );
          const measurements = raw.measurements
            .filter((m: Row) => m.observation_id ? lociByObservation.has(m.observation_id) :
              m.gene_ids?.some((id:string)=>result.family_loci?.includes(id)||result.direct_loci?.includes(id)))
            .map((m: Row) => ({
              ...m,
              gene_ids: lociByObservation.get(m.observation_id)??m.gene_ids,
            }));
          const referenceIds=new Set((result.seed_genes||[]).map((id:string)=>hitsById.get(id)?.agi));
          const peers=hits.filter(hit=>referenceIds.has(hit.agi));
          if(!locusOnly && result.status==='resolved' && Array.isArray(raw.comparison_hits)){
            result.homolog_groups=homologGroups(result,peers);
          }
          const families=new Set(peers.map(hit=>hit.orthogroup_id));
          const members=familyMembers.filter(member=>families.has(member.orthogroup_id));
          const anchors=familyAnchors.filter(member=>families.has(member.orthogroup_id));
          const bytes = 2 * JSON.stringify([result, measurements, peers, members, anchors]).length;
          const routes: Row[] = result.lookup_provenance || [{requested_id:result.input}];
          for(const route of routes){
            const k=key(route.selection_id||route.requested_id,locusOnly);
            const single=result.lookup_provenance?{...result,input:route.selection_id||route.requested_id,lookup_provenance:[route]}:result;
            cachedBytes-=cache.get(k)?.bytes||0;
            cache.set(k,{result:single,measurements,hits:peers,members,anchors,bytes});
            cachedBytes+=bytes;
          }
        }
      }
    }
    await loadEntries(queries);
    if (signal.aborted) return;
    const requested: {name: string; match?: AnnotationMatch}[] = queries.map(name => ({name}));
    const primary=queries.map(input=>cache.get(key(input))!);
    const ds = new Set<string>(selection.datasets),
      sp = new Set<string>(s.species),
      ex = new Set<string>(s.excluded_loci);
    const resolved=primary.flatMap(({result})=>result.status==='resolved' ? [{
      input:result.input,seed_genes:result.seed_genes,evolutionary_groups:result.evolutionary_groups,
    }]:[]);
    const groups=comparisonGroups(resolved,primary.flatMap(entry=>entry.hits),primary.flatMap(entry=>entry.members),primary.flatMap(entry=>entry.anchors));
    const primaryMarks=primary.map(({result,measurements})=>({result:{points:result.points,direct_loci:result.direct_loci,family_loci:result.family_loci},measurements}));
    const support=(abundance:boolean)=>markAvailability(primaryMarks,groups,ds,sp,ex,abundance,s.overlay,s.similar,s.similar_group);
    const effects=support(false), abundances=support(true);
    const activeSupport=s.plot==='abundance_dots'?abundances:effects;
    const {canAddFamily,group}=activeSupport;
    const controls=(mode:typeof effects)=>({canAddFamily:mode.canAddFamily,
      groups:mode.availableGroups.map(({id,name})=>({id,label:name+' · '+id})),selected:mode.group?.id});
    const overlay=s.overlay && canAddFamily;
    if(group){
      await loadEntries(group.genes.map(gene=>gene.gene_id),true);
      if(signal.aborted)return;
      for(const {coverage,...match} of group.genes)requested.push({name:match.gene_id,match});
    }
    const results: Row[] = [],
      options: Row[] = [],
      measurements = new Map<string, Row>();
    // Species and loci hidden by their checkboxes must remain available to reselect.
    const optionSpecies:Record<string,Set<string>>={dots:new Set(),heatmap:new Set(),abundance_dots:new Set(),homologs:new Set()};
    const filterOptions=Object.fromEntries(data.plots.map((p:Row)=>[p.id,{genes:new Set<string>(),datasets:new Set<string>()}]));
    const canonical=new Map<string,Row>();
    for (const {name,match} of requested) {
      const k = key(name,!!match),
        entry = cache.get(k)!;
      cache.delete(k);
      cache.set(k, entry);
      const result = selectedResult(entry.result, ds, sp, ex, !match && overlay, !!match);
      const reason = match ? matchReason(match) : '';
      if (match) {
        result.annotation_match = match;
        for (const point of result.points) {
          point.annotation_match = reason;
        }
        result.translation_effects = result.translation_effects.map((point: Row) => ({...point, annotation_match: reason}));
      }
      const seeds=entry.result.seed_genes;
      const dedup=entry.result.lookup_provenance && result.status==='resolved' && seeds?.length ? JSON.stringify([...seeds].sort()) : null;
      const prior=dedup?canonical.get(dedup):undefined;
      if(prior)prior.lookup_provenance.push(...result.lookup_provenance);
      else{
        if(result.lookup_provenance)result.lookup_provenance=[...result.lookup_provenance];
        results.push(result);
        if(dedup)canonical.set(dedup,result);
      }
      const allowedLoci=new Set(!match && overlay ? entry.result.family_loci : entry.result.direct_loci);
      // Keep supported family genes available to undo exclusions after an expansion clears.
      const candidateLoci=new Set(entry.result.family_loci);
      const inScope=(r:Row)=>r.gene_ids.some((id:string)=>allowedLoci.has(id));
      function filterOption(plot:string,row:Row){
        if(inScope(row))filterOptions[plot].datasets.add(row.dataset_id);
        if(ds.size && !ds.has(row.dataset_id))return;
        optionSpecies[plot].add(row.species);
        for(const id of row.gene_ids)if(candidateLoci.has(id))filterOptions[plot].genes.add(id);
      }
      for(const p of entry.result.points){
        if(p.gene_ids.some((id:string)=>candidateLoci.has(id)) && visible(p)){
          filterOption('dots',p);filterOption('heatmap',p);
        }
      }
      for(const m of entry.measurements){
        if(m.gene_ids.some((id:string)=>candidateLoci.has(id)) && supportsAbundance(m))filterOption('abundance_dots',m);
      }
      for (const g of entry.result.genes || []) {
        options.push(match?{...g,query:match.agi?'Annotation match':'Family member',relationship:reason}:{...g,query:name});
        if(result.evolutionary_groups?.length){
          optionSpecies.homologs.add(g.species);
          filterOptions.homologs.genes.add(g.gene_id);
        }
      }
      const matching = new Map(
        result.points.map((p: Row) => [p.observation_id, p]),
      );
      const loci = new Set(
        !match && overlay ? entry.result.family_loci : entry.result.direct_loci,
      );
      for (const m of entry.measurements) {
        const ids = m.gene_ids.filter((g: string) => loci.has(g) && !ex.has(g));
        if (!ds.has(m.dataset_id) || !sp.has(m.species) || !ids.length)
          continue;
        const row = measurements.get(m.measurement_id);
        const origin = matching.get(m.observation_id) as Row | undefined;
        if (row) {
          if (!row.requested_identifiers.includes(name))
            row.requested_identifiers.push(name);
          row.gene_ids = Array.from(new Set([...row.gene_ids, ...ids]));
        } else
          measurements.set(m.measurement_id, {
            ...m,
            gene_ids: ids,
            requested_identifiers: [name],
            family_relationship: origin?.family_relationship,
            annotation_match: reason,
          });
      }
    }
    // Keep an excluded comparison locus in Plants/Genes so it can be selected again.
    for(const candidate of groups)for(const gene of candidate.genes){
      if(ex.has(gene.gene_id) && !options.some(option=>option.gene_id===gene.gene_id)){
        for(const [dataset,plant,,mask] of gene.coverage??[]){
          for(const plot of ['dots','heatmap','abundance_dots']){
            if(!(mask&(plot==='abundance_dots'?6:1)))continue;
            filterOptions[plot].datasets.add(dataset);
            if(ds.size && !ds.has(dataset))continue;
            optionSpecies[plot].add(plant);filterOptions[plot].genes.add(gene.gene_id);
          }
        }
        const identity=cache.get(key(gene.gene_id,true))?.result.genes.find((g:Row)=>g.gene_id===gene.gene_id);
        options.push({gene_id:gene.gene_id,species:gene.species,plot_code:gene.plot_code,refgen_v5_symbol:gene.refgen_v5_symbol,...identity,
          query:gene.agi?'Annotation match':'Family member',relationship:matchReason(gene)});

      }
    }
    const wanted = new Set(requested.map(({name,match})=>key(name,!!match)));
    for (const [k, v] of cache) {
      if (cachedBytes <= 24 * 1024 * 1024) break;
      if (!wanted.has(k)) {
        cachedBytes -= v.bytes;
        cache.delete(k);
      }
    }
    const marks=results.flatMap(r=>r.points).filter(p=>visible(p));
    const cells=[...measurements.values()].filter(supportsAbundance);
    const families=results.filter(r=>r.status==='resolved' && r.evolutionary_groups?.length);
    const rows:Record<string,Row[]>={dots:marks,heatmap:marks,abundance_dots:cells,homologs:families};
    const plots=data.plots.filter((p:Row)=>rows[p.id]?.length);
    const plotSupport=Object.fromEntries(plots.map((p:Row)=>{
      const keys=(field:string)=>[...new Set(rows[p.id].map(row=>row[field]).filter(Boolean))].sort();
      return [p.id,{species:keys('species'),measurement_ids:keys('measurement_id'),observation_ids:keys('observation_id')}];
    }));
    if (current === generation)
      self.postMessage({
        id,
        value: {
          views: plots.length?[{ id: 'direct_M_BS', plots }]:[],
          plot_support:plotSupport,
          selected_view: 'direct_M_BS',
          selection_provenance: selection,
          evidence: { release_id: s.release_id, selection_provenance: selection, staging: false, results },
          measurements: Array.from(measurements.values()),
          comparison:{...controls(activeSupport),representative:group?.representative,plotHeading:group && group.name+' · Orthofamily: '+group.id,
            byPlot:{effects:controls(effects),abundances:controls(abundances)},genes:group?.genes.map(({coverage,...gene})=>gene)||[]},
          filter_options:Object.fromEntries(Object.entries(filterOptions).map(([plot,options])=>[plot,{
            gene_ids:[...options.genes].sort(),dataset_ids:[...options.datasets].sort(),
          }])),
          plant_options: [
            {
              id: 'direct_M_BS',
              genes: options,
              plots: data.plots.filter((p:Row)=>optionSpecies[p.id]?.size).map((p: Row) => ({
                ...p,
                species: [...optionSpecies[p.id]].sort(),
              })),
            },
          ],
        },
      });
  } catch (e) {
    if (current === generation) self.postMessage({ id, error: String(e) });
  }
};
