<?php
declare(strict_types=1);
namespace Wimp\Shared;
function classifyFamily(array $payload,string $seed):array {
 $orthologs=[];foreach($payload['orthologs'] as $r)if(in_array($seed,$r['source_genes'],true))foreach($r['target_genes'] as $gene)$orthologs[$gene]=$r['relation'];
 $paralogs=[];foreach($payload['duplications'] as $d){$others=in_array($seed,$d['left'],true)?$d['right']:(in_array($seed,$d['right'],true)?$d['left']:[]);foreach($others as $gene)$paralogs[$gene][]=['node'=>$d['node'],'support'=>$d['support'],'kind'=>$d['kind']];}
 $labels=['ortholog'=>'predicted ortholog','paralog'=>'predicted paralog','family_member_unresolved'=>'relationship unresolved'];$out=[];
 foreach($payload['genes'] as $gene){$id=$gene['gene_id'];$kind=$id===$seed?'query':(isset($orthologs[$id])?'ortholog':(isset($paralogs[$id])?'paralog':'family_member_unresolved'));
 $out[]=array_merge($gene,['source_gene'=>$seed,'relationship_type'=>$kind,'relationship'=>$kind==='query'?'query / curated locus':$labels[$kind],'ortholog_types'=>isset($orthologs[$id])?[$orthologs[$id]]:[],'duplication_evidence'=>$paralogs[$id]??[],'run_id'=>$payload['run_id'],'group_id'=>$payload['group_id']]);}return $out;
}
function familyMemberships(Store $store, array $loci): array {
    if (!$loci) return [];
    // Use the native index to find candidates, then apply the catalogue's exact identifier collation.
    $keys = array_map(static fn(string $id): string => rtrim($id, ' '), $loci);
    $list = marks($keys);
    $sql = "SELECT gene_id,group_id FROM wimp_evolution_members
            WHERE gene_id IN ($list) AND gene_id COLLATE utf8mb4_bin IN ($list)
            ORDER BY gene_id COLLATE utf8mb4_bin";
    $members = $store->query($sql, [...$keys, ...$keys]);
    $prefix = $store->manifest['relationship_contract']['run_id'].':';
    foreach ($members as $member) {
        if (!str_starts_with($member['group_id'], $prefix))
            throw new EvidenceUnavailable('Family membership belongs to another inference run');
    }
    return $members;
}

function relationshipContext(Store $st,array $seeds):array {
 $members=familyMemberships($st,$seeds);$ids=array_values(array_unique(array_column($members,'group_id')));sort($ids,SORT_STRING);$payloads=[];
 if ($ids) {
     foreach ($st->query('SELECT group_id,payload FROM wimp_evolution_groups WHERE group_id IN ('.marks($ids).')', $ids) as $r) {
         $family = payload($r['payload']);
         if (($family['group_id'] ?? null) !== $r['group_id']
                 || ($family['run_id'] ?? null) !== $st->manifest['relationship_contract']['run_id'])
             throw new EvidenceUnavailable('Family payload differs from the relationship contract');
         $payloads[$r['group_id']] = $family;
     }
     if (count($payloads) !== count($ids)) throw new EvidenceUnavailable('Missing family payload');
 }
 $typed=[];foreach($members as $m)array_push($typed,...classifyFamily($payloads[$m['group_id']],$m['gene_id']));$legacy=[];
 foreach($typed as $r)if($r['relationship_type']==='ortholog')$legacy[]=['gene_id'=>$r['source_gene'],'related_gene_id'=>$r['gene_id'],'relation'=>$r['ortholog_types'][0],'group_id'=>$r['group_id']];
 usort($legacy,fn($a,$b)=>[$a['gene_id'],$a['related_gene_id'],$a['group_id']]<=>[$b['gene_id'],$b['related_gene_id'],$b['group_id']]);
 $genes=array_values(array_unique(array_merge($seeds,array_column(array_filter($typed,fn($r)=>$r['relationship_type']==='ortholog'),'gene_id'))));sort($genes,SORT_STRING);
 return ['typed_relationships'=>$typed,'relationships'=>$legacy,'group_ids'=>$ids,'gene_ids'=>$genes,'families'=>array_values($payloads)];
}
function annotateRelationships(array &$genes,array $context,array $seeds):void {
 foreach($genes as &$g){$matches=array_values(array_filter($context['typed_relationships'],fn($r)=>$r['gene_id']===$g['gene_id']));$g['relationship_by_seed']=$matches;$kinds=[];$types=[];
 foreach($matches as $r){if($r['source_gene']!==$r['gene_id'])$kinds[]=$r['relationship'];array_push($types,...$r['ortholog_types']);}
 $kinds=array_values(array_unique($kinds));sort($kinds,SORT_STRING);$types=array_values(array_unique($types));sort($types,SORT_STRING);
 $g['relationship']=in_array($g['gene_id'],$seeds,true)?'query / curated locus':(implode(' / ',$kinds)?:'relationship unresolved');$g['ortholog_types']=$types;}
}
