<?php
declare(strict_types=1);
namespace Wimp\Shared;

function assemblyResolution(Store $st,string $input):?array {
    if(!preg_match('/^Zm00001eb([0-9]{6})(?:@([^@]+))?$/iD',trim($input),$match))return null;
    $v5='Zm00001eb'.$match[1];$selected=$match[2]??null;
    $model=$st->query('SELECT * FROM wimp_maize_v5_models WHERE v5_gene_id=?',[$v5])[0]??null;
    if(!$model)return null;
    $edges=$st->query('SELECT e.*,g.description,g.names_json FROM wimp_maize_v4_v5 e
        JOIN ann_gene g ON g.gene_id=e.v4_gene_id WHERE e.v5_gene_id=? ORDER BY e.v4_gene_id',[$v5]);
    $candidates=[];
    foreach($edges?:[null] as $edge){
        $locus=$edge['v4_gene_id']??null;
        if($selected!==null && ($locus===null || strcasecmp($selected,$locus)!==0))continue;
        $mapping=$edge['mapping_status']??'reference_only';
        $explicit=$locus && ($selected!==null || $mapping!=='approved');
        $candidates[]=['gene_id'=>$locus??$v5,'species'=>'Zm','v5_gene_id'=>$v5,'resolved_wimp_id'=>$locus,
            'selection_id'=>$explicit?$v5.'@'.$locus:$v5,'mapping_status'=>$mapping,
            'mapping_sources'=>array_keys(array_filter(['Pan-genes'=>(int)($edge['pan_genes']??0),'MaizeMine'=>(int)($edge['maizemine']??0)])),
            'protein_exact'=>isset($edge['protein_exact'])?(bool)$edge['protein_exact']:null,
            'description'=>$edge['description']??$model['full_name']??$model['accepted_symbol']??'',
            'names'=>decoded($edge['names_json']??$model['raw_symbols']),
            'method'=>'assembly_lookup','match_source'=>'RefGen_5','match_field'=>'id','match_type'=>'exact symbol',
            'match_term'=>$v5,'orthologue_anchor'=>$locus??$v5];
        if(!$edge)$candidates[array_key_last($candidates)]+=['symbol'=>$model['accepted_symbol'],'gene_name'=>$model['full_name'],
            'symbol_source'=>$model['accepted_symbol']?'RefGen_5':null,'gene_name_source'=>$model['full_name']?'RefGen_5':null,
            'swiss_prot_name'=>null,'mercator_family'=>null];
    }
    if(!$candidates)return ['input'=>$input,'status'=>'unknown','candidates'=>[]];
    $single=count($candidates)===1;
    $mapping=$single?$candidates[0]['mapping_status']:'ambiguous';
    $status=$single && ($selected!==null || $mapping==='approved')?'resolved':($mapping==='reference_only'?'reference_only':'ambiguous');
    return ['input'=>$input,'status'=>$status,'candidates'=>$candidates,'mapping_status'=>$selected!==null?'explicit_selection':$mapping,
        'v5_gene_ids'=>[$v5],'resolved_wimp_ids'=>$status==='resolved'?[$candidates[0]['gene_id']]:[],
        'mapping_sources'=>$single?$candidates[0]['mapping_sources']:[]];
}

function canonicalAssemblyLinks(Store $st,array $rows):array {
    $genes=[];
    foreach($rows as $r)if($r['status']==='resolved' && !isset($r['mapping_status'])){
        foreach($r['candidates'] as $c)if($c['species']==='Zm')$genes[$c['gene_id']]=true;
    }
    if(!$genes)return $rows;
    $keys=array_keys($genes);
    $pairs=array_column($st->query('SELECT v4_gene_id,v5_gene_id FROM wimp_maize_v4_v5 WHERE auto_lookup=1 AND v4_gene_id IN ('.marks($keys).')',$keys),'v5_gene_id','v4_gene_id');
    foreach($rows as &$r)if($r['status']==='resolved' && !isset($r['mapping_status'])){
        $found=[];
        foreach(array_unique(array_column($r['candidates'],'gene_id')) as $g)if(isset($pairs[$g]))$found[]=['v4_gene_id'=>$g,'v5_gene_id'=>$pairs[$g]];
        if($found){$r['verified_maize_pairs']=$found;$r['v5_gene_ids']=array_column($found,'v5_gene_id');$r['mapping_sources']=['Pan-genes','MaizeMine'];}
    }
    return $rows;
}

function lookupProvenance(array $r):array {
    $requested=$r['input'];$explicit=($r['mapping_status']??'')==='explicit_selection';
    $route=['requested_id'=>$explicit?explode('@',$requested,2)[0]:$requested,'selection_id'=>$requested,'resolved_wimp_ids'=>$r['resolved_wimp_ids']??($r['status']==='resolved'?array_values(array_unique(array_column($r['candidates'],'gene_id'))):[]),
        'v5_gene_ids'=>$r['v5_gene_ids']??[],'verified_maize_pairs'=>$r['verified_maize_pairs']??[],'mapping_status'=>$r['mapping_status']??($r['status']==='resolved'?'canonical':$r['status']),'mapping_sources'=>$r['mapping_sources']??[]];
    if($r['status']==='resolved'){
        $route['matched_symbol']=null;
        foreach($r['candidates'] as $c){
            if(($c['method']??'')==='curated_symbol'){
                $route['matched_symbol']=$c['matched_symbol']??$requested;
                break;
            }
            if(($c['match_type']??'')==='exact symbol' && in_array($c['match_field']??'',['symbol','arabidopsis_symbol'],true)){
                $route['matched_symbol']=$c['match_term'];
                break;
            }
        }
    }
    return $route;
}

function evidenceResolutions(Store $st,array $ids):array {
    $rows=$st->resolve($ids);
    if(($st->manifest['annotation_index']??0)<2)return $rows;
    $result=[];$seen=[];
    foreach($rows as $r){
        $p=lookupProvenance($r);
        $targets=$p['resolved_wimp_ids'];sort($targets,SORT_STRING);
        $key=$r['status']==='resolved' && $targets?json_encode($targets,JSON_THROW_ON_ERROR):null;
        if($key!==null && isset($seen[$key])){
            $result[$seen[$key]]['lookup_provenance'][]=$p;
        }else{
            if($key!==null)$seen[$key]=count($result);
            $result[]=$r+['lookup_provenance'=>[$p]];
        }
    }
    return $result;
}


function exportLookup(array $routes,array $identifiers=[]):array {
    if(count($routes)>1 && $identifiers){
        $order=array_flip(array_unique($identifiers));
        usort($routes,fn($a,$b)=>($order[$a['selection_id']]??PHP_INT_MAX)<=>($order[$b['selection_id']]??PHP_INT_MAX));
    }
    $unique=fn($k)=>array_values(array_unique(array_merge([], ...array_column($routes,$k))));
    return ['requested_identifiers'=>array_values(array_unique(array_column($routes,'requested_id'))),'resolved_wimp_ids'=>$unique('resolved_wimp_ids'),
        'v5_gene_ids'=>$unique('v5_gene_ids'),'mapping_status'=>array_values(array_unique(array_column($routes,'mapping_status'))),
        'lookup_provenance'=>$routes];
}
