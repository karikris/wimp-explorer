<?php
declare(strict_types=1);
namespace Wimp\Shared;
require_once __DIR__.'/assembly.php';
require_once __DIR__.'/relationships.php';
const ANNOTATION_SOURCES=['WIMP curated','Nix','Weissmann 2021','Locus','Source identifier','Mercator4','Arabidopsis best hit','Swiss-Prot','Assembly','MaizeGDB v4','RefGen_5','OrthoFinder'];

function annotationWords(string $term):array {
    preg_match_all('/[\p{L}\p{N}]+/u',normalized($term),$matches);
    return $matches[0];
}

function annotationSpelling(string $term):string {
    return strtr(normalized($term),['.'=>'-',';'=>'-','_'=>'-']);
}

function suggestionFamilies(Store $store,array $lists):array {
    $missing=[];
    foreach($lists as $rows)foreach($rows as $row){
        if(!array_key_exists('orthogroup_id',$row))$missing[$row['gene_id']]=true;
    }
    $families=[];
    if(isset($store->manifest['relationship_contract'])){
        foreach(array_chunk(array_keys($missing),500) as $ids){
            foreach(familyMemberships($store,$ids) as $m){
                $parts=explode(':',$m['group_id']);
                $families[$m['gene_id']]=end($parts);
            }
        }
    }
    foreach($lists as $i=>$rows){
        $anchors=[];
        foreach($rows as $j=>$row){
            $gene=$row['gene_id'];
            $family=$row['orthogroup_id']??$families[$gene]??null;
            $lists[$i][$j]['orthogroup_id']=$family;
            $lists[$i][$j]['orthologue_anchor']=$family===null?$gene:($anchors[$family]??=$gene);
        }
    }
    return $lists;
}

function similarGeneMatches(Store $store,array $ids):array {
    $fields=$store->manifest['annotation_catalogue']['search_fields'];
    $species=array_keys(expressionSpecies());
    $sql=str_replace(['__IDS__','__SPECIES__'],[marks($ids),marks($species)],file_get_contents(__DIR__.'/similar-genes.sql'));
    $args=[array_search('Arabidopsis best hit',ANNOTATION_SOURCES,true),array_search('arabidopsis_agi',$fields,true),array_search('arabidopsis_symbol',$fields,true)];
    [$rows]=suggestionFamilies($store,[$store->query($sql,[...$args,...$ids,...$species])]);
    foreach($rows as &$r)unset($r['orthologue_anchor']);
    return $rows;
}

function suggestionFields(Store $store,array $rows):array {
    $ids=[];
    foreach($rows as $i=>$row){
        if(($row['mapping_status']??'')!=='reference_only')$ids[$row['gene_id']][]=$i;
    }
    if(!$ids)return $rows;
    $fields=$store->manifest['annotation_catalogue']['search_fields'];
    $template=file_get_contents(__DIR__.'/suggestion-fields.sql');
    foreach(array_chunk(array_keys($ids),500) as $batch){
        $sql=str_replace(['__CATALOGUE__','__IDS__'],['wimp_gene_search',marks($batch)],$template);
        foreach($store->query($sql,[array_search('mercator_family',$fields,true),...$batch]) as $values){
            $locus=$values['gene_id'];unset($values['gene_id']);
            foreach($ids[$locus] as $i)$rows[$i]=array_replace($rows[$i],$values);
        }
    }
    return $rows;
}

function annotationResolution(Store $store,string $input,bool $pending):?array {
    if(str_starts_with(strtolower(trim($input)),'zm00001eb'))return assemblyResolution($store,$input)??['input'=>$input,'status'=>'unknown','candidates'=>[]];
    $hits=annotationMatches($store,$input,12);
    if(!$hits)return null;
    $exact=array_values(array_filter($hits,fn($r)=>$r['match_type']==='exact symbol'));
    if(!$pending && count($exact)===1)return ['input'=>$input,'status'=>'resolved','candidates'=>$exact];
    return ['input'=>$input,'status'=>'ambiguous','candidates'=>$hits];
}

function annotationMatches(Store $store,string $term,int $limit):array {
    $words=array_values(array_unique(annotationWords($term)));
    $key=implode(' ',annotationWords(str_replace(['.',';','_','-'],'',$term)));
    if(preg_match('/^[0-9]+(?:\.[0-9]+)+$/D',trim($term))){$key=trim($term);$words=[$key];}
    if(!$words || $key==='')return [];
    $typed=($store->manifest['annotation_index']??0)>=3;
    $assembly=($store->manifest['annotation_index']??0)>=2;
    if($assembly && ($key==='zm00001e' || str_starts_with($key,'zm00001eb'))){
        $result=assemblyResolution($store,$term);
        $rows=array_slice(array_values(array_filter($result['candidates']??[],fn($r)=>!empty($r['resolved_wimp_id']))),0,$limit);
        [$rows]=suggestionFamilies($store,[$rows]);
        return $typed?suggestionFields($store,$rows):$rows;
    }
    $file=$typed?'annotation-fields-search.sql':'annotation-search.sql';
    $sql=str_replace(['__WORDS__','__LIMIT__'],[marks($words),(string)$limit],file_get_contents(__DIR__.'/'.$file));
    // A binary prefix range includes every suffix. The final character of the
    // normalised key is a letter or digit, so LIKE has no wildcard input.
    $sql=str_replace('t.skey>=? AND t.skey<?','t.skey LIKE ?',$sql);
    $spelling=annotationSpelling($term);
    $args=[$key,...($typed?[$spelling,$spelling]:[]),$key.'%',...$words,count($words)];
    if(!$typed)$args[]=$term;
    $rows=[];
    if($typed && preg_match('/^(zm00001d|sevir|sobic)([0-9]*(?:g[0-9]*)?)$/D',$key,$parts)){
        $prefix=['zm00001d'=>'Zm00001d','sevir'=>'SEVIR.','sobic'=>'Sobic.'][$parts[1]].strtoupper($parts[2]);
        $ids=str_replace('__LIMIT__',(string)$limit,file_get_contents(__DIR__.'/annotation-id-prefix.sql'));
        $rows=$store->query($ids,[$prefix,$prefix."\u{FFFF}",$key,$key]);
    }
    $idsOnly=count($rows)===$limit;
    if(!$idsOnly)$rows=$store->query(str_replace('__PHASE__','0',$sql),$args);
    if($typed && count($rows)<$limit){
        $seen=array_fill_keys(array_column($rows,'gene_id'),true);
        foreach($store->query(str_replace('__PHASE__','1',$sql),$args) as $description){
            if(!isset($seen[$description['gene_id']]))$rows[]=$description;
            if(count($rows)===$limit)break;
        }
    }
    if($assembly && !$idsOnly){
        $sql=str_replace(['__LIMIT__','t.term_key>=? AND t.term_key<?'],[(string)$limit,'t.term_key LIKE ?'],
            file_get_contents(__DIR__.'/annotation-assembly-aliases.sql'));
        $aliases=$store->query($sql,[$key,$spelling,$spelling,$key.'%']);
        if($aliases){
            $rank=fn($r)=>[(int)$r['tier'],$typed && annotationSpelling($r['term'])!==$spelling,
                $typed?(int)$r['field']:0,(int)$r['src'],$r['gene_id']];
            $hits=array_merge($rows,$aliases);
            usort($hits,fn($a,$b)=>$rank($a)<=>$rank($b));
            $byLocus=[];
            foreach($hits as $hit)$byLocus[$hit['gene_id']]??=$hit;
            $rows=array_slice(array_values($byLocus),0,$limit);
        }
    }
    $sources=ANNOTATION_SOURCES;
    foreach($rows as &$row){
        $row['names']=decoded($row['names_json']);
        $row['match_source']=$sources[(int)$row['src']];
        $row['match_type']=['exact symbol','symbol prefix','description'][(int)$row['tier']];
        $row['match_term']=$row['term'];
        if($typed){
            $row['match_field']=$store->manifest['annotation_catalogue']['search_fields'][(int)$row['field']];
        }
        unset($row['field'],$row['tier'],$row['term'],$row['src'],$row['names_json']);
    }
    unset($row);
    [$rows]=suggestionFamilies($store,[$rows]);
    return $typed?suggestionFields($store,$rows):$rows;
}

function annotationReview(Store $store):array {
    if(($store->manifest['annotation_index']??0)>=2){
        $where=[];$args=[];
        foreach(['species','annotation_source','gene'] as $param){
            $value=$_GET[$param]??'';
            if(!is_string($value))throw new HttpError(422,'Invalid annotation filter');
            if($value!==''){
                $column=['species'=>'species','annotation_source'=>'display_label_source','gene'=>'gene_id'][$param];
                $where[]="$column=?";$args[]=$value;
            }
        }
        $flag=$_GET['flag']??'';
        if($flag==='missing')$where[]='display_label IS NULL';
        elseif($flag==='review')$where[]='JSON_LENGTH(annotation_review_flags)>0';
        elseif($flag==='clear')$where[]='JSON_LENGTH(annotation_review_flags)=0';
        elseif($flag==='untested')$where[]='annotation_review_flags IS NULL';
        elseif(in_array($flag,['v4_v5_symbol_disagreement','v4_v5_mapping_ambiguous','mapping_sources_disagree','protein_sequence_changed',
            'species_name_disagreement','isoform_annotation_disagreement','orthology_donors_disagree'],true)){
            $where[]='JSON_CONTAINS(annotation_review_flags,JSON_QUOTE(?))';$args[]=$flag;
        }elseif($flag!=='')throw new HttpError(422,'Unknown annotation review flag');
        $offset=filter_var($_GET['offset']??0,FILTER_VALIDATE_INT,['options'=>['min_range'=>0,'max_range'=>1000000]]);
        if($offset===false)throw new HttpError(422,'Invalid offset');
        $cols='gene_id,species,nix_annotation,weissmann_annotation,refgen_5_annotation,maizegdb_v4_annotation,arabidopsis_best_hit,swiss_prot_name,mercator_family,orthology_annotation,display_label,display_label_source,annotation_review_flags,comparisons_evaluated';
        $rows=$store->query("SELECT $cols FROM wimp_gene_search ".($where?'WHERE '.implode(' AND ',$where):'').' ORDER BY gene_id LIMIT 51 OFFSET '.$offset,$args);
        foreach($rows as &$r)foreach(['annotation_review_flags','comparisons_evaluated'] as $k)$r[$k]=$r[$k]===null?null:decoded($r[$k]);
        return ['release_id'=>$store->manifest['release_id'],'rows'=>array_slice($rows,0,50),'more'=>count($rows)>50];
    }
    $where=[];$args=[];
    foreach(['species','annotation_source'] as $key)if(is_string($_GET[$key]??null)&&$_GET[$key]!==''){
        $where[]="$key=?";$args[]=$_GET[$key];
    }
    if(($_GET['flag']??'')==='review')$where[]='review=1';
    if(($_GET['flag']??'')==='missing')$where[]="annotation_source=''";
    if(is_string($_GET['gene']??null)&&$_GET['gene']!==''){$where[]='gene_id=?';$args[]=$_GET['gene'];}
    $offset=filter_var($_GET['offset']??0,FILTER_VALIDATE_INT,['options'=>['min_range'=>0,'max_range'=>1000000]]);
    if($offset===false)throw new HttpError(422,'Invalid offset');
    $rows=$store->query('SELECT component,description,swiss,gene_id,species,annotation_source,review FROM ann_gene '.($where?'WHERE '.implode(' AND ',$where):'').' ORDER BY gene_id LIMIT 51 OFFSET '.$offset,$args);
    return ['rows'=>array_slice($rows,0,50),'more'=>count($rows)>50,'release_id'=>$store->manifest['release_id']];
}
