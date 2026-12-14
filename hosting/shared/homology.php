<?php
declare(strict_types=1);
namespace Wimp\Shared;
require_once __DIR__.'/relationships.php';

// Each bounded gzip frame is verified before streaming; packs avoid 150k hosted files.
function homologStream(string $root,string $group,string $name,?Store $st=null) {
    if(!preg_match('/^OG[0-9]{7}$/D',$group)||!in_array($name,['meta','genes','pairs','duplications'],true))throw new HttpError(422,'Invalid family asset');
    if($st?->manifest['prepared_reference']??false){
        $rows=$st->familyQuery("SELECT $name AS frame FROM wimp_family_frames WHERE family=?",[(int)substr($group,2)]);
        if(!$rows)throw new HttpError(404,'Family unavailable');
        $stream=fopen('php://temp','w+b');
        fwrite($stream,$rows[0]['frame']);rewind($stream);
        stream_filter_append($stream,'zlib.inflate',STREAM_FILTER_READ,['window'=>31]);
        return $stream;
    }
    $suffix=$name==='meta'?'.json.gz':'.jsonl.gz';$loose=$root.'/families/'.substr($group,0,5).'/'.$group.'/'.$name.$suffix;
    if(is_file($loose))return gzopen($loose,'r');
    $base=$root.'/packs/'.substr($group,-2);$indexFile=$base.'.json';
    if(!is_file($indexFile))throw new HttpError(404,'Family assets unavailable');
    $index=decoded(file_get_contents($indexFile));$frame=$index[$group][$name]??null;
    if(!$frame||!is_int($frame['offset'])||!is_int($frame['bytes'])||$frame['offset']<0||$frame['bytes']<1||$frame['bytes']>64*1024*1024||$frame['offset']+$frame['bytes']>filesize($base.'.bin'))throw new HttpError(409,'Invalid family asset index');
    $source=fopen($base.'.bin','rb');if(fseek($source,$frame['offset'])!==0)throw new HttpError(503,'Cannot seek family asset');
    $stream=fopen('php://temp/maxmemory:2097152','w+b');$hash=hash_init('sha256');$remaining=$frame['bytes'];
    while($remaining>0){$chunk=fread($source,min(65536,$remaining));if($chunk===false||$chunk==='')throw new HttpError(503,'Truncated family asset');$remaining-=strlen($chunk);hash_update($hash,$chunk);fwrite($stream,$chunk);}fclose($source);
    if(!hash_equals($frame['sha256'],hash_final($hash)))throw new HttpError(409,'Family asset integrity failed');
    rewind($stream);if(!stream_filter_append($stream,'zlib.inflate',STREAM_FILTER_READ,['window'=>31]))throw new HttpError(503,'Cannot read family asset');
    return $stream;
}
function homologLines($stream):array {$rows=[];while(($line=fgets($stream))!==false)$rows[]=decoded($line);fclose($stream);return $rows;}

function proteinClass(string $residue,string $anchor):string {
    $known='ACDEFGHIKLMNPQRSTVWYUO';
    if($residue==='-')return 'gap';
    if(!str_contains($known,$residue)||($anchor!=='-'&&!str_contains($known,$anchor)))return 'unknown';
    return $residue===$anchor?'same':'different';
}
function proteinOverview(string $sequence,string $anchor,int $bins=160):array {
    $length=strlen($sequence);$out=[];
    for($i=0;$i<min($bins,$length);$i++){
        $start=(int)floor($i*$length/min($bins,$length));$end=(int)floor(($i+1)*$length/min($bins,$length));
        $counts=['same'=>0,'different'=>0,'gap'=>0,'unknown'=>0];
        for($j=$start;$j<$end;$j++)$counts[proteinClass($sequence[$j],$anchor[$j])]++;
        $out[]=['start'=>$start,'end'=>$end,'counts'=>$counts];
    }
    return $out;
}
function homologCohort(Store $st):array {
    $release=$st->manifest['homology_assets_release']??$st->manifest['release_id'];if(!preg_match('/^[a-zA-Z0-9_-]+$/',$release))throw new HttpError(409,'Invalid release identity');
    $root=__DIR__.'/homology-'.$release;
    if(!isset($st->manifest['homology_cohort'])&&!is_file($root.'/cohort.json'))throw new HttpError(503,'Homolog assets are not installed for this release');
    $cohort=$st->manifest['homology_cohort']??decoded(file_get_contents($root.'/cohort.json'));
    $contract=$st->manifest['relationship_contract']??[];
    $available=array_column($cohort['plants'],'species');
    $ordered=$available;sort($ordered,SORT_STRING);
    $expected=$contract['inference_species']??[];sort($expected,SORT_STRING);
    if($cohort['run_id']!==($contract['run_id']??null)||$cohort['index_sha256']!==($contract['source_index_sha256']??null)
        ||count(array_unique($available))!==($contract['inference_species_count']??null)
        ||$ordered!==$expected) {
        throw new HttpError(409,'Homolog assets do not match the relationship release');
    }
    return [$root,$cohort];
}

// One immutable family per request. Filters and anchor changes operate on these
// rows in the browser and never need the pair or duplication frames.
function homologAlignment(Store $st):array {
    if(($_GET['release_id']??null)!==$st->manifest['release_id'])
        throw new HttpError(409,'Select the current release to load this alignment');
    $group=$_GET['group_id']??null;
    if($group===null){
        $gene=$_GET['gene']??null;
        if(!is_string($gene)||$gene===''||strlen($gene)>200)throw new HttpError(422,'Select a family or locus');
        $members=familyMemberships($st,[$gene]);
        if(!$members)throw new HttpError(404,'No OrthoFinder family for this locus');
        $group=explode(':',$members[0]['group_id']);
        $group=end($group);
    }
    if(!is_string($group)||!preg_match('/^OG[0-9]{7}$/D',$group))throw new HttpError(422,'Invalid family identifier');
    [$root,$cohort]=homologCohort($st);
    $stream=homologStream($root,$group,'meta',$st);
    $meta=decoded(stream_get_contents($stream));
    fclose($stream);
    if($meta['run_id']!==$cohort['run_id']||$meta['group_id']!==$group)
        throw new HttpError(409,'Family does not match the inference release');
    $rows=[];$width=null;
    $stream=homologStream($root,$group,'genes',$st);
    try {
        while(($line=fgets($stream))!==false){
            $row=decoded($line);
            $aligned=$row['aligned'];
            if($aligned!==null){
                $width??=strlen($aligned);
                if(strlen($aligned)!==$width)throw new HttpError(409,'Inconsistent alignment length');
            }
            $rows[]=['key'=>$row['species'].'_'.$row['gene'],'gene'=>$row['gene'],'species'=>$row['species'],'aligned'=>$aligned];
            if($aligned===null)$rows[array_key_last($rows)]['sequence']=$row['sequence'];
        }
    } finally {fclose($stream);}
    if(count($rows)!==$meta['genes'])throw new HttpError(409,'Incomplete family frame');
    $family=['release_id'=>$st->manifest['release_id'],'run_id'=>$meta['run_id'],'group_id'=>$group,
        'alignment_state'=>$meta['alignment_state'],'columns'=>$width??0,'tree'=>$meta['tree']??null,
        'cohort'=>array_map(fn($p)=>['species'=>$p['species'],'name'=>$p['name']],$cohort['plants']),'rows'=>$rows];
    if($st->plotLabels && ($_GET['plot_labels']??'')==='1'){
        $ids=array_column(array_filter($rows,fn($r)=>in_array($r['species'],array_keys(expressionSpecies()),true)),'gene');
        $codes=[];$copies=[];
        foreach(array_chunk(array_unique($ids),400) as $batch){
            $known=$st->query('SELECT gene_id FROM wimp_genes WHERE gene_id IN ('.marks($batch).')',$batch);
            foreach($st->plotLabels->attach($known) as $locus){
                $id=$locus['gene_id'];$codes[$id]=$locus['plot_code'];
                if(isset($locus['refgen_v5_symbol']))$copies[$id]=$locus['refgen_v5_symbol'];
            }
        }
        $family['plot_codes']=(object)$codes;
        $family['refgen_v5_symbols']=(object)$copies;
    }
    return $family;
}

function homologFamily(Store $st):array {
    $gene=$_GET['gene']??'';$offset=filter_var($_GET['offset']??'0',FILTER_VALIDATE_INT);
    $start=filter_var($_GET['start']??'0',FILTER_VALIDATE_INT);$width=filter_var($_GET['width']??'100',FILTER_VALIDATE_INT);
    if(!is_string($gene)||strlen($gene)>200||$offset===false||$offset<0||$start===false||$start<0||!in_array($width,[60,100,160],true))throw new HttpError(422,'Invalid homolog selection');
    if(($_GET['release_id']??$st->manifest['release_id'])!==$st->manifest['release_id'])throw new HttpError(409,'Release changed; refresh');
    $members=familyMemberships($st,[$gene]);
    $group=$members?substr($members[0]['group_id'],strrpos($members[0]['group_id'],':')+1):($_GET['group']??'');
    if(!is_string($group)||!preg_match('/^OG[0-9]{7}$/D',$group))throw new HttpError(404,'No nuclear OrthoFinder family for this identifier');
    [$root,$cohort]=homologCohort($st);
    $available=array_column($cohort['plants'],'species');
    $selection=$_GET['plants']??'Zm,Sb,Sv';
    if(!is_string($selection))throw new HttpError(422,'Invalid plants');
    $plants=$selection===''?[]:array_values(array_unique(explode(',',$selection)));
    if(array_diff($plants,$available))throw new HttpError(422,'Plant is outside this release’s inference cohort');
    $stream=homologStream($root,$group,'meta',$st);$meta=decoded(stream_get_contents($stream));fclose($stream);
    if(($meta['run_id']??null)!==$cohort['run_id']||($meta['group_id']??null)!==$group)throw new HttpError(409,'Homolog family does not match the inference run');
    $orthologs=[];$stream=homologStream($root,$group,'pairs',$st);
    while(($line=fgets($stream))!==false){
        $p=decoded($line);$left=decoded($p['left_genes']);$right=decoded($p['right_genes']);
        if(in_array($gene,$left,true))foreach($right as $g)$orthologs[$g]=true;
        if(in_array($gene,$right,true))foreach($left as $g)$orthologs[$g]=true;
    }fclose($stream);
    $paralogs=[];
    $stream=homologStream($root,$group,'duplications',$st);
    while(($line=fgets($stream))!==false){$d=decoded($line);$strip=fn($g)=>substr($g,strpos($g,'_')+1);$left=array_map($strip,decoded($d['left_genes']));$right=array_map($strip,decoded($d['right_genes']));$others=in_array($gene,$left,true)?$right:(in_array($gene,$right,true)?$left:[]);foreach($others as $g)$paralogs[$g][]=['node'=>$d['node'],'support'=>$d['support'],'kind'=>$d['kind']];}fclose($stream);
    $rows=[];$anchor=null;$i=0;$patterns=[];$stream=homologStream($root,$group,'genes',$st);
    while(($line=fgets($stream))!==false){
        $r=decoded($line);if($r['gene']===$gene)$anchor=$r;
        if(!in_array($r['species'],$plants,true))continue;
        if($r['aligned']!==null)$patterns[$r['sequence_sha256']]=substr($r['aligned'],$start,$width);
        if($i++>=$offset&&count($rows)<100)$rows[]=$r;
    }fclose($stream);
    if(!$anchor)throw new HttpError(422,'Anchor not in family');
    $anchorAligned=$anchor['aligned'];$occupancy=[];$conservation=[];
    if($anchorAligned!==null)for($j=0;$j<strlen(substr($anchorAligned,$start,$width));$j++){
        $counts=[];foreach($patterns as $p){$aa=$p[$j];if($aa!=='-')$counts[$aa]=($counts[$aa]??0)+1;}
        $occupancy[]=array_sum($counts);$knownCounts=array_filter($counts,fn($v,$k)=>str_contains('ACDEFGHIKLMNPQRSTVWYUO',$k),ARRAY_FILTER_USE_BOTH);
        $conservation[]=$knownCounts?max($knownCounts):0;
    }
    foreach($rows as &$r){
        $aligned=$r['aligned'];$r['alignment_window']=$aligned===null?null:substr($aligned,$start,$width);
        $r['residue_start']=$aligned===null?null:strlen(str_replace('-','',substr($aligned,0,$start)));
        $r['alignment_length']=$aligned===null?0:strlen($aligned);$r['protein_length']=strlen($r['sequence']);
        $r['overview']=$aligned===null||$anchorAligned===null?[]:proteinOverview($aligned,$anchorAligned);
        $r['raw_window']=$aligned===null?substr($r['sequence'],$start,$width):null;
        $r['relationship_type']=$r['gene']===$gene?'query':(isset($orthologs[$r['gene']])?'ortholog':(isset($paralogs[$r['gene']])?'paralog':'unresolved'));
        $r['relationship']=['query'=>'query','ortholog'=>'OrthoFinder predicted ortholog','paralog'=>'OrthoFinder predicted paralog','unresolved'=>'OrthoFinder family member; relationship unresolved'][$r['relationship_type']];
        $r['duplication_evidence']=$paralogs[$r['gene']]??[];unset($r['aligned'],$r['sequence']);
    }unset($r);
    $anchor['alignment_window']=$anchorAligned===null?null:substr($anchorAligned,$start,$width);
    $anchor['alignment_length']=$anchorAligned===null?0:strlen($anchorAligned);
    $anchor['residue_start']=$anchorAligned===null?0:strlen(str_replace('-','',substr($anchorAligned,0,$start)));
    unset($anchor['aligned'],$anchor['sequence']);
    return array_merge($meta,['release_id'=>$st->manifest['release_id'],'cohort'=>$cohort['plants'],'inference_plants'=>$available,'selected_plants'=>$plants,'filtered_genes'=>$i,'rows'=>$rows,'anchor'=>$anchor,'offset'=>$offset,'next_offset'=>$offset+count($rows)<$i?$offset+count($rows):null,'start'=>$start,'width'=>$width,'unique_patterns'=>count($patterns),'occupancy'=>$occupancy,'conservation'=>$conservation]);
}
