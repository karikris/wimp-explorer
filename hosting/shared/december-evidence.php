<?php
declare(strict_types=1);
namespace Wimp\Shared;

function decemberPolicy():array {
    static $policy;
    if($policy!==null)return $policy;
    $file=__DIR__.'/december-contributors.json';
    $candidate=decoded(file_get_contents(is_file($file)?$file:__DIR__.'/../../src/wimp/december-contributors.json'));
    foreach(['revision','dataset','locus','preferred_feature'] as $field){
        if(!is_string($candidate[$field]??null) || $candidate[$field]==='')throw new \RuntimeException('Incomplete scientific contributor policy');
    }
    return $policy=$candidate;
}

function decemberSummary(array $rows):array {
    $policy=decemberPolicy();
    $by=[];
    foreach($rows as $row){
        if(summaryEligible($row) && $row['effect_semantics']==='direct' && displayable($row,'effect'))
            $by[$row['dataset_id']][$row['observation_id']]=$row;
    }
    $dataset=$policy['dataset'];$locus=$policy['locus'];
    $target=array_filter($by[$dataset]??[],fn($r)=>in_array($locus,$r['gene_ids'],true));
    $preferred=null;$hasAbundance=false;
    foreach($target as $id=>$row){
        if($row['feature_id']===$policy['preferred_feature'] && ($preferred===null || strcmp($id,$preferred)<0))$preferred=$id;
        if($row['m']!==null || $row['bs']!==null)$hasAbundance=true;
    }
    if($preferred!==null || !$hasAbundance)foreach($target as $id=>$row){
        if($id!==$preferred && !array_diff($row['gene_ids'],[$locus]))unset($by[$dataset][$id]);
    }
    $chosen=[];$values=[];
    foreach($by as $observations){
        if(!$observations)continue;
        array_push($chosen,...array_values($observations));
        $values[]=array_sum(array_column($observations,'effect'))/count($observations);
    }
    $n=count($values);$mean=$n?array_sum($values)/$n:null;$se=null;
    if($n>1) $se=sqrt(array_sum(array_map(fn($x)=>($x-$mean)**2,$values))/($n-1))/sqrt($n);
    return ['n'=>$n,'mean'=>$mean,'se'=>$se,'observation_ids'=>array_column($chosen,'observation_id')];
}
function decemberBezMean(array &$result,array $selection,string $view):void {
 if($view!=='direct_M_BS')return;
 $eligible=array_values(array_filter($result['points'],fn($p)=>$p['effect_semantics']==='direct'&&displayable($p,'effect')));
 $without=array_values(array_filter($eligible,fn($p)=>$p['dataset_id']!=='bez'));
 $single=array_values(array_filter($eligible,fn($p)=>$p['dataset_id']==='bez'&&summaryEligible($p)));
 $baseline=decemberSummary($without);
 $result['summary']=decemberSummary($eligible);
 $sourceRows=[];$published=[];$sourceGenes=[];
 foreach($result['points'] as $point)if($point['dataset_id']==='bez'){
  $raw=is_string($point['source_json'])?decoded($point['source_json']):$point['source_json'];
  $sourceRows[$point['feature_id']]=$raw;$sourceGenes[]=$point['feature_id'];
  if(($raw['Published_log2_BS_over_M']??null)!==null){
   $publishedEffect=orientEffects(['effect_semantics'=>'direct','effect'=>$raw['Published_log2_BS_over_M']]);
   $published[]=array_merge($point,[
    'cluster'=>$raw['Published_marker_list'],'q'=>null,
    'observation_id'=>'workbook-published:'.$point['feature_id']],$publishedEffect);
  }
 }
 $mean=$single?array_sum(array_column($single,'effect'))/count($single):null;
 $contributors=array_fill_keys($result['summary']['observation_ids'],true);
 foreach($result['points'] as &$point)$point['contributes_to_summary']=isset($contributors[$point['observation_id']]);unset($point);
 $baselineIds=array_fill_keys($baseline['observation_ids'],true);
 $datasetValues=[];foreach($without as $point)if(isset($baselineIds[$point['observation_id']]))$datasetValues[$point['dataset_id']][]=$point['effect'];
 $result['local_diagnostic']=[
  'status'=>$single?'included':'no_recomputed_effect',
  'baseline_summary'=>$baseline,'preview_summary'=>$result['summary'],'contribution_mean'=>$mean,
  'source_gene_ids'=>$sourceGenes,'source_rows'=>(object)$sourceRows,'published_cluster_points'=>$published,
  'baseline_dataset_values'=>(object)array_map(fn($v)=>array_sum($v)/count($v),$datasetValues),
  'source'=>['source_file'=>'Bezrutczyk_2021_re-analysis.xlsx',
   'source_sheet'=>'Data_BS_vs_M','effect_column'=>EFFECT_COLUMN,'units'=>EFFECT_ORIENTATION,
   'source_effect_column'=>'log2_BS_over_M','source_units'=>'log2(BS/M)'],
  'display_policy'=>'one_point_per_source_observation',
 ];
}
