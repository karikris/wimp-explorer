<?php
declare(strict_types=1);
namespace Wimp\Shared;

function workbookBezMean(array &$result,array $selection,string $view):void {
 if($view!=='direct_M_BS')return;
 $eligible=array_values(array_filter($result['points'],fn($p)=>displayable($p,'effect')));
 $single=array_values(array_filter($eligible,fn($p)=>$p['dataset_id']==='bez'));
 $result['summary']=summary($eligible);
 $ids=array_fill_keys($result['summary']['observation_ids'],true);
 foreach($result['points'] as &$point)$point['contributes_to_summary']=isset($ids[$point['observation_id']]);unset($point);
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
 $result['local_diagnostic']=[
  'status'=>$single?'included':'no_recomputed_effect',
  'source_gene_ids'=>$sourceGenes,'source_rows'=>(object)$sourceRows,'published_cluster_points'=>$published,
  'source'=>['source_file'=>'Bezrutczyk_2021_re-analysis.xlsx',
   'source_sheet'=>'Data_BS_vs_M','effect_column'=>EFFECT_COLUMN,'units'=>EFFECT_ORIENTATION,
   'source_effect_column'=>'log2_BS_over_M','source_units'=>'log2(BS/M)'],
  'display_policy'=>'one_point_per_source_observation',
 ];
}
