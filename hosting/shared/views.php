<?php
// Additive production API. v1 observations and summaries retain their contract.
declare(strict_types=1);
namespace Wimp\Shared;
require_once __DIR__.'/bezrutczyk.php';
function registry():array { return decoded(file_get_contents(is_file(__DIR__.'/visualisations.json')?__DIR__.'/visualisations.json':__DIR__.'/../../config/visualisations.json')); }
function datasetV2(array $d):array {
 $types=['RNA'=>'rna_seq','Ribo'=>'ribo_seq','Protein'=>'protein','Marker'=>'single_cell_rna'];
 return array_merge($d,['dataset_type'=>$d['dataset_type']??$types[$d['assay']]??'other','evidence_class'=>$d['evidence_class']??($d['assay']==='Marker'?'context':'direct_M_BS')]);
}
// A mask describes the marks a single immutable observation can supply in the expression views.
function observationMarkMask(array $row,array $dataset):int {
 if($dataset['evidence_class']!=='direct_M_BS')return 0;
 $tier=$row['qc_tier']??null;
 if($tier===null && str_starts_with($row['dataset_id'],'nix2026_ribaq_')){
  $source=$row['source_json'];
  if(is_string($source))$source=decoded($source);
  $tier=$source['qc_tier']??null;
 }
 $mask=$tier!=='T1'&&displayable($row,'effect')?1:0;
 if($row['effect_semantics']!=='marker'){
  if(displayable($row,'m'))$mask|=2;
  if(displayable($row,'bs'))$mask|=4;
 }
 return $mask;
}

function comparisonSupport(Store $st,array $seeds):array {
 $support=['comparison_hits'=>[],'comparison_family_members'=>[],'comparison_family_anchors'=>[]];
 if(!$seeds)return $support;
 require_once __DIR__.'/annotation-search.php';
 $hits=similarGeneMatches($st,$seeds);
 if(!$hits)return $support;
 // Keep direct reference hits distinct from additional expression loci in the same release-qualified group.
 $hitIds=array_column($hits,'gene_id');
 $covered=array_fill_keys($hitIds,true);$members=[];$firstByPlant=[];
 $anchors=[];
 foreach($hits as $hit)if($hit['orthogroup_id']!==null)$anchors[$hit['orthogroup_id']]=$hit['gene_id'];
 foreach(array_chunk(array_values($anchors),400) as $batch){
  $groups=array_column(familyMemberships($st,$batch),'group_id');
  if(!$groups)continue;
  $sql='SELECT m.gene_id,g.species,m.group_id FROM wimp_evolution_members m
        JOIN wimp_genes g ON g.gene_id=m.gene_id
        WHERE m.group_id IN ('.marks($groups).') ORDER BY CAST(m.gene_id AS BINARY)';
  foreach($st->query($sql,$groups) as $row){
   $id=$row['gene_id'];
   $parts=explode(':',$row['group_id']);
   $member=['gene_id'=>$id,'species'=>$row['species'],'orthogroup_id'=>end($parts)];
   // One canonical fallback per species, including family members without observations.
   $firstByPlant[$row['group_id'].'/'.$row['species']]??=$member;
   if(isset($covered[$id]))continue;
   $members[$id]=$member;
   $covered[$id]=true;
  }
 }
 $datasetIds=array_column($st->datasets,'dataset_id');
 $datasets=array_combine($datasetIds,array_map(__NAMESPACE__.'\\datasetV2',$st->datasets));
 $coverage=[];
 foreach(array_chunk(array_keys($covered),400) as $ids){
  $join=" FROM {$st->linkTable} l JOIN {$st->observationTable} o USING(observation_id) ";
  $where=' WHERE l.gene_id IN ('.marks($ids).') AND o.dataset_id IN ('.marks($datasetIds).')';
  $fields='SELECT DISTINCT l.gene_id,o.observation_id,o.dataset_id,o.species,o.block_id,o.record_index,';
  // Older prepared databases can serve the same projection from their indexed source blocks.
  try{
   $rows=$st->query($fields.'CASE WHEN o.record_index < OCTET_LENGTH(b.masks) THEN ORD(SUBSTRING(b.masks,o.record_index+1,1)) END mask'.$join.
    'LEFT JOIN wimp_observation_support b ON b.block_id=o.block_id AND b.release_id=?'.$where,
    [$st->manifest['release_id'],...$ids,...$datasetIds]);
  }catch(\PDOException $e){
   if(($e->errorInfo[1]??0)!==1146)throw $e;
   $rows=$st->query($fields.'NULL mask'.$join.$where,[...$ids,...$datasetIds]);
  }
  $missing=[];
  foreach($rows as $row)if($row['mask']===null){
   $block=$row['block_id'];$slot=$row['record_index'];$id=$row['observation_id'];
   if(isset($missing[$block][$slot]) && $missing[$block][$slot]!==$id)throw new \RuntimeException('Conflicting observation index');
   $missing[$block][$slot]=$id;
  }
  $masks=[];
  foreach($st->observationRecords($missing) as $row){
   $masks[$row['observation_id']]=isset($datasets[$row['dataset_id']])?observationMarkMask($row,$datasets[$row['dataset_id']]):0;
  }
  foreach($rows as $row){
   $mask=(int)($row['mask']??$masks[$row['observation_id']]);
   if($mask)$coverage[$row['gene_id']][]=[$row['dataset_id'],$row['species'],$row['observation_id'],$mask];
  }
 }
 $candidates=array_values($firstByPlant);
 $support['comparison_family_anchors']=$st->plotLabels?->attach($candidates)??$candidates;
 foreach($st->plotLabels?->attach($hits)??$hits as $hit)$support['comparison_hits'][]=$hit+['coverage'=>$coverage[$hit['gene_id']]??[]];
 foreach($members as $id=>$member)if(isset($coverage[$id]))$support['comparison_family_members'][]=$member+['coverage'=>$coverage[$id]];
 return $support;
}

function contributorRevision(Store $st):array {
 if(($st->manifest['evidence_policy']??null)!=='december-8020')return [];
 require_once __DIR__.'/december-evidence.php';
 return ['contributor_policy_revision'=>decemberPolicy()['revision']];
}
function metadataV2(Store $st):array {
 $species=$st->query('SELECT species,COUNT(*) gene_count FROM wimp_genes GROUP BY species ORDER BY species');
 $names=expressionSpecies();
 foreach($species as &$p)$p=array_merge($p,['name'=>$names[$p['species']]??$p['species'],'common_name'=>'','core'=>true,'reference_only'=>false,'evolutionary_group'=>null]);unset($p);
 $assets=$st->manifest['homology_assets_release']??$st->manifest['release_id'];
 $features=['prepared_query'=>(bool)($st->manifest['prepared_reference']??false),
            'homolog_workspace'=>isset($st->manifest['relationship_contract']) && (isset($st->manifest['homology_cohort']) || (preg_match('/^[a-zA-Z0-9_-]+$/D',$assets) && is_file(__DIR__.'/homology-'.$assets.'/cohort.json')))];
 return array_merge($st->publicManifest(),contributorRevision($st),['service_features'=>$features,'datasets'=>array_map(__NAMESPACE__.'\\datasetV2',$st->datasets),'species'=>$species,'plot_registry'=>registry(),'dataset_groups'=>[['group_id'=>'rna_seq','label'=>'Transcript expression'],['group_id'=>'ribo_seq','label'=>'Ribosome profiling'],['group_id'=>'protein','label'=>'Protein abundance'],['group_id'=>'single_cell_rna','label'=>'Single-cell RNA']]]);
}
function searchV2(Store $st):array {
 $q=$_GET['q']??'';$limit=$_GET['limit']??'12';
 if(!is_string($q)||preg_match('/^.{2,200}$/us',$q)!==1||!is_string($limit)||preg_match('/^[0-9]+$/',$limit)!==1||(int)$limit<1||(int)$limit>50)throw new HttpError(422,'Use 2–200 query characters and limit 1–50');
 $release=$_GET['release_id']??null;if($release!==null&&$release!==$st->manifest['release_id'])throw new HttpError(409,'Gene search release changed; refresh');
 if(!empty($st->manifest['annotation_index'])){
     require_once __DIR__.'/annotation-search.php';
     return ['release_id'=>$st->manifest['release_id'],'matches'=>annotationMatches($st,$q,(int)$limit)];
 }
 $q=normalized($q);if(charLength($q)<2)return ['release_id'=>$st->manifest['release_id'],'matches'=>[]];
 $words=preg_split('/\s+/u',$q);
 // LOCATE treats %, _ and backslashes literally and preserves substring semantics.
 $where=implode(' AND ',array_fill(0,count($words),'LOCATE(?,description_key)>0'));
 $sql="SELECT gene_id,species,description,names_json FROM wimp_gene_search WHERE LOCATE(?,id_key)>0 OR LOCATE(?,names_key)>0 OR ($where) ORDER BY CASE WHEN LOCATE(?,names_key)>0 THEN 0 WHEN id_key=? THEN 1 WHEN LEFT(id_key,CHAR_LENGTH(?))=? THEN 2 ELSE 3 END,species,gene_id LIMIT ".(int)$limit;
 $rows=$st->query($sql,[$q,$q,...$words,'|'.$q.'|',$q,$q,$q]);
 foreach($rows as &$r){$r['names']=array_values(array_filter(decoded($r['names_json']),fn($name)=>!isset($st->manifest['curated_name_review'][normalized($name)])));unset($r['names_json']);}unset($r);
 return ['release_id'=>$st->manifest['release_id'],'matches'=>$rows];
}
function selectionV2(Store $st,array $s):array {
 $s=$st->select($s);$s['evidence_class']=$s['evidence_class']??'direct_M_BS';
 return $s;
}
function comparisonsV2(array $data):array {
 $conditions=['borba_6h'=>['Borba 2023',6,'h'],'borba_10h'=>['Borba 2023',10,'h'],'tausta_m1cm'=>['Tausta 2014',-1,'cm'],'tausta_p4cm'=>['Tausta 2014',4,'cm'],'tausta_p9cm'=>['Tausta 2014',9,'cm']];$profiles=[];$scatter=[];
 foreach($data['results'] as $r){$groups=[];
  foreach($r['points'] as $p)if(displayable($p,'effect')&&isset($conditions[$p['dataset_id']])){$c=$conditions[$p['dataset_id']];$key=json_encode([$c[0],$p['species'],$p['feature_id'],$c[2]]);$groups[$key][]=array_merge($p,['x'=>$c[1]]);}
  foreach($groups as $key=>$points)if(count(array_unique(array_column($points,'x')))>=2){[$study,$species,$feature,$unit]=json_decode($key,true);usort($points,fn($a,$b)=>$a['x']<=>$b['x']);$profiles[]=['gene'=>$r['input'],'study'=>$study,'species'=>$species,'feature_id'=>$feature,'unit'=>$unit,'points'=>$points];}
  foreach($r['translation_effects'] as $p)if(displayable($p,'rna_effect')&&displayable($p,'ribo_effect'))$scatter[]=array_merge($p,['gene'=>$r['input']]);
 }return ['profiles'=>$profiles,'scatter'=>$scatter];
}
function restrictPointLinks(Store $st,array &$results,array $s):void {
 if(!isset($s['loci']) && empty($s['excluded_loci']))return;
 $partial=[];
 foreach($results as &$result)foreach($result['points'] as &$point){
  $genes=array_diff($point['gene_ids'],$s['excluded_loci']??[]);
  if(isset($s['loci']))$genes=array_intersect($genes,$s['loci']);
  if(count($genes)===count($point['gene_ids']))continue;
  $point['gene_ids']=array_values($genes);
  if($genes && count($point['mapping_methods'])>1)$partial[$point['observation_id']][]=&$point;
 }
 unset($result,$point);
 foreach(array_chunk(array_keys($partial),400) as $ids){
  $methods=[];
  foreach($st->query('SELECT observation_id,gene_id,method FROM '.$st->linkTable.' WHERE observation_id IN ('.marks($ids).')',$ids) as $link){
   $methods[$link['observation_id']][$link['gene_id']][]=$link['method'];
  }
  foreach($ids as $oid)foreach($partial[$oid] as &$point){
   $values=[];
   foreach($point['gene_ids'] as $gene)array_push($values,...$methods[$oid][$gene]);
   $values=array_unique($values);sort($values,SORT_STRING);$point['mapping_methods']=$values;
  }
  unset($point);
 }
}
function bundleV2(Store $st,array $base,array $s,string $view,bool $optionsOnly=false):array {
 $ds=[];foreach($st->datasets as $d)$ds[$d['dataset_id']]=datasetV2($d);
 $data=$base;$data['schema_version']=2;$data['evidence_class']=$view;$measurements=[];$features=[];
 restrictPointLinks($st,$data['results'],$s);
 foreach($base['results'] as $r)foreach($r['points'] as $p)if($p['dataset_id']==='chote_ribo')$features[$p['feature_id']]=true;
 $geneIds=[];foreach($data['results'] as $r)foreach($r['genes'] as $g)$geneIds[$g['gene_id']]=true;
 $names=[];if($geneIds)foreach($st->query('SELECT gene_id,names_json FROM wimp_gene_search WHERE gene_id IN ('.marks(array_keys($geneIds)).')',array_keys($geneIds)) as $g)$names[$g['gene_id']]=array_values(array_filter(decoded($g['names_json']),fn($name)=>!isset($st->manifest['curated_name_review'][normalized($name)])));
 foreach($data['results'] as &$r){foreach($r['genes'] as &$g)$g['names']=$names[$g['gene_id']]??[];unset($g);}unset($r);
 $translations=[];
 if($features&&$view==='direct_M_BS')foreach($st->query('SELECT feature_id,payload FROM wimp_translation WHERE feature_id IN ('.marks(array_keys($features)).')',array_keys($features)) as $t)$translations[$t['feature_id']]=orientEffects(payload($t['payload']));
 foreach($data['results'] as &$r){$r['points']=array_values(array_filter($r['points'],function($p)use($s,$view,$ds){
  if(($ds[$p['dataset_id']]['evidence_class']!==$view&&!($view==='direct_M_BS'&&($s['include_context_markers']??false)&&$p['effect_semantics']==='marker'))||!in_array($p['species'],$s['species'],true))return false;
  return (bool)$p['gene_ids'];
 }));$r['summary']=['n'=>0,'mean'=>null,'se'=>null,'observation_ids'=>[]];$r['translation_effects']=[];
 foreach($r['points'] as &$p){$p['contributes_to_summary']=false;$p['evidence_class']=$ds[$p['dataset_id']]['evidence_class'];$p['dataset_type']=$ds[$p['dataset_id']]['dataset_type'];$p['effect_display_eligible']=isset($p['effect']) && (($p['qc_tier']??null)!=='T1'||($s['include_qc']??false));
  if($p['dataset_id']==='chote_ribo'&&isset($translations[$p['feature_id']]))$r['translation_effects'][]=orientEffects(array_merge($p,$translations[$p['feature_id']],['observation_id'=>$p['observation_id'].':TE','effect_origin'=>'native_XTAIL_model','detail'=>'Native XTAIL translation efficiency, displayed as log2(BS/M TE).']));
  if($view!=='direct_M_BS'||$p['effect_semantics']==='marker')continue;
  foreach(['M'=>'m','BS'=>'bs'] as $cell=>$field){$id=$p['observation_id'].':'.$cell;$se=$p[$field.'_se'];$d=$ds[$p['dataset_id']];
   $quantity=['RNA'=>'transcript_abundance','Ribo'=>'ribosome_footprint_abundance','Protein'=>'protein_abundance'][$d['assay']];
   if(!isset($measurements[$id]))$measurements[$id]=['measurement_id'=>$id,'aggregate_id'=>$id,'observation_id'=>$p['observation_id'],'dataset_id'=>$p['dataset_id'],'species'=>$p['species'],'feature_id'=>$p['feature_id'],'source_identifier'=>$p['feature_id'],'description'=>'','value'=>$p[$field],'uncertainty'=>$se,'uncertainty_type'=>$se===null?'unavailable':'SE','n'=>null,'source_reported_n'=>$p['n_'.$field],'n_semantics'=>$p['sample_unit'],'unit'=>$d['metric'],'quantity_type'=>$quantity,'cell_type'=>$cell,'condition'=>$d['light_regime']??'','material_id'=>$p['dataset_id'],'sample_id'=>null,'tissue'=>'','status'=>$p[$field]===null?'missing':$p['status'],'gene_ids'=>$p['gene_ids'],'mapping_methods'=>$p['mapping_methods'],'source_file'=>$p['source_file'],'source_row'=>$p['source_row'],'citation'=>$d['reference']??$d['citation']??$d['label'],'reference'=>$d['reference']??$d['citation']??$d['label'],'detail'=>$p['detail'].'; '.$p['sample_design'].'; source aggregate, not an individual sample','requested_identifiers'=>[]];
   else mergeSelectedMappings($measurements[$id],$p);
   if(str_starts_with($p['dataset_id'],'nix2026_ribaq_'))$measurements[$id]=array_merge($measurements[$id],['source_identifier'=>$p['protein_group'],'n'=>$p['n_'.$field],'uncertainty_origin'=>'derived_sample_SD_over_sqrt_n','source_sheet'=>'Table S2','source_row'=>$p['inventory_row'],'source_detection_n'=>$p['n_detected_'.$field],'n_pairs'=>$p['n_pairs'],'source_sha256'=>$p['source_sha256'],'qc_tier'=>$p['qc_tier'],'model_status'=>$p['model_status'],'growth_light'=>$p['growth_light']]);
   $measurements[$id]['requested_identifiers'][]=$r['input'];
   if(isset($r['lookup_provenance']))foreach($r['lookup_provenance'] as $route)$measurements[$id]['lookup_provenance'][$route['selection_id']]=$route;
   if(!$optionsOnly && count($measurements)>20000)throw new HttpError(422,'More than 20000 measurements; narrow the selection');
  }
 }unset($p);
 if(empty($s['family_bundle'])){
  if(($r['evidence_policy']??'')==='december-8020')decemberBezMean($r,$s,$view);
  else workbookBezMean($r,$s,$view);
 }
 }unset($r);
 if(empty($s['family_bundle']))$data['comparisons']=comparisonsV2($data);foreach($measurements as &$m){
  $m['requested_identifiers']=array_values(array_unique($m['requested_identifiers']));
  if(isset($m['lookup_provenance']))$m=array_merge($m,exportLookup(array_values($m['lookup_provenance']),$s['identifiers']??[]));
 }unset($m);
 return ['selection_provenance'=>$base['selection_provenance'],'evidence'=>$data,'measurements'=>array_values($measurements)];
}
// Measurement identity follows the complete source mapping, even when filters hide linked loci.
function withMeasurementLoci(Store $st,array $response,bool $presentation=false):array {
 if($presentation)$response+=contributorRevision($st);
 $labels=$presentation?$st->plotLabels:null;
 if($labels){
  $response['plot_label_revision']=$labels->revision;
  foreach($response['evidence']['results'] as &$result)$result['genes']=$labels->attach($result['genes']);
  unset($result);
  if(isset($response['plant_options']))foreach($response['plant_options'] as &$option)$option['genes']=$labels->attach($option['genes']);
  unset($option);
 }
 $ids=array_values(array_unique(array_column($response['measurements'],'observation_id')));
 if(!$ids)return $response;
 $annotationIndex=$st->manifest['annotation_index']??0;
 $hasLabels=$annotationIndex>=2;
 $genes=$hasLabels?'wimp_gene_search':'wimp_genes';
 $fields=$hasLabels?',g.display_label,g.display_label_source':'';
 $stored=$hasLabels && ($st->manifest['search_compartment']??false);
 if($stored)$fields.=',g.compartment';
 $proteinIds=[];
 foreach($response['measurements'] as $m){
  if(($m['quantity_type']??'')==='protein_abundance' || ($m['dataset_type']??'')==='protein')$proteinIds[$m['observation_id']]=true;
 }
 if($proteinIds && $annotationIndex>=3)$fields.=',g.symbol';
 $sql="SELECT l.observation_id,g.species,g.gene_id{$fields}
       FROM (SELECT DISTINCT observation_id,gene_id FROM {$st->linkTable} WHERE observation_id IN (".marks($ids).")) l
       JOIN {$genes} g USING(gene_id) ORDER BY l.observation_id,g.gene_id";
 $source=[];
 $rows=$st->query($sql,$ids);
 $compartments=$stored?[]:$st->legacyCompartments(array_column($rows,'gene_id'));
 foreach($labels?$labels->attach($rows):$rows as $row){
  if(isset($compartments[$row['gene_id']]))$row['compartment']=$compartments[$row['gene_id']];
  $oid=$row['observation_id'];$species=$row['species'];
  unset($row['observation_id'],$row['species']);
  if(!isset($proteinIds[$oid]))unset($row['symbol']);
  $source[$oid][$species][]=$row;
 }
 foreach($response['measurements'] as &$m)$m['source_loci']=$source[$m['observation_id']][$m['species']]??[];
 unset($m);
 return $response;
}
function plotSupportV2(string $view,array $bundle):array {
 $data=$bundle['evidence'];$points=[];
 foreach($data['results'] as $r)array_push($points,...array_filter($r['points'],fn($p)=>displayable($p,'effect')));
 $cells=array_values(array_filter($bundle['measurements'],fn($m)=>displayable($m,'value') && in_array($m['cell_type']??null,['M','BS'],true)
  && ($m['feature_kind']??null)!=='rna_region' && !in_array($m['quantity_type']??null,['small_RNA_footprint_signal','long_RNA_signal','small_to_long_RNA_ratio'],true)));
 $records=['dots'=>$points,'heatmap'=>$points,'abundance_dots'=>$cells];$support=[];
 foreach(registry() as $plot){$rows=$plot['id']==='homologs'?array_filter($data['results'],fn($r)=>($r['status']??'')==='resolved'&&!empty($r['evolutionary_groups'])):($records[$plot['id']]??[]);if(!$rows||!in_array($view,$plot['views'],true))continue;$info=[];foreach(['species','observation_id','measurement_id'] as $field){$values=array_values(array_unique(array_filter(array_column($rows,$field),fn($v)=>$v!==null && $v!=='')));sort($values,SORT_STRING);$info[$field==='species'?'species':$field.'s']=$values;}$support[$plot['id']]=$info;}
 return $support;
}
// Plant controls need plot presence and species only. Keep all rows of a feature
// together so paired abundances and cross-condition profiles survive batching.
function plantOptionSpecies(Store $st,array $base,array $broad,string $view):array {
 $buckets=[];$count=0;
 foreach($base['results'] as $r)$count+=count($r['points']);
 $partitions=max(1,(int)ceil($count/500));
 foreach($base['results'] as $i=>&$r){
  foreach($r['points'] as $point)$buckets[crc32($point['feature_id'])%$partitions][$i][]=$point;
  $r['points']=[];
 }unset($r);
 $species=[];
 foreach($buckets?:[[]] as $points){
  $batch=$base;
  foreach($batch['results'] as $i=>&$r)$r['points']=$points[$i]??[];
  unset($r);
  $support=plotSupportV2($view,bundleV2($st,$batch,$broad,$view,true));
  foreach($support as $plot=>$info)$species[$plot]=array_merge($species[$plot]??[],$info['species']);
 }
 foreach($species as &$values){$values=array_values(array_unique($values));sort($values,SORT_STRING);}unset($values);
 return $species;
}
function availabilityV2(Store $st,array $s):array {
 $broad=$s;$broad['species']=array_keys(expressionSpecies());$broad['loci']=null;$broad['excluded_loci']=[];
 // Read and decompress evidence once, then evaluate the views in memory.
 $base=$st->selectedEvidence(($s['include_plant_options']??false)?$broad:$s,$s);$views=[];$plantOptions=[];$bundles=[];$supports=[];
 foreach(['direct_M_BS'=>'Direct M/BS','context'=>'Context · cell markers and cell-specific assays','targeted'=>'Targeted assays'] as $view=>$label){
  if(!array_filter(registry(),fn($plot)=>in_array($view,$plot['views'],true))){
   $supports[$view]=[];
   if($s['include_plant_options']??false){
    $plantOptions[]=['id'=>$view,'label'=>$label,'plots'=>[],'genes'=>$plantOptions[0]['genes']??[]];
   }
   continue;
  }
  $bundle=bundleV2($st,$base,$s,$view);$support=plotSupportV2($view,$bundle);$plots=array_values(array_filter(registry(),fn($p)=>isset($support[$p['id']])));
  if($plots)$views[]=['id'=>$view,'label'=>$label,'plots'=>$plots];$bundles[$view]=$bundle;$supports[$view]=$support;
  if($s['include_plant_options']??false){$sameScope=!isset($s['loci']) && empty($s['excluded_loci']) && !array_diff($broad['species'],$s['species']);
   $species=$sameScope?array_map(fn($info)=>$info['species'],$support):plantOptionSpecies($st,$base,$broad,$view);
   $options=[];foreach(registry() as $p)if(isset($species[$p['id']]))$options[]=array_merge($p,['species'=>$species[$p['id']]]);
   $genes=[];foreach($bundle['evidence']['results'] as $r)foreach($r['genes'] as $g)$genes[]=array_merge($g,['query'=>$r['input']]);
   $plantOptions[]=['id'=>$view,'label'=>$label,'plots'=>$options,'genes'=>$genes];}
 }
 $chosen=$s['evidence_class'];$recoverable=false;foreach($plantOptions as $v)if($v['id']===$chosen&&$v['plots'])$recoverable=true;
 if(!$supports[$chosen]&&!$recoverable&&$views)$chosen=$views[0]['id'];
 return array_merge(['release_id'=>$st->manifest['release_id'],'views'=>$views,'plant_options'=>$plantOptions,'selected_view'=>$chosen,'plot_support'=>(object)$supports[$chosen]],$bundles[$chosen]??bundleV2($st,$base,$s,$chosen));
}
function exportV2(Store $st,array $bundle,string $kind,array $identifiers=[]):void {
 if($kind==='observations'){csvExport($bundle['evidence'],$st->datasets,['protein_group','growth_light','qc_tier','source_class','model_status','n_pairs','n_m','n_bs','n_detected_m','n_detected_bs','inventory_row','source_sheet','source_row','source_sha256'],$identifiers);return;}
 if(!in_array($kind,['measurements','translation'],true))throw new HttpError(422,'Use measurements or translation export');
 $rows=$kind==='measurements'?$bundle['measurements']:[];
 if($kind==='translation'){
  foreach($bundle['evidence']['results'] as $r)foreach($r['translation_effects'] as $p){
   $id=$p['observation_id'];
   if(!isset($rows[$id]))$rows[$id]=array_merge($p,['requested_identifiers'=>[]]);
   else mergeSelectedMappings($rows[$id],$p);
   if(!in_array($r['input'],$rows[$id]['requested_identifiers'],true))$rows[$id]['requested_identifiers'][]=$r['input'];
   foreach($r['lookup_provenance']??[] as $route)$rows[$id]['lookup_provenance'][$route['selection_id']]=$route;
  }
  $rows=array_values($rows);
 }
 $fields=$kind==='measurements'?['release_id','measurement_id','observation_id','requested_identifiers','dataset_id','species','gene_ids','feature_id','cell_type','quantity_type','value','unit','uncertainty','uncertainty_type','n','source_reported_n','n_semantics','status','source_file','source_row','reference']:['release_id','observation_id','requested_identifiers','dataset_id','species','gene_ids','feature_id','quantity_type','effect','effect_semantics','rna_effect','ribo_effect','q','significance','test_rule','source_file','source_sheet','source_row','source_file_sha256','reference'];
 if($kind==='translation')array_splice($fields,array_search('effect',$fields,true)+1,0,[EFFECT_COLUMN]);
 $fields=array_values(array_unique(array_merge($fields,['growth_light','qc_tier','model_status','uncertainty_origin','source_sheet','source_row','source_detection_n','n_pairs','source_sha256'])));
 if(($st->manifest['annotation_index']??0)>=2){
  $fields=array_values(array_unique(array_merge($fields,['requested_identifiers','resolved_wimp_ids','v5_gene_ids','mapping_status','lookup_provenance'])));
  foreach($rows as &$r)if(isset($r['lookup_provenance']))$r=array_merge($r,exportLookup(array_values($r['lookup_provenance']),$identifiers));unset($r);
 }
 $datasets=[];foreach($st->datasets as $d)$datasets[$d['dataset_id']]=$d;
 $out=fopen('php://temp','w+b');try {fputcsv($out,$fields,',','"','');
 foreach($rows as $row){$d=$datasets[$row['dataset_id']];$row['release_id']=$st->manifest['release_id'];$row['reference']=$d['reference']??$d['citation']??$d['label'];$values=[];foreach($fields as $field){$v=$row[$field]??null;$values[]=csvCell($v);}fputcsv($out,$values,',','"','');}sendCsv($out,'wimp-'.$kind.'.csv',$bundle['selection_provenance']);
 }finally{fclose($out);}
}
function dispatchV2(Store $st,string $path):?array {
 if($path==='/api/v2/relationships'){if(isset($_GET['release_id'])&&$_GET['release_id']!==$st->manifest['release_id'])throw new HttpError(409,'Release changed');if(!isset($st->manifest['relationship_contract']))throw new HttpError(404,'Evolutionary contract unavailable');$id=$_GET['gene_id']??'';if(!is_string($id)||strlen($id)>200||$id==='')throw new HttpError(422,'Supply a gene identifier');require_once __DIR__.'/relationships.php';return array_merge(['release_id'=>$st->manifest['release_id'],'contract'=>$st->manifest['relationship_contract']],relationshipContext($st,[$id]));}
 if($path==='/api/v2/homology/alignment'){require_once __DIR__.'/homology.php';return homologAlignment($st);}
 if($path==='/api/v2/homology'){require_once __DIR__.'/homology.php';return homologFamily($st);}
 if($path==='/api/v2/release')return metadataV2($st)+($st->plotLabels?['plot_label_revision'=>$st->plotLabels->revision]:[]);
 if($path==='/api/v2/annotation-review' && !empty($st->manifest['annotation_index'])){require_once __DIR__.'/annotation-search.php';return annotationReview($st);}
 if($path==='/api/v2/search')return searchV2($st);
 if($path==='/api/v2/similar-genes'){
  if(($st->manifest['annotation_index']??0)<3 || empty($st->manifest['relationship_contract']))throw new HttpError(404,'Annotation comparison unavailable for this release');
  $s=$st->select(selection());
  require_once __DIR__.'/annotation-search.php';
  return ['release_id'=>$st->manifest['release_id'],'matches'=>similarGeneMatches($st,$s['identifiers'])];
 }
 if($path==='/api/v2/gene-ids'){
  $s=$st->select(selection());
  return ['release_id'=>$st->manifest['release_id'],'gene_ids'=>$st->knownGeneIds($s['identifiers'])];
 }
 if(!in_array($path,['/api/v2/selection','/api/v2/evidence','/api/v2/measurements','/api/v2/availability','/api/v2/query','/api/v2/export'],true))throw new HttpError(404,'Unknown endpoint');
 $input=selection();
 $s=selectionV2($st,$input);
 if($path==='/api/v2/selection')return ['selection_provenance'=>$s['selection_provenance']];
 if($path==='/api/v2/query'){
  $s['family_bundle']=true;
  // The browser requests the full family once, then filters its cached observations locally.
  $base=$st->selectedEvidence($s);
  $bundle=withMeasurementLoci($st,bundleV2($st,$base,$s,'direct_M_BS'),true);
  foreach($bundle['evidence']['results'] as &$row){
   foreach($row['genes'] as &$gene)unset($gene['relationship_by_seed']);
   unset($gene,$row['typed_relationships'],$row['relationships']);
  }
  if(($input['include_comparison_support']??false)===true && ($s['related']??true) && ($st->manifest['annotation_index']??0)>=3 && isset($st->manifest['relationship_contract'])){
   $seeds=[];
   foreach($bundle['evidence']['results'] as $result)foreach($result['seed_genes']??[] as $id)$seeds[$id]=true;
   $bundle+=comparisonSupport($st,array_keys($seeds));
  }
  return $bundle;
 }
 if($path==='/api/v2/availability')return withMeasurementLoci($st,availabilityV2($st,$s),true);
 $bundle=bundleV2($st,$st->selectedEvidence($s),$s,$s['evidence_class']);
 if($path==='/api/v2/evidence')return $bundle['evidence'];
 if($path==='/api/v2/measurements')return withMeasurementLoci($st,['release_id'=>$st->manifest['release_id'],'selection_provenance'=>$s['selection_provenance'],'measurements'=>$bundle['measurements']]);
 $kind=$_GET['kind']??'measurements';if(!is_string($kind))throw new HttpError(422,'Invalid export kind');exportV2($st,$bundle,$kind,$s['identifiers']);return null;
}
