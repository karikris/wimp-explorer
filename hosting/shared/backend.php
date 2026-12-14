<?php
declare(strict_types=1);
namespace Wimp\Shared;
use PDO;
use RuntimeException;
const EFFECT_ORIENTATION = 'log2(BS/M)';
const EFFECT_COLUMN = 'log2_BS_over_M';
final class EvidenceUnavailable extends RuntimeException {}
final class HttpError extends RuntimeException {
    public function __construct(public int $status,string $message) { parent::__construct($message); }
}
function validUtf8(string $s):bool {
    return preg_match('//u',$s)===1;
}
function charLength(string $s):int {
    if(!validUtf8($s))return -1;
    return function_exists('mb_strlen')?mb_strlen($s,'UTF-8'):(int)preg_match_all('/./us',$s);
}
function identifierLower(string $s):string {
    // Use the release's Unicode table even when mbstring has a different UCD.
    if(preg_match('/[^\x00-\x7f]/',$s)){
        static $lower=null;
        $lower??=decoded(file_get_contents(__DIR__.'/unicode-lower.json'));
        $s=preg_replace('/(\p{Cased}\p{Case_Ignorable}*)Σ(?!\p{Case_Ignorable}*\p{Cased})/u','$1ς',$s)??$s;
        $s=strtr(strtolower($s),$lower);
    }else $s=strtolower($s);
    return $s;
}
function normalized(string $s):string {
    if(!validUtf8($s))throw new HttpError(422,'Use valid UTF-8 text');
    $s=identifierLower(preg_replace('/^[\s\x1c-\x1f]+|[\s\x1c-\x1f]+$/u','',$s)??'');
    $key=strtr($s,['Α'=>'alpha','α'=>'alpha','Β'=>'beta','β'=>'beta','Γ'=>'gamma','γ'=>'gamma']);
    return preg_replace('/(?<=[a-z0-9])[\s\x1c-\x1f_-]+(?=(?:alpha|beta|gamma)(?![\p{L}\p{N}_]))/u','',$key)??$key;
}
function expressionSpecies():array {
    static $plants=null;
    return $plants??=decoded(file_get_contents(is_file(__DIR__.'/evidence-metadata.json')?__DIR__.'/evidence-metadata.json':__DIR__.'/../../config/evidence-metadata.json'))['species'];
}
function validateRelationshipContract(array $manifest):void {
    if (!array_key_exists('relationship_contract', $manifest)) return;
    $contract = $manifest['relationship_contract'];
    $file = __DIR__.'/ten_plant_reference.json';
    $reference = decoded(file_get_contents(is_file($file) ? $file : __DIR__.'/../../config/ten_plant_reference.json'));
    $species = array_column($reference['inputs'], 'species');
    sort($species, SORT_STRING);
    $actual = $contract['inference_species'] ?? null;
    if (!is_array($actual) || !array_is_list($actual))
        throw new EvidenceUnavailable('Missing inference species');
    sort($actual, SORT_STRING);
    if (($contract['run_id'] ?? null) !== $reference['run_id']
        || ($contract['source_index_sha256'] ?? null) !== $reference['index_sha256']
        || ($contract['inference_species_count'] ?? null) !== count($species)
        || $actual !== $species) {
        throw new EvidenceUnavailable('Relationship contract differs from the authoritative ten-plant reference');
    }
}
function marks(array $v):string { return implode(',',array_fill(0,count($v),'?')); }
function decoded(string $s):array { return json_decode($s,true,512,JSON_THROW_ON_ERROR); }
function payload(string $s):array { $json=gzdecode($s);if($json===false) throw new RuntimeException('Invalid payload');return decoded($json); }
function mergeSelectedMappings(array &$record, array $point): void {
    foreach (['gene_ids', 'mapping_methods'] as $field) {
        if (!isset($point[$field])) continue;
        $values = array_unique(array_merge($record[$field] ?? [], $point[$field]));
        sort($values, SORT_STRING);
        $record[$field] = $values;
    }
}
function publicSourceName(?string $value):?string {
    if($value===null || (!str_contains($value,'/') && !str_contains($value,'\\')))return $value;
    return basename(str_replace('\\','/',$value));
}
function orientEffects(array $row):array {
    // Direct effects and XTAIL effects are stored in the serving orientation.
    $meaning=$row['effect_semantics']??'';
    if($meaning==='direct'||$meaning==='XTAIL log2(BS/M TE)')$row[EFFECT_COLUMN]=$row['effect']??null;
    if(isset($row['source_file']) && is_string($row['source_file']))$row['source_file']=publicSourceName($row['source_file']);
    return $row;
}
function exportSemantics(array $row):string {
    return $row['effect_semantics']==='direct'?EFFECT_ORIENTATION.' direct':$row['effect_semantics'];
}
function displayDataset(array $dataset):array {
    if(isset($dataset['source_file']) && is_string($dataset['source_file']))$dataset['source_file']=publicSourceName($dataset['source_file']);
    // The frozen release stores the first published wording. Preserve other editorial revisions.
    if (($dataset['dataset_id'] ?? '') === 'calace' && str_starts_with($dataset['note'] ?? '', 'A data output error in the Perseus results provided by Calace')) {
        $dataset['note'] = 'A data error in the Perseus results (Calace et al 2021.xlsx) resulted in five q-values '
            . '(2, 8, 76, 105 and 952) exceeding the valid range of 0–1. These values were corrected by dividing '
            . 'them by 1,000, with the corresponding p-values and effect sizes left unchanged.';
    }
    if(($dataset['effect_unit']??null)===EFFECT_ORIENTATION){
        $dataset['source_effect_unit']=$dataset['effect_unit'];$dataset['effect_unit']=EFFECT_ORIENTATION;
        $dataset['source_effect_column']=$dataset['effect_column'];$dataset['effect_column']=EFFECT_COLUMN;
    }
    return $dataset;
}
function numericValue($v):bool { return (is_int($v)||is_float($v))&&is_finite((float)$v); }
function displayable(array $r,string $field):bool { return numericValue($r[$field]??null)&&!in_array($r['status']??'', ['missing','not_detected','censored'],true)&&($field!=='effect'||($r['effect_display_eligible']??true)); }
function summaryEligible(array $r):bool {
    if(($r['dataset_id']??'')!=='nix2026_cl')return (bool)($r['summary_eligible']??false);
    $effect=$r['effect']??null;
    return ($r['effect_semantics']??'')==='direct'&&($r['status']??'')==='observed'&&!($r['clipped']??false)&&(is_int($effect)||is_float($effect))&&is_finite((float)$effect);
}
function summary(array $rows):array {
    $values=[];$chosen=[];
    foreach($rows as $row){
        $v=$row['effect']??null;$id=$row['observation_id'];
        if(isset($chosen[$id]) || !is_numeric($v) || !is_finite((float)$v)
            || !($row['effect_display_eligible']??(($row['qc_tier']??'')!=='T1'))
            || in_array($row['status']??'',['missing','not_detected','censored'],true))continue;
        $values[]=$v;$chosen[$id]=$id;
    }
    $n=count($values);$mean=$n?array_sum($values)/$n:null;$se=null;
    if($n>1)$se=sqrt(array_sum(array_map(fn($x)=>($x-$mean)**2,$values))/($n-1)/$n);
    return ['n'=>$n,'mean'=>$mean,'se'=>$se,'observation_ids'=>array_values($chosen)];
}
final class Store {
    private bool $auditReachability;
    private array $compartments=[];
    private ?PDO $homologyDb=null;
    private array $config;
    public function legacyCompartments(array $ids):array {
        $missing=array_diff($ids,array_keys($this->compartments));
        foreach(array_chunk(array_values(array_unique($missing)),400) as $batch){
            foreach($this->query('SELECT gene_id,payload FROM wimp_genes WHERE gene_id IN ('.marks($batch).')',$batch) as $r)
                $this->compartments[$r['gene_id']]=payload($r['payload'])['compartment']??null;
        }
        return $this->compartments;
    }
    public function familyQuery(string $sql,array $args=[]):array {
        $dsn=trim((string)($this->config['homology_dsn']??''));
        if($dsn==='')$dsn=trim((string)(getenv('WIMP_DB_HOMOLOGY')?:''));
        if($dsn==='')return $this->query($sql,$args);
        if(!$this->homologyDb){
            $user=$this->config['homology_user']??(getenv('WIMP_DB_HOMOLOGY_USER')?:($this->config['user']??(getenv('WIMP_DB_USER')?:'')));
            $password=$this->config['homology_password']??(getenv('WIMP_DB_HOMOLOGY_PASSWORD')?:($this->config['password']??(getenv('WIMP_DB_PASSWORD')?:'')));
            $this->homologyDb=new PDO($dsn,$user,$password,[
                PDO::ATTR_ERRMODE=>PDO::ERRMODE_EXCEPTION,PDO::ATTR_EMULATE_PREPARES=>false,
                PDO::ATTR_DEFAULT_FETCH_MODE=>PDO::FETCH_ASSOC,PDO::ATTR_TIMEOUT=>5]);
            $check=$this->homologyDb->prepare('SELECT manifest FROM wimp_release WHERE release_id=?');
            $check->execute([$this->manifest['release_id']]);
            $manifest=$check->fetchColumn();
            if(!$manifest || (decoded($manifest)['relationship_contract']??null)!==($this->manifest['relationship_contract']??null))
                throw new EvidenceUnavailable('Homology release mismatch');
        }
        $statement=$this->homologyDb->prepare($sql);$statement->execute(array_values($args));return $statement->fetchAll();
    }
    public ?PlotLabels $plotLabels = null;
    public string $observationTable='wimp_observations';public string $linkTable='wimp_links';public PDO $db;public array $manifest;public array $datasets;
    public function __construct(array $c) {
        $this->auditReachability=($c['verify_reachability']??false)===true;
        $this->config=$c;
        $evidenceDsn=trim((string)($c['evidence_dsn']??''));
        if($evidenceDsn==='')$evidenceDsn=trim((string)(getenv('WIMP_DB_EVIDENCE')?:''));
        if($evidenceDsn==='')$evidenceDsn=(string)($c['dsn']??'');
        $dbUser=$c['user']??(getenv('WIMP_DB_USER')?:'');
        $dbPassword=$c['password']??(getenv('WIMP_DB_PASSWORD')?:'');
        $this->db=new PDO($evidenceDsn,$dbUser,$dbPassword,[PDO::ATTR_ERRMODE=>PDO::ERRMODE_EXCEPTION,PDO::ATTR_EMULATE_PREPARES=>false,PDO::ATTR_DEFAULT_FETCH_MODE=>PDO::FETCH_ASSOC,PDO::ATTR_TIMEOUT=>5]);
        $rs=$this->query('SELECT manifest FROM wimp_release WHERE release_id=?',[$c['release_id']]);
        if(count($rs)!==1) throw new RuntimeException('Incomplete import');
        $this->manifest=decoded($rs[0]['manifest']);
        validateRelationshipContract($this->manifest);
        if(isset($this->manifest['nix_workbook'])){$this->observationTable='wimp_evidence_observations';$this->linkTable='wimp_evidence_links';}
        if($this->manifest['staging']) throw new RuntimeException('Staging release');
        $this->datasets=array_map(fn($r)=>displayDataset(payload($r['payload'])),$this->query('SELECT payload FROM wimp_datasets ORDER BY dataset_id'));
        $retired=$this->manifest['retired_datasets']??['chang_d','chang_j'];
        $this->datasets=array_values(array_filter($this->datasets,fn($d)=>!in_array($d['dataset_id'],$retired,true)));
        if(isset($this->manifest['evidence_policy'])){
            if (!empty($this->manifest['annotation_index']) && in_array($this->manifest['selection_revision'] ?? null, ['2026-12-03-nix-600', '2026-12-03-nix-600-opt-in'], true)) {
                $this->manifest['default_datasets'] = array_column($this->datasets, 'dataset_id');
                $this->manifest['selection_revision'] = '2026-12-05-all-public';
            }
            $defaults=array_flip($this->manifest['default_datasets']);
            foreach($this->datasets as &$dataset)$dataset['default_selected']=isset($defaults[$dataset['dataset_id']]);
            unset($dataset);
        }
        $this->manifest['dataset_count']=count($this->datasets);
        $labelPath = $c['plot_labels_file'] ?? __DIR__.'/plot-labels.pack';
        if (isset($c['plot_labels_file']) || is_file($labelPath)) {
            require_once __DIR__.'/plot-labels.php';
            $this->plotLabels = new PlotLabels($labelPath, $this->manifest['release_id']);
        }
    }
    public function checkReadiness(): void {
        if (!$this->datasets) throw new EvidenceUnavailable('Dataset register is empty');
        $tables = ['wimp_genes', 'wimp_aliases', $this->linkTable];
        if ($this->manifest['prepared_reference'] ?? false) {
            $tables[] = 'wimp_reachable';
            if (isset($this->manifest['homology_cohort'])) $tables[] = 'wimp_family_frames';
        }
        foreach ($tables as $table) {
            if (!($table==='wimp_family_frames'?$this->familyQuery("SELECT 1 FROM $table LIMIT 1"):$this->query("SELECT 1 FROM $table LIMIT 1"))) throw new EvidenceUnavailable('Empty scientific table');
        }
        // Sample one canonical slot. Full reconciliation runs on the disposable restore.
        $reference = $this->query('SELECT observation_id,block_id,record_index FROM '.$this->observationTable.' ORDER BY observation_id LIMIT 1');
        if (!$reference) throw new EvidenceUnavailable('Empty observation index');
        $r = $reference[0];
        iterator_to_array($this->observationRecords([$r['block_id'] => [$r['record_index'] => $r['observation_id']]]));
    }
    public function publicManifest():array {
        $ids=array_column($this->datasets,'dataset_id');
        $count=($this->manifest['prepared_reference']??false)?$this->manifest['observation_count']:($ids?(int)$this->query('SELECT COUNT(*) n FROM '.$this->observationTable.' WHERE dataset_id IN ('.marks($ids).')',$ids)[0]['n']:0);
        $manifest=$this->manifest;
        if(isset($manifest['annotation_catalogue']['evidence_only'])){
            $manifest['annotation_catalogue']['evidence_only']=(object)$manifest['annotation_catalogue']['evidence_only'];
        }
        if(isset($manifest['source_inputs']) && is_array($manifest['source_inputs'])){
            $titles=isset($manifest['public_datasets'])?array_column($this->datasets,'source_workbook','workbook_sha256'):[];
            $inputs=[];
            foreach($manifest['source_inputs'] as $name=>$digest)$inputs[publicSourceName((string)($titles[$digest]??$name))]=$digest;
            $manifest['source_inputs']=$inputs;
        }
        if(isset($manifest['bezrutczyk_reanalysis']['source_file']) && is_string($manifest['bezrutczyk_reanalysis']['source_file'])){
            $manifest['bezrutczyk_reanalysis']['source_file']=publicSourceName($manifest['bezrutczyk_reanalysis']['source_file']);
        }
        return array_merge($manifest,['observation_count'=>$count,'effect_orientation'=>EFFECT_ORIENTATION]);
    }
    public function query(string $sql,array $args=[]):array { $s=$this->db->prepare($sql);$s->execute(array_values($args));return $s->fetchAll(); }
    public function knownGeneIds(array $ids):array {
        $keys=array_map(__NAMESPACE__.'\\normalized',$ids);
        $slots=marks($ids);
        $rows=$this->query("SELECT gene_id AS id FROM wimp_genes WHERE gene_id IN ($slots)
            UNION ALL SELECT alias AS id FROM wimp_aliases WHERE search_key IN ($slots)
            AND (alias=gene_id OR method IN ('source_gene_identifier','assembly_crosswalk'))",[...$ids,...$keys]);
        if(($this->manifest['annotation_index']??0)>=2){
            $models=array_map(fn($key)=>'Zm'.substr($key,2),preg_grep('/^zm00001eb[0-9]{6}$/D',$keys));
            if($models)$rows=array_merge($rows,$this->query('SELECT v5_gene_id AS id FROM wimp_maize_v5_models WHERE v5_gene_id IN ('.marks($models).')',$models));
        }
        $known=array_fill_keys(array_map(__NAMESPACE__.'\\identifierLower',array_column($rows,'id')),true);
        return array_values(array_filter($ids,fn($id)=>isset($known[identifierLower($id)])));
    }
    public function annotate(array $genes):array {
        if(empty($this->manifest['annotation_index']) || !$genes)return $genes;
        $ids=array_values(array_unique(array_column($genes,'gene_id')));
        $source=$this->query('SELECT gene_id,component,description,swiss,annotation_source FROM ann_gene WHERE gene_id IN ('.marks($ids).')',$ids);
        if(($this->manifest['annotation_index']??0)>=2){
            $names=($this->manifest['annotation_index']>=3)?',symbol,gene_name':'';
            $extra=array_column($this->query('SELECT gene_id,display_label,display_label_source,annotation_review_flags'.$names.' FROM wimp_gene_search WHERE gene_id IN ('.marks($ids).')',$ids),null,'gene_id');
            foreach($source as &$r){
                $v=$extra[$r['gene_id']];
                $v['annotation_review_flags']=$v['annotation_review_flags']===null?null:decoded($v['annotation_review_flags']);
                $r=array_merge($r,$v);
                $r['description']=$v['display_label']??$r['gene_id'];
            }unset($r);
        }
        $source=array_column($source,null,'gene_id');
        foreach($genes as &$gene)$gene=array_merge($gene,$source[$gene['gene_id']]??[]);
        return $genes;
    }
    public function resolve(array $ids):array {
        $keys=array_map(__NAMESPACE__.'\\normalized',$ids);
        $rs=$this->query('SELECT a.search_key,a.alias,a.gene_id,a.method,g.payload FROM wimp_aliases a JOIN wimp_genes g USING(gene_id) WHERE a.search_key IN ('.marks($keys).') ORDER BY a.gene_id,a.method,a.alias',$keys);$by=[];
        foreach($rs as $r) { $g=payload($r['payload']);$by[$r['search_key']][]=['gene_id'=>$r['gene_id'],'method'=>$r['method'],'species'=>$g['species'],'description'=>$g['description']]+($r['method']==='curated_symbol'?['matched_symbol'=>$r['alias']]:[]); }
        $out=[];foreach($ids as $id) {
            $cs=$by[normalized($id)]??[];
            foreach($this->annotate($cs) as $i=>$gene)$cs[$i]['description']=$gene['description'];
            $symbol=count(array_filter($cs,fn($r)=>$r['method']==='curated_symbol'))>0;
            $typed=($this->manifest['annotation_index']??0)>=3;
            $pending=isset($this->manifest['curated_name_review'][normalized($id)]);
            if(($this->manifest['annotation_index']??0)>=2 && !$symbol && !array_filter($cs,fn($c)=>strcasecmp($id,$c['gene_id'])===0)){
                require_once __DIR__.'/annotation-search.php';
                $mapped=$typed?annotationResolution($this,$id,$pending):assemblyResolution($this,$id);
                if($mapped!==null){$out[]=$mapped;continue;}
            }
            $status=!$cs?'unknown':($pending?'ambiguous':($symbol||count(array_unique(array_column($cs,'gene_id')))===1?'resolved':'ambiguous'));
            if(!$cs && !$typed && !empty($this->manifest['annotation_index']) && strlen($id)>=2){
                require_once __DIR__.'/annotation-search.php';
                $cs=annotationMatches($this,$id,12);
                if($cs)$status=count($cs)===1 && $cs[0]['match_type']==='exact symbol'?'resolved':'ambiguous';
            }
            $out[]=['input'=>$id,'status'=>$status,'candidates'=>$cs];
        }
        if(($this->manifest['annotation_index']??0)>=2){
            require_once __DIR__.'/annotation-search.php';
            if(($this->manifest['annotation_index']??0)>=3){
                $lists=suggestionFamilies($this,array_column($out,'candidates'));
                $flat=suggestionFields($this,array_merge([], ...$lists));
                $offset=0;
                foreach($out as &$item){
                    $n=count($item['candidates']);
                    $item['candidates']=array_slice($flat,$offset,$n);
                    $offset+=$n;
                }
                unset($item);
            }
            return canonicalAssemblyLinks($this,$out);
        }
        return $out;
    }
    public function select(array $s):array {
        $known=array_column($this->datasets,'dataset_id');
        $active=$this->manifest['selection_revision']??null;
        $revision=$s['selection_revision']??$active;
        $ids=$s['datasets']??null;
        $mode=$ids===null?'default':'explicit';
        if(isset($s['replay'])){
            if(isset($s['datasets'])||isset($s['selection_revision']))throw new HttpError(422,'Use either replay or a new dataset selection');
            $saved=$s['replay'];
            if(!is_array($saved)||!isset($saved['release_id']))throw new HttpError(422,'Replay requires the original release');
            if($saved['release_id']!==$this->manifest['release_id'])throw new HttpError(409,'Replay requires the original release');
            $ids=$saved['datasets']??null;
            $revision=$saved['selection_revision']??null;
            $mode=$saved['selection_mode']??($ids===null?'default':'explicit');
            if(!in_array($mode,['explicit','default'],true)||($ids===null&&($mode==='explicit'||$revision===null)))
                throw new HttpError(422,'Original dataset selection is unknown');
        }
        if($revision!==null&&!is_string($revision))throw new HttpError(422,'Invalid selection revision');
        if($ids===null||(!isset($s['replay'])&&$revision!==$active)){
            $historical=['2026-12-03-nix-600-opt-in','2026-12-03-nix-600','2026-12-05-all-public'];
            if($revision===$active)
                $defaults=array_column(array_filter($this->datasets,fn($d)=>($d['default_selected']??true)!==false),'dataset_id');
            elseif(in_array($active,$historical,true)&&in_array($revision,$historical,true))
                $defaults=$revision==='2026-12-03-nix-600-opt-in'?array_diff($known,['nix2026_ribaq_hl']):$known;
            else throw new HttpError(422,'Unknown default dataset selection revision');
            $ids??=array_values($defaults);
        }
        if(!is_array($ids)||!array_is_list($ids)||count($ids)>1000)throw new HttpError(422,'Invalid dataset selection');
        foreach($ids as $v)if(!in_array($v,$known,true))throw new HttpError(422,'Unknown dataset');
        $ids=array_values(array_unique($ids));sort($ids,SORT_STRING);
        $s['datasets']=$ids;
        $s['selection_provenance']=['release_id'=>$this->manifest['release_id'],'selection_revision'=>$revision,'selection_mode'=>$mode,'datasets'=>$ids];
        $s['species']=$s['species']??array_keys(expressionSpecies());
        foreach($s['species'] as $v) if(!in_array($v,array_keys(expressionSpecies()),true)) throw new HttpError(422,'Unknown species');
        if(isset($s['release_id'])&&$s['release_id']!==$this->manifest['release_id']) throw new HttpError(409,'Release changed; refresh results');
        return $s;
    }
    /** Every requested (block, slot) has one canonical observation ID. */
    public function observationRecords(array $wanted): \Generator {
        foreach (array_chunk(array_keys($wanted), 20) as $ids) {
            $blocks = $this->query('SELECT block_id,record_count,payload FROM wimp_observation_blocks WHERE block_id IN ('.marks($ids).')', $ids);
            if (count($blocks) !== count($ids) || array_diff($ids, array_column($blocks, 'block_id'))) {
                throw new EvidenceUnavailable('Referenced observation block missing or duplicated');
            }
            foreach ($blocks as $block) {
                $items = payload($block['payload']);
                if (!array_is_list($items) || count($items) !== (int)$block['record_count']) {
                    throw new EvidenceUnavailable('Observation block size mismatch');
                }
                foreach ($wanted[$block['block_id']] as $slot => $expectedId) {
                    if (($items[$slot]['observation_id'] ?? null) !== $expectedId) {
                        throw new EvidenceUnavailable('Observation block identity mismatch');
                    }
                    yield $items[$slot];
                }
            }
        }
    }
    private function verifyReachable(array $keys, array $wanted): void {
        $remaining = $wanted;
        foreach (array_chunk(array_values(array_unique($keys)), 400) as $batch) {
            $rows = $this->query('SELECT gene_id,locations FROM wimp_reachable WHERE gene_id IN ('.marks($batch).')', $batch);
            if (array_diff($batch, array_column($rows, 'gene_id'))) throw new EvidenceUnavailable('Missing locus reachability');
            foreach ($rows as $row) {
                $locations = payload($row['locations']);
                if (!array_is_list($locations)) throw new EvidenceUnavailable('Invalid locus reachability');
                foreach ($locations as $location) {
                    if (!is_array($location) || !array_is_list($location) || count($location) !== 2
                        || !is_int($location[0]) || !is_int($location[1]) || !isset($wanted[$location[0]][$location[1]])) {
                        throw new EvidenceUnavailable('Unexpected reachable observation');
                    }
                    [$block, $slot] = $location;
                    unset($remaining[$block][$slot]);
                    if (empty($remaining[$block])) unset($remaining[$block]);
                }
            }
        }
        if ($remaining) throw new EvidenceUnavailable('Missing reachable observation');
    }
    public function evidence(array $s):array {
        return $this->selectedEvidence($this->select($s));
    }
    public function selectedEvidence(array $s, ?array $limitSelection=null):array {
        $limitSelection??=$s;
        $limitLoci=isset($limitSelection['loci'])?array_flip($limitSelection['loci']):null;
        $limitExcluded=array_flip($limitSelection['excluded_loci']??[]);
        $work=0;
        $results=[];$total=0;
        if(($this->manifest['annotation_index']??0)>=2){
            require_once __DIR__.'/assembly.php';
            $resolutions=evidenceResolutions($this,$s['identifiers']);
        }else $resolutions=$this->resolve($s['identifiers']);
        foreach($resolutions as $resolution) {
            $id=$resolution['input'];
            if($resolution['status']!=='resolved') { $results[]=array_merge($resolution,['points'=>[],'genes'=>[],'summary'=>summary([])]);continue; }
            $seeds=array_values(array_unique(array_column($resolution['candidates'],'gene_id')));sort($seeds,SORT_STRING);$gs=$seeds;
            require_once __DIR__.'/relationships.php';
            $context=isset($this->manifest['relationship_contract'])?relationshipContext($this,$seeds):null;
            $relations=$context['relationships']??[];
            $direct=($s['related']??true)?($context['gene_ids']??$seeds):$seeds;
            $family=($s['related']??true)?array_values(array_unique(array_merge($seeds,array_column($context['typed_relationships']??[],'gene_id')))):$seeds;
            sort($family,SORT_STRING);
            $gs=($s['family_bundle']??false)?$family:$direct;
            $genes=array_map(fn($r)=>payload($r['payload']),$this->query('SELECT payload FROM wimp_genes WHERE gene_id IN ('.marks($gs).') ORDER BY species,gene_id',$gs));
            foreach($genes as $g)$this->compartments[$g['gene_id']]=$g['compartment']??null;
            $genes=$this->annotate($genes);
            foreach($genes as &$g) {
                $g['relationship']=in_array($g['gene_id'],$seeds,true)?'query / curated locus':'inferred ortholog';
                $g['ortholog_types']=array_values(array_unique(array_column(array_filter($relations,fn($r)=>$r['related_gene_id']===$g['gene_id']),'relation')));sort($g['ortholog_types'],SORT_STRING);
            }unset($g);
            if($context!==null){annotateRelationships($genes,$context,$seeds);$relations=$context['relationships'];}
            $groups=$context['group_ids']??[];
            $prepared=($this->manifest['prepared_reference']??false)&&($s['related']??true);
            // Read canonical identities and selected mapping methods from the same links.
            $links=$this->query('SELECT l.observation_id,l.gene_id,l.method,o.dataset_id,o.species,o.block_id,o.record_index FROM '.$this->linkTable.
                ' l LEFT JOIN '.$this->observationTable.' o USING(observation_id) WHERE l.gene_id IN ('.marks($gs).') LIMIT 500001',$gs);
            if(count($links)>500000) throw new HttpError(422,'Too many feature links');
            $wanted=[];$audit=[];$by=[];$selectedCount=0;
            $selectedLoci=isset($s['loci'])?array_flip($s['loci']):null;
            $excluded=array_flip($s['excluded_loci']??[]);
            foreach($links as $link) {
                $block=$link['block_id'];$slot=$link['record_index'];$oid=$link['observation_id'];
                if($block===null || $slot===null)
                    throw new EvidenceUnavailable('Invalid observation index');
                if($prepared && $this->auditReachability){
                    if(isset($audit[$block][$slot]) && $audit[$block][$slot]!==$oid)
                        throw new EvidenceUnavailable('Invalid observation index');
                    $audit[$block][$slot]=$oid;
                }
                if(!in_array($link['species'],$s['species'],true)||!in_array($link['dataset_id'],$s['datasets'],true))continue;
                if(isset($excluded[$link['gene_id']]) || ($selectedLoci!==null && !isset($selectedLoci[$link['gene_id']])))continue;
                if(isset($wanted[$block][$slot]) && $wanted[$block][$slot]!==$oid)
                    throw new EvidenceUnavailable('Invalid observation index');
                if(!isset($wanted[$block][$slot]) && ++$work>50000)throw new HttpError(422,'Too many intermediate observations');
                $wanted[$block][$slot]=$oid;
                $by[$oid]['gene_ids'][]=$link['gene_id'];
                $by[$oid]['mapping_methods'][]=$link['method'];
            }
            unset($links);
            if($prepared && $this->auditReachability)$this->verifyReachable(($s['family_bundle']??false)?$gs:$seeds,$audit);
            $shown=[];foreach($this->observationRecords($wanted) as $o) {if(!in_array($o['species'],$s['species'],true)||!in_array($o['dataset_id'],$s['datasets'],true)) continue;
                if(!isset($by[$o['observation_id']]))continue;
                if(in_array($o['species'],$limitSelection['species'],true)){
                    foreach($by[$o['observation_id']]['gene_ids'] as $gene){
                        if(isset($limitExcluded[$gene]) || ($limitLoci!==null && !isset($limitLoci[$gene])))continue;
                        if(++$selectedCount>10000 || ++$total>50000)throw new HttpError(422,'Selection exceeds the observation limit');
                        break;
                    }
                }
                foreach(['gene_ids','mapping_methods'] as $key) { $o[$key]=array_values(array_unique($by[$o['observation_id']][$key]));sort($o[$key],SORT_STRING); }
                $o['source_json']=decoded($o['source_json']);
                if(str_starts_with($o['dataset_id'],'nix2026_ribaq_'))foreach(['protein_group','growth_light','qc_tier','source_class','n_pairs','n_quantified_m','n_quantified_bs','n_detected_m','n_detected_bs','model_status','source_sheet','source_sha256','inventory_row'] as $field)$o[$field]=$o['source_json'][$field]??null;
                $o['summary_eligible']=summaryEligible($o);$shown[]=orientEffects($o);
            }
            usort($shown,fn($a,$b)=>[$a['dataset_id'],$a['feature_id'],$a['observation_id']]<=>[$b['dataset_id'],$b['feature_id'],$b['observation_id']]);
            $reference=($this->manifest['evidence_policy']??null)==='december-8020';
            if($reference)require_once __DIR__.'/december-evidence.php';
            $primary=$reference?decemberSummary($shown):summary($shown);
            foreach($shown as &$o) $o['contributes_to_summary']=in_array($o['observation_id'],$primary['observation_ids'],true);unset($o);
            $result=['input'=>$id,'status'=>'resolved','genes'=>$genes,'seed_genes'=>$seeds,'relationships'=>$relations,'typed_relationships'=>$context['typed_relationships']??[],'evolutionary_groups'=>$context['group_ids']??[],'mapping_caveat'=>count($groups)>1?'Curated loci span multiple inferred groups; inspect homolog selections.':null,'points'=>$shown,'summary'=>$primary];
            if(isset($resolution['lookup_provenance']))$result['lookup_provenance']=$resolution['lookup_provenance'];
            if($reference)$result['evidence_policy']='december-8020';
            if($s['family_bundle']??false){$result['direct_loci']=$direct;$result['family_loci']=$family;}
            $results[]=$result;
        }return ['schema_version'=>1,'release_id'=>$this->manifest['release_id'],'selection_provenance'=>$s['selection_provenance'],'effect_orientation'=>EFFECT_ORIENTATION,'staging'=>false,'results'=>$results];
    }
}
function selection():array {
    if(!str_starts_with(strtolower($_SERVER['CONTENT_TYPE']??''),'application/json')) throw new HttpError(415,'Use application/json');
    $raw=file_get_contents('php://input',false,null,0,1000001);if(strlen($raw)>1000000) throw new HttpError(413,'Request exceeds 1 MB');
    try { $s=decoded($raw); } catch(\Throwable) { throw new HttpError(422,'Invalid JSON'); }
    $route=parse_url($_SERVER['REQUEST_URI'], PHP_URL_PATH);
    if(in_array($route,['/api/v1/export','/api/v2/export'],true)){
        $fields=['identifiers','species','datasets','loci','related','release_id','replay','selection_revision'];
        array_push($fields,'evidence_class','excluded_loci','source_means','include_plant_options','include_context_markers','include_qc','include_comparison_support');
        if(array_diff(array_keys($s),$fields))throw new HttpError(422,'Unknown export selection field');
    }
    unset($s['family_bundle']);
    $ids=$s['identifiers']??null;
    if(!is_array($ids)||!array_is_list($ids)||count($ids)<1||count($ids)>100) throw new HttpError(422,'Use 1–100 identifiers');
    foreach($ids as $id) if(!is_string($id)||trim($id)===''||!preg_match('/^.{1,200}$/us',$id)) throw new HttpError(422,'Identifiers must contain 1–200 characters');
    foreach(['species'=>count(expressionSpecies()),'datasets'=>1000,'loci'=>10000,'excluded_loci'=>10000] as $key=>$max) {
        if(isset($s[$key])&&(!is_array($s[$key])||!array_is_list($s[$key])||count($s[$key])>$max)) throw new HttpError(422,'Invalid selection');
        foreach($s[$key]??[] as $v) if(!is_string($v)||strlen($v)>800) throw new HttpError(422,'Invalid selection');
    }
    foreach(['related','include_plant_options','source_means','include_context_markers','include_qc','include_comparison_support'] as $field)
        if(isset($s[$field])&&!is_bool($s[$field]))throw new HttpError(422,'Invalid boolean option');
    if(isset($s['evidence_class'])&&!in_array($s['evidence_class'],['direct_M_BS','context','targeted'],true))
        throw new HttpError(422,'Unknown evidence class');
    return $s;
}
function validateExport(string $path):void {
    $v2=$path==='/api/v2/export';
    $options=['columns'=>['compact','full'],'kind'=>$v2?['observations','measurements','translation']:['observations'],
              'format'=>$v2?['csv']:['csv','json']];
    if(array_diff(array_keys($_GET),array_keys($options)))throw new HttpError(422,'Unknown export option');
    foreach($options as $key=>$allowed)
        if(isset($_GET[$key])&&!in_array($_GET[$key],$allowed,true))throw new HttpError(422,'Invalid export '.$key);
}
function csvCell(mixed $value):mixed {
    if(is_array($value))return json_encode($value,JSON_UNESCAPED_UNICODE|JSON_UNESCAPED_SLASHES|JSON_THROW_ON_ERROR);
    if(is_bool($value))return $value?'True':'False';
    if(is_float($value))return json_encode($value,JSON_PRESERVE_ZERO_FRACTION|JSON_THROW_ON_ERROR);
    if(is_string($value)&&preg_match('/^(?:[\t\r\n]|\s*[=+@-])/u',$value))return "'".$value;
    return $value;
}
function sendCsv($stream,string $filename,array $selection):void {
    $provenance=json_encode($selection,JSON_THROW_ON_ERROR);
    rewind($stream);
    header('X-WIMP-Selection: '.$provenance);
    header('Content-Type: text/csv; charset=utf-8');
    header('Content-Disposition: attachment; filename="'.$filename.'"');
    fpassthru($stream);
}
function csvExport(array $data,array $datasets=[],array $extra=[],array $identifiers=[]):void {
    $ids=$data['datasets']??null;
    $selection=$data['selection_provenance']??['release_id'=>$data['release_id'],'selection_revision'=>$data['selection_revision']??null,
        'selection_mode'=>$ids===null?'unknown':'explicit','datasets'=>$ids];
    $fields=['release_id','requested_genes','summary_for','observation_id','dataset_id','species','gene_ids','mapping_methods','feature_id','cluster','m','m_se','bs','bs_se','effect','effect_semantics','effect_origin','sign_flipped','clipped','status','significance','p','q','metric','sample_design','n_m','n_bs','sample_unit','source_file','source_row','source_json','detail'];$obs=[];
    foreach($data['results'] as $r) foreach($r['points'] as $p) {
        $id=$p['observation_id'];if(!isset($obs[$id])) $obs[$id]=array_merge($p,['requested_genes'=>[],'summary_for'=>[]]);
        else mergeSelectedMappings($obs[$id],$p);
        if(isset($r['lookup_provenance'])){
            foreach($r['lookup_provenance'] as $route)$obs[$id]['lookup_provenance'][$route['selection_id']]=$route;
        }
        if(!in_array($r['input'],$obs[$id]['requested_genes'],true))$obs[$id]['requested_genes'][]=$r['input'];
        if($p['contributes_to_summary'] && !in_array($r['input'],$obs[$id]['summary_for'],true))$obs[$id]['summary_for'][]=$r['input'];
    }
    $columns=$_GET['columns']??'compact';
    if(!in_array($columns,['compact','full'],true)) throw new HttpError(422,'Use compact or full columns');
    $metadata=[];foreach($datasets as $dataset)$metadata[$dataset['dataset_id']]=$dataset;
    foreach($obs as &$row){$ds=$metadata[$row['dataset_id']]??[];
        $row['reference']=$ds['reference']??$ds['label']??'';
        $row['light_regime']=$ds['light_regime']??null;$row['abundance_unit']=$ds['abundance_unit']??$ds['metric']??null;
        $row['effect_semantics']=exportSemantics($row);$row['q_value']=$row['q']??null;
    }unset($row);
    if($columns==='compact') $fields=['release_id','observation_id','dataset_id','gene_ids','species','light_regime','m','m_se','bs','bs_se','effect','effect_semantics','q_value','significance','abundance_unit','effect_origin','status','reference'];
    else $fields=array_merge($fields,['light_regime','reference']);
    array_splice($fields,array_search('effect',$fields,true)+1,0,[EFFECT_COLUMN]);
    $fields=array_values(array_unique(array_merge($fields,$extra)));
    if(array_filter($data['results'],fn($r)=>isset($r['lookup_provenance']))){
        $fields=array_values(array_unique(array_merge($fields,['feature_id','source_identifier','requested_identifiers','resolved_wimp_ids','v5_gene_ids','mapping_status','lookup_provenance'])));
        foreach($obs as &$row){
            $row['source_identifier']=$row['protein_group']??$row['source_identifier']??$row['feature_id'];
            $row=array_merge($row,exportLookup(array_values($row['lookup_provenance']??[]),$identifiers));
        }unset($row);
    }
    $out=fopen('php://temp','w+b');try {fputcsv($out,$fields,',','"','');
    foreach($obs as $p) {
        $p['release_id']=$data['release_id'];$line=[];foreach($fields as $key) {
            $line[]=csvCell($p[$key]??null);
        }fputcsv($out,$line,',','"','');
    }sendCsv($out,'wimp-evidence.csv',$selection);
    }finally{fclose($out);}
}
function dispatch(string $private, ?string $requestId=null):void {
    $started = hrtime(true);
    $requestId ??= bin2hex(random_bytes(16));
    header('X-Request-ID: '.$requestId);
    $release = null;
    $failure = null;
    $route = 'unmatched';
    try {
        $path=parse_url($_SERVER['REQUEST_URI']??'/',PHP_URL_PATH);$method=$_SERVER['REQUEST_METHOD']??'GET';
        // Log route names only. Query strings and submitted identifiers are private.
        if (preg_match('~^/(?:healthz|readyz|api/v[12]/(?:release|search|resolve|evidence|export|query|availability|selection|measurements|gene-ids|similar-genes|homology/alignment))$~D', $path)) {
            $route = $path;
        } elseif (str_starts_with($path, '/api/v1/genes/')) {
            $route = '/api/v1/genes/{gene_id}';
        }
        $post=in_array($path,['/api/v1/evidence','/api/v1/resolve','/api/v1/export','/api/v2/selection','/api/v2/gene-ids','/api/v2/similar-genes','/api/v2/evidence','/api/v2/measurements','/api/v2/availability','/api/v2/query','/api/v2/export'],true);
        if($method!==($post?'POST':'GET')) { header('Allow: '.($post?'POST':'GET'));throw new HttpError(405,'Method not allowed'); }
        if($path==='/healthz') { echo '{"ok":true}';return; }
        if(in_array($path,['/api/v1/export','/api/v2/export'],true))validateExport($path);
        if (!is_readable($private.'/config.php')) throw new RuntimeException('Missing configuration');
        $config=require $private.'/config.php';
        $release = $config['release_id'];
        $store=new Store($config);
        if(str_starts_with($path,'/api/v2/')) { require_once __DIR__.'/views.php'; $answer=dispatchV2($store,$path);if($answer===null)return; }
        elseif($path==='/readyz') { $store->checkReadiness(); $answer=['ok'=>true,'release_id'=>$store->manifest['release_id']]; }
        elseif($path==='/api/v1/release') $answer=array_merge($store->publicManifest(),['datasets'=>$store->datasets]);
        elseif($path==='/api/v1/resolve') { $s=$store->select(selection());$answer=['schema_version'=>1,'release_id'=>$store->manifest['release_id'],'selection_provenance'=>$s['selection_provenance'],'results'=>$store->resolve($s['identifiers'])]; }
        elseif($path==='/api/v1/evidence'||$path==='/api/v1/export') {
            $s=selection();unset($s['excluded_loci']);$answer=$store->evidence($s);
            if($path==='/api/v1/export') { $fmt=$_GET['format']??'csv';if($fmt==='csv') { csvExport($answer,$store->datasets,[],$s['identifiers']);return; }if($fmt!=='json') throw new HttpError(422,'Use csv or json'); }
        }
        elseif($path==='/api/v1/search') {
            $q=$_GET['q']??'';if(!is_string($q)||!validUtf8($q)||($len=charLength($q))<2||$len>200) throw new HttpError(422,'Use a query of 2–200 characters');
            $key=normalized($q);
            if($key!=='' && (($store->manifest['alias_index']??0)===1 || is_file(__DIR__.'/alias-index.pack'))){
                require_once __DIR__.'/alias-index.php';
                $rows=array_map(fn($alias)=>['alias'=>$alias],indexedAliases($store,$key));
            }else $rows=$key===''?[]:$store->query('SELECT alias FROM wimp_aliases WHERE LOCATE(?,search_key)>0
                GROUP BY alias ORDER BY MIN(CASE WHEN search_key=? THEN 0 ELSE 1 END),CHAR_LENGTH(alias),alias LIMIT 20',[$key,$key]);
            $answer=['schema_version'=>1,'release_id'=>$store->manifest['release_id'],'matches'=>array_values(array_filter(array_column($rows,'alias'),fn($name)=>!isset($store->manifest['curated_name_review'][normalized($name)])))];
        }
        elseif(preg_match('~^/api/v1/genes/([^/]+)$~',$path,$match)) {
            $id=rawurldecode($match[1]);$rows=$store->query('SELECT payload FROM wimp_genes WHERE gene_id=?',[$id]);if(!$rows) throw new HttpError(404,'Unknown gene');
            $context=null;
            if(isset($store->manifest['relationship_contract'])){require_once __DIR__.'/relationships.php';$context=relationshipContext($store,[$id]);}
            $relations=$context!==null?$context['relationships']:[];
            $aliases=array_values(array_filter($store->query('SELECT alias,method FROM wimp_aliases WHERE gene_id=?',[$id]),fn($r)=>$r['method']!=='curated_symbol'||!isset($store->manifest['curated_name_review'][normalized($r['alias'])])));
            $answer=['schema_version'=>1,'release_id'=>$store->manifest['release_id'],'gene'=>$store->annotate([payload($rows[0]['payload'])])[0],'aliases'=>$aliases,'relationships'=>$relations,'typed_relationships'=>$context['typed_relationships']??[]];
        }else throw new HttpError(404,'Unknown endpoint');
        echo json_encode($answer,JSON_THROW_ON_ERROR|JSON_UNESCAPED_UNICODE|JSON_UNESCAPED_SLASHES);
    } catch (HttpError $e) {
        header_remove('Content-Disposition');
        header('Content-Type: application/json; charset=utf-8');
        http_response_code($e->status);
        $failure = $e->status >= 500 ? 'scientific_dependency' : 'request_rejected';
        echo json_encode(['detail'=>$e->getMessage()]);
    } catch (\Throwable $e) {
        $failure = match (true) {
            $e instanceof \PDOException => 'database_unavailable',
            $e instanceof EvidenceUnavailable => 'observation_integrity',
            default => 'release_unavailable',
        };
        http_response_code(503);
        header_remove('Content-Disposition');
        header('Content-Type: application/json; charset=utf-8');
        echo json_encode(['detail'=>'WIMP is unavailable. Check the private configuration and database import.']);
    } finally {
        $elapsed = round((hrtime(true) - $started) / 1e6, 3);
        if ($failure !== null || $elapsed >= 250) {
            error_log(json_encode(['request_id'=>$requestId, 'status'=>http_response_code() ?: 200,
                'release_id'=>is_string($release) && preg_match('/^[a-zA-Z0-9_-]{1,100}$/D', $release) ? $release : null,
                'route'=>$route, 'failure_class'=>$failure, 'elapsed_ms'=>$elapsed]));
        }
    }
}
