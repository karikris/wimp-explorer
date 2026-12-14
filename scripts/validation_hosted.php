<?php
// Temporary read-only audit helper. Never included in a deployment package.
declare(strict_types=1);
ini_set('display_errors','0');
header('Content-Type: application/json');header('Cache-Control: no-store');
if(($_SERVER['REQUEST_METHOD']??'')!=='POST'||!hash_equals('TOKEN_HASH',hash('sha256',$_SERVER['HTTP_X_VALIDATION_TOKEN']??''))){http_response_code(404);exit;}
try {
 $c=require '/home/plant129/wimp-private/config.php';
 $db=new PDO($c['dsn'],$c['user'],$c['password'],[PDO::ATTR_ERRMODE=>PDO::ERRMODE_EXCEPTION,PDO::ATTR_EMULATE_PREPARES=>false,PDO::ATTR_DEFAULT_FETCH_MODE=>PDO::FETCH_ASSOC]);
 $db->exec('SET SESSION TRANSACTION READ ONLY');
 $tables=['wimp_datasets','wimp_genes','wimp_aliases','wimp_links','wimp_observations','wimp_observation_blocks'];
 $s=$db->prepare('SELECT manifest FROM wimp_release WHERE release_id=?');$s->execute([$c['release_id']]);$manifest=json_decode($s->fetchColumn(),true,512,JSON_THROW_ON_ERROR);
 $table=$_GET['table']??'';
 if($table===''){
  $counts=[];foreach($tables as $t)$counts[$t]=(int)$db->query('SELECT COUNT(*) FROM '.$t)->fetchColumn();
  echo json_encode(['manifest'=>$manifest,'counts'=>$counts,'backend_sha256'=>hash_file('sha256','/home/plant129/wimp-private/backend.php')],JSON_THROW_ON_ERROR);exit;
 }
 if(!in_array($table,$tables,true)){http_response_code(422);exit;}
 $offset=filter_var($_GET['offset']??'',FILTER_VALIDATE_INT,['options'=>['min_range'=>0,'max_range'=>10000000]]);
 if($offset===false){http_response_code(422);exit;}
 $limit=$table==='wimp_observation_blocks'?50:($table==='wimp_genes'?2500:25000);
 $orders=['wimp_datasets'=>'dataset_id','wimp_genes'=>'gene_id','wimp_aliases'=>'search_key,gene_id,method','wimp_links'=>'gene_id,observation_id,method','wimp_observations'=>'observation_id','wimp_observation_blocks'=>'block_id'];
 $rows=$db->query('SELECT * FROM '.$table.' ORDER BY '.$orders[$table].' LIMIT '.$limit.' OFFSET '.$offset)->fetchAll();
 foreach($rows as &$r)if(isset($r['payload']))$r['payload']=base64_encode($r['payload']);unset($r);
 echo json_encode(['release_id'=>$manifest['release_id'],'rows'=>$rows,'next_offset'=>$offset+count($rows)],JSON_THROW_ON_ERROR);
}catch(Throwable $e){http_response_code(503);echo '{"error":"read_only_audit_failed"}';}
