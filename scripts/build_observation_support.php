<?php
declare(strict_types=1);

use Wimp\Shared\Store;
use function Wimp\Shared\{datasetV2,observationMarkMask,payload};

if(PHP_SAPI!=='cli' || $argc!==2)exit("Usage: php scripts/build_observation_support.php /absolute/path/to/private/config.php\n");
require __DIR__.'/../hosting/shared/backend.php';
require_once __DIR__.'/../hosting/shared/views.php';
$store=new Store(require $argv[1]);
$release=$store->manifest['release_id'];
$datasets=[];
foreach($store->datasets as $dataset)$datasets[$dataset['dataset_id']]=datasetV2($dataset);
$db=$store->db;
$db->exec('CREATE TABLE IF NOT EXISTS wimp_observation_support (
 release_id VARCHAR(100) CHARACTER SET ascii NOT NULL, block_id INT UNSIGNED NOT NULL,
 masks BLOB NOT NULL, PRIMARY KEY(release_id,block_id)
) ENGINE=InnoDB');
$db->beginTransaction();
$insert=$db->prepare('INSERT INTO wimp_observation_support (release_id,block_id,masks) VALUES (?,?,?)
 ON DUPLICATE KEY UPDATE masks=VALUES(masks)');
$count=0;
foreach($store->query('SELECT block_id,record_count FROM wimp_observation_blocks ORDER BY block_id') as $block){
 $rows=payload($store->query('SELECT payload FROM wimp_observation_blocks WHERE block_id=?',[$block['block_id']])[0]['payload']);
 if(count($rows)!==(int)$block['record_count'])throw new RuntimeException('Observation block size mismatch');
 $masks='';
 foreach($rows as $row)$masks.=chr(isset($datasets[$row['dataset_id']])?observationMarkMask($row,$datasets[$row['dataset_id']]):0);
 $insert->execute([$release,$block['block_id'],$masks]);
 $count+=strlen($masks);
}
$db->commit();
printf("%s: indexed %d observation positions (%d mask bytes).\n",$release,$count,$count);
