<?php
// Local CLI verification only. Never included in deployment archives.
require 'hosting/shared/backend.php';
$config=require getenv('WIMP_SHARED_PRIVATE').'/config.php';
$store=new \Wimp\Shared\Store($config);
$s=$store->db->query('SELECT block_id,payload FROM wimp_observation_blocks ORDER BY block_id');
while($r=$s->fetch()) { echo pack('NN',(int)$r['block_id'],strlen($r['payload'])).$r['payload']; }
echo pack('NN',0,0);
$s=$store->db->query('SELECT observation_id,dataset_id,species,block_id,record_index FROM '.$store->observationTable.' ORDER BY observation_id');
while($r=$s->fetch()) echo json_encode(array_values($r),JSON_THROW_ON_ERROR)."\n";
