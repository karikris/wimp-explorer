<?php
declare(strict_types=1);

// Write the isolated development configuration outside the document root.
$socket=getenv('WIMP_PREVIEW_SOCKET');
$database=getenv('WIMP_PREVIEW_DB');
$release=getenv('WIMP_PREVIEW_RELEASE');
if (!$socket || filetype($socket)!=='socket' || !is_string($database) || !is_string($release)
    || !preg_match('/^wimp_prep_[0-9]{8}(_expression)?$/D',$database)
    || !preg_match('/^([0-9]{4}-[0-9]{2}-[0-9]{2})-(?:prep-)?(expression-)?deed24c3046dd8c8$/D',$release,$date)
    || $database!=='wimp_prep_'.str_replace('-','',$date[1]).(empty($date[2])?'':'_expression')) {
    throw new RuntimeException('Expected the isolated local ten-plant release');
}
umask(0077);
file_put_contents($argv[1], "<?php return ".var_export([
    'dsn'=>"mysql:unix_socket=$socket;dbname=$database;charset=utf8mb4",
    'user'=>'root',
    'password'=>'',
    'release_id'=>$release,
],true).";\n",LOCK_EX);
