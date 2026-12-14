<?php
declare(strict_types=1);
namespace Wimp\Shared;

function readExact($file,int $length):string {
    $buffer='';
    while(strlen($buffer)<$length){
        $chunk=fread($file,$length-strlen($buffer));
        if(!is_string($chunk) || $chunk==='')throw new EvidenceUnavailable('Truncated alias index');
        $buffer.=$chunk;
    }
    return $buffer;
}

function indexedAliases(Store $st,string $key):array {
    $path=__DIR__.'/alias-index.pack';
    $fileSize=is_file($path)?filesize($path):false;
    if($fileSize===false || $fileSize<8)throw new EvidenceUnavailable('Cannot open alias index');
    $expectedHash=$st->manifest['alias_index_sha256']??null;
    if(is_string($expectedHash) && $expectedHash!==''){
        static $verified=[];
        $token=$path.':'.$fileSize.':'.(filemtime($path)?:0).':'.$expectedHash;
        if(!isset($verified[$token])){
            $actual=hash_file('sha256',$path);
            if(!is_string($actual) || !hash_equals($expectedHash,$actual))
                throw new EvidenceUnavailable('Alias index integrity mismatch');
            $verified[$token]=true;
        }
    }
    $file=fopen($path,'rb');
    if(!$file)throw new EvidenceUnavailable('Cannot open alias index');
    try{
        $unpacked=unpack('N',readExact($file,4));
        if(!$unpacked || !isset($unpacked[1]))throw new EvidenceUnavailable('Invalid alias index header');
        $size=(int)$unpacked[1];
        if($size<2||$size>16000000||(4+$size)>$fileSize)throw new EvidenceUnavailable('Invalid alias index header');
        $header=decoded(readExact($file,$size));
        if(($header['release']??null)!==$st->manifest['release_id']
            || !is_array($header['pages']??null) || !is_array($header['grams']??null))
            throw new EvidenceUnavailable('Alias index release mismatch');
        $read=static function($range)use($file,$size,$fileSize):string{
            if(!is_array($range) || count($range)!==2 || !is_int($range[0]) || !is_int($range[1]))
                throw new EvidenceUnavailable('Invalid alias index');
            [$offset,$length]=$range;
            if($offset<0 || $length<=0 || $length>16000000 || (4+$size+$offset+$length)>$fileSize || fseek($file,4+$size+$offset)!==0)
                throw new EvidenceUnavailable('Invalid alias index');
            $bytes=gzdecode(readExact($file,$length));
            if($bytes===false)throw new EvidenceUnavailable('Invalid alias frame');
            return $bytes;
        };
        $chars=preg_split('//u',$key,-1,PREG_SPLIT_NO_EMPTY);
        if(!is_array($chars) || !$chars)return [];
        $n=min(3,count($chars));$tokens=[];
        for($i=0;$i<=count($chars)-$n;$i++)$tokens[implode('',array_slice($chars,$i,$n))]=true;
        $bits=null;
        foreach(array_keys($tokens) as $token){
            if(!isset($header['grams'][$token]))return [];
            $mask=$read($header['grams'][$token]);
            $bits=$bits===null?$mask:($bits & $mask);
        }
        $exact=array_column($st->query('SELECT DISTINCT alias FROM wimp_aliases WHERE search_key=? ORDER BY CHAR_LENGTH(alias),alias LIMIT 20',[$key]),'alias');
        $ranked=array_fill_keys($exact,true);
        $page=null;$rows=[];
        for($i=0,$end=strlen($bits);$i<$end && count($ranked)<20;$i++){
            $i+=strspn($bits,"\0",$i);
            if($i===$end)break;
            $byte=ord($bits[$i]);
            for($j=0;$j<8 && count($ranked)<20;$j++){
                if(!($byte & (1<<$j)))continue;
                $rank=$i*8+$j;$next=intdiv($rank,128);
                if(!isset($header['pages'][$next]))throw new EvidenceUnavailable('Invalid alias page');
                if($next!==$page){$rows=decoded($read($header['pages'][$next]));$page=$next;}
                if(!isset($rows[$rank%128]) || !is_array($rows[$rank%128]) || count($rows[$rank%128])<2)
                    throw new EvidenceUnavailable('Invalid alias row');
                [$alias,$candidate]=$rows[$rank%128];
                if(str_contains((string)$candidate,$key))$ranked[(string)$alias]=true;
            }
        }
        return array_map('strval',array_keys($ranked));
    }finally{fclose($file);}
}
