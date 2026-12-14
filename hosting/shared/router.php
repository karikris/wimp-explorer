<?php
$path=parse_url($_SERVER['REQUEST_URI'],PHP_URL_PATH);
if(str_starts_with($path,'/api/') || in_array($path,['/healthz','/readyz'],true)) {
 require $_SERVER['DOCUMENT_ROOT'].'/api/index.php';return true;
}
if(preg_match('~^/landing-[0-9a-f]{16}\.json\.gz$~D',$path) && !is_file($_SERVER['DOCUMENT_ROOT'].$path)) {
 http_response_code(404);return true;
}
$config = is_file(__DIR__.'/retired-docs.json') ? __DIR__.'/retired-docs.json' : dirname(__DIR__,2).'/config/retired-docs.json';
if (is_file($config)) {
    $roots = json_decode(file_get_contents($config), true, flags: JSON_THROW_ON_ERROR);
    $parts = explode('/', ltrim(rawurldecode($path), '/'));
    if (str_starts_with($parts[0], 'release-')) array_shift($parts);
    if (in_array($parts[0] ?? '', $roots, true)) {
        http_response_code(404);
        return true;
    }
}
return false;
