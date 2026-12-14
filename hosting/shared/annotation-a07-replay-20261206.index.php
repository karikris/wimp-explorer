<?php
declare(strict_types=1);
// Public wrapper. If the document root is nested under public_html, set this to
// the absolute private directory (/home/ACCOUNT/wimp-private) before upload.
$prefix='/release-annotation-a07-replay-20261206';
if(str_starts_with($_SERVER['REQUEST_URI'],$prefix.'/'))$_SERVER['REQUEST_URI']=substr($_SERVER['REQUEST_URI'],strlen($prefix));
$root=dirname(__DIR__,3).'/wimp-private/annotation-a07-replay-20261206';
$private=$root.'/runtime';
ini_set('display_errors', '0');
header('Content-Type: application/json; charset=utf-8');
header_remove('X-Powered-By');
header('X-Content-Type-Options: nosniff');
header('X-Frame-Options: SAMEORIGIN');
header('Referrer-Policy: strict-origin-when-cross-origin');
header('Permissions-Policy: camera=(), microphone=(), geolocation=()');
header("Content-Security-Policy: default-src 'none'; frame-ancestors 'self'");
$https = strtolower((string)($_SERVER['HTTPS'] ?? ''));
if ($https === 'on' || $https === '1') header('Strict-Transport-Security: max-age=31536000');
header('Cache-Control: no-store');
$started = hrtime(true);
$requestId = bin2hex(random_bytes(16));
header('X-Request-ID: '.$requestId);
try {
    if (!is_readable($private.'/backend.php')) throw new RuntimeException('Missing backend');
    require $private . '/backend.php';
    \Wimp\Shared\dispatch($private, $requestId);
} catch (Throwable $e) {
    error_log(json_encode(['request_id'=>$requestId, 'release_id'=>null, 'route'=>'bootstrap',
        'failure_class'=>'runtime_load', 'status'=>503, 'elapsed_ms'=>round((hrtime(true)-$started)/1e6, 3)]));
    http_response_code(503);
    echo json_encode(['detail' => 'WIMP is unavailable. Check the private configuration and database import.']);
}
