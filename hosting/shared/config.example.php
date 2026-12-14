<?php
// Copy to config.php OUTSIDE the subdomain document root. Never commit credentials.
return [
    'dsn' => 'mysql:host=localhost;dbname=ACCOUNT_wimp;charset=utf8mb4',
    // Optional PDO DSNs and credentials via environment variables.
    // The homology schema contains wimp_family_frames and the matching wimp_release row.
    'evidence_dsn' => getenv('WIMP_DB_EVIDENCE') ?: null,
    'homology_dsn' => getenv('WIMP_DB_HOMOLOGY') ?: null,
    'user' => getenv('WIMP_DB_USER') ?: 'ACCOUNT_wimpweb',
    'password' => getenv('WIMP_DB_PASSWORD') ?: 'REPLACE_ON_SERVER',
    'homology_user' => getenv('WIMP_DB_HOMOLOGY_USER') ?: null,
    'homology_password' => getenv('WIMP_DB_HOMOLOGY_PASSWORD') ?: null,
    'release_id' => 'RELEASE_ID_FROM_BUILD_JSON',
];
