Qualification passed for software commit `32fd1d575721d0468e4bfa4bb452fe4d83034987` against scientific release `2026-12-07-ten-plant-cleanup`, manifest SHA-256 `608e7fde32b48e26bb7fe2c7337be7f0c219ae8ab0a42c3a7cb640349b1810a3`.

The candidate was checked out cleanly in an isolated worktree. A fresh wheel was independently rebuilt and checked by the native qualifier. Native and PHP serving trees were baked separately against their own readers. All PHP imports, fault injection and recovery checks used disposable MariaDB instances with TCP disabled.

| Gate | Result |
| --- | --- |
| Deposited evidence and scientific inputs | 31 files and all 17 scientific inputs verified against the historical inventories |
| Scientific release | Raw manifest digest matched and release validation passed |
| Native prepared browser matrix | 150 passed, 0 skipped, 0 failed, 0 flaky, including Firefox |
| PHP prepared browser matrix | 150 passed, 0 skipped, 0 failed, 0 flaky, including Firefox |
| Native and PHP receipt verification | Passed for the same clean commit and scientific manifest |
| Strict landing comparison | Identical decoded metadata and query values, with each bundle authenticated by its own content hash |
| Strict backend comparison | Passed contributor membership, Friso shared loci, Borba one-sided abundance, Nix exclusions, all five Calace rescalings and both CSV selection replays |
| Independent scientific API replay | Passed through separately installed native and separately restored PHP readers |
| Manuscript panel values | Native, PHP and original-capture replays passed the saved PetC, John, Majeran and OG0017354 examples |
| Panel exports | Both readers reproduced all three historical SVG files byte for byte and passed the alignment gene, anchor and viewport checks |
| Restore recovery | 344,746 observations, 329,082 links, 1,379 blocks and 918,549 prepared locations reconciled across 118,932 loci. Recovery reproduced 117 responses byte for byte |
| Python tests | Normal and optimised runs each had 418 passed, 84 skipped and 0 failed. The optimised run emitted the expected pytest assertion warning |
| Resolved environment archive | Offline installation reproduced the native environment exactly |

The fresh native and PHP alignment PNGs are identical to each other, SHA-256 `e492a5ed05d098f5470b9b8b937dca6bf36fd7ba6d806b1c03503677c9b8f994`, with dimensions 1320 × 361. Their bytes differ from the historical PNG, whose SHA-256 is `1e005e63019e07bd91909fc491028fae9a26cb1657af1eef114fb5774eebcd0a`. The render receipts preserve this difference. [Native render receipt](native-figures/render.json) · [PHP render receipt](php-figures/render.json)

Qualification used CPython 3.14.5, PHP 8.5.4 and MariaDB 11.8.6. Both web resolutions used Node 24.23.0, npm 9.2.0, react-msaview 11.3.0 and lockfile SHA-256 `610d4fb4578ca81db839131b3dbe578112ecac4cdbd5c0ed6bd4a5f88fc437be`. Browser versions were Chromium 159.0.8154.6 and Firefox 159.0. Exact Python distributions, npm locks, browser identities and the verified offline wheel inventory are deposited here. [Environment and outcome summary](summary.json) · [Native dependencies](native/dependencies.json) · [Offline installation](native-wheelhouse/offline-install.json)

The Python skip ledger identifies unavailable historical-release fixtures, live parity endpoints, source-input fixtures and a dedicated MySQL 8.4 service. The complete prepared browser matrices and explicit scientific release comparisons above ran separately with zero skips. MySQL 8.4 parity remains unverified by this run. [Optimised test log and skip ledger](pytest-optimized.log)

The original `36dfc2c` failure record remains at its historical location. Its bytes and associated diagnostic logs are also retained in the local artifact archive. The new strict comparison passed without changing that record. [Historical failure](../reported-failures.json) · [Strict landing result](landing-comparison.json) · [Complete strict comparison](backend-comparison.json) · [Independent API result](scientific-api.json)

The local full artifact directory is `$WIMP_DATA/maintenance/qualify-explorer-32fd1d5/artifacts`. Its sibling `provenance/` contains the clean source tar and run inventory. Source archive SHA-256 is `2cdb1e546273370d8e390f146da6116f2949ab32be82cc405c0996d012126c2d`, with 22,865,920 bytes. The recording tool successfully verified the complete archive. Scientific and serving archives, SQL input references, wheelhouse, installed JavaScript archive, raw panel responses and execution logs are retained locally. [Complete run inventory](run.json) · [Delivery hashes](delivery-inputs.json) · [Deposited file mapping](deposit-files.json)

The [R workflow and workbook relocation](../../../bezrutczyk-reanalysis/README.md) is a separate working-tree change. This qualification identifies the clean source commit above. PR #2 is open at that commit for review. [Recorded PR state](pr2-final-state.json)
