# Qualified all-maize delivery for WIMP Explorer v0.1.0

**Software/data qualification passed for clean source commit `9b5e5805f2fd92b4a495605683314b81bb9cfe23`. Publication remains pending manuscript corrections and the final public release/archival actions.**

The designated original candidate is `2026-12-07-all-maize-pub-v1`, manifest SHA-256 `0e29d0e3b8bbfdd16b1977aba27c2be8f525e07efec8bd4452c5fd28d8411969`. Its exact delivery was not recovered. The distinct qualified reconstruction is **`2026-12-09-all-maize-pub-v1-reconstructed`**, manifest SHA-256 **`be91dd3f679153eb061797ac4ac653b41ef461a792afe3dde6ac7cb010f90e0c`**. The earlier cleanup candidate is retained solely as a historical comparison baseline and authenticated projection donor.

| Gate | Result |
| --- | --- |
| Scientific equivalence before qualification | Original source hashes, policy fields, all 107 added links (39 public, 68 archived), all 23 Tausta exclusions and both Borba orientation ledgers match the historical audit |
| Independent reconstruction | Reproduced the same reconstructed manifest bytes |
| Native browser matrix | 150 passed; zero skipped, failed or flaky |
| PHP browser matrix | 150 passed; zero skipped, failed or flaky |
| Native/PHP receipt verification | Passed against the same clean source commit and manifest |
| Strict landing/backend comparison | Passed, including both selection CSV replays and all five Calace q-value rescalings |
| Independent scientific API replay | Passed through separately installed native and separately restored PHP readers |
| Full restored relationship tables | All 111,776 memberships and 39,353 family payloads match scientific Parquet; payload comparison is byte for byte |
| Exhaustive relationship classification | All 111,776 core genes across 39,353 families agree with the native inference index and PHP classifier |
| Scientific inputs | All 17 authenticated and staged as regular files |
| Restore and fault recovery | 344,746 observations, 329,121 public links, 1,379 blocks and 918,729 prepared locations reconciled; 117 recovery responses reproduced byte for byte |
| Python normal and optimized runs | Each: 539 passed, one skipped, zero failed; optimized run emitted the expected pytest assertion warning |
| MySQL 8.4 | Not exercised; the sole skip requires a dedicated service. PHP qualification used MariaDB 11.8.6 |
| Calace preservation | All 1,376 observations, including all 233 incomplete-replicate rows, retain their original partition bytes |
| Bezrutczyk preservation | Exact deposited workbook and observation partition preserved |
| Frontend preservation | Complete tracked `web/` tree is identical to upstream `ef7bb94` |
| Offline installation | Exact native runtime and full Python analysis/test environment each reproduced from their own wheelhouse |
| Native full-delivery archive | Restored and validated, including every optional native serving asset |
| Hosting storage | 178,421,760 allocated bytes; largest table 54,525,952 bytes, within the documented bounds |
| Citation and source checks | CFF 1.2.0 validation, Ruff, documentation excerpts/routes and release validation passed |

Both current manuscript figures, the three historical numerical panels and the alignment viewport were exported independently through both readers. PHT2 reproduces the reported mean and p-value but has **11** contributing datasets where the manuscript says 10. The remaining ten fixed Figure 1/2 claims, six explicit subset claims, four detection summaries and additional recorded point/range claims match. The LCAA prose mean and p-value reproduce under the seven-dataset bulk-RNA-only interpretation; the original selector and the text's six-dataset/Ribo wording still need clarification. [Claim coverage](MANUSCRIPT-COVERAGE.md) · [Proposed amendments and publication dependencies](PUBLICATION-AMENDMENTS.md)

The workbook check authenticates the deposited input and its internal numerical consistency. It does not reproduce raw-count-to-workbook generation. The exact saved manuscript was unavailable; its identity and claim transcription come from the prior authenticated review. [Machine summary](summary.json) · [Native qualification](native/receipt.json) · [PHP qualification](php/receipt.json) · [Strict comparison](backend-comparison.json) · [Independent API result](scientific-api.json) · [Independent replay and complete test outcome](independent-replays.json)

Qualification used CPython 3.14.5, PHP 8.5.4, MariaDB 11.8.6, Node 24.23.0, npm 12.2.3 and react-msaview 11.3.0. The exact Python inventories, browser execution matrices, web resolution lock/receipt and offline installation inventories accompany the receipts. Each reader authenticated its own baked landing bundle; the decoded metadata and query values matched.

The full private artifact directory is `/home/toffe/wimp-data/maintenance/qualify-explorer-all-maize-20261209/final-run/artifacts`; its sibling `provenance/` binds the clean source archive and complete artifact inventory. It contains the scientific and full native deliveries, PHP serving archive, all three SQL inputs, both Python wheelhouses, installed JavaScript archive, all 17 scientific inputs, authenticated reconstruction parents, native inference index, raw responses, figures and exact host orchestration. [Delivery fingerprints](delivery-inputs.json) · [Run inventory](run.json) · [Deposited file mapping](deposit-files.json)

Keep study-data deliveries private under the existing release policy. The GitHub repository is currently private; a release draft does not establish public code availability. Final manuscript text, workbook redistribution terms, public visibility and real archival identifiers remain publication dependencies. No DOI has been invented.

## Reproduction

Verify the saved receipts from a clean checkout of qualified commit `9b5e5805f2fd92b4a495605683314b81bb9cfe23`. The subsequent evidence commit adds documentation and deposited outputs; its HEAD is intentionally different. A new qualification at another HEAD must create fresh receipts.

The [construction guide](RECONSTRUCTION.md) gives the pinned parents, explicit scientific policy and fresh serving preparation. Restore `native-delivery.tar.gz` for native qualification; it includes optional homology and label packs omitted by the science-only archive. The archived native serving tree supplies the frontend. Use the SQL inputs and PHP serving archive with the [independent qualification commands](../../developer/releases.md#check-a-release-before-serving-it), choosing normalized Friso feature `97`.

Run the fixed manuscript and subset verifiers against separate loopback origins as documented in the construction guide. The fixed-claim verifier deliberately exits nonzero for PHT2's count discrepancy. It must not be treated as a fully matching manuscript gate. The LCAA assay interpretations are calculations from independently saved API point inventories, not a recovered author selector or a fresh subset-endpoint invocation.

## Retained initial failure

The initial source `0fe9b7c` passed both browser matrices but failed full qualification: its raw build included a historical generated catalogue, and its SQL family payloads lacked canonical annotation fields. Its full live Python run had nine failures, 528 passes and one skip. Those records remain in [initial-failure/](initial-failure/), and the complete initial archive remains in the parent maintenance directory with its separately verified inventory. The repaired run above rebuilt both relationship tables from scientific Parquet and used a clean generated catalogue. No scientific manifest or tracked frontend file changed during this repair. A transient replay invocation also correctly rejected the PHP resolver's temporary untracked directory; it was rerun after the checkout became clean.

The historical [audit](historical-audit.json), [original all-maize receipt](historical-qualification.json) and earlier cleanup evidence retain their original identities and scopes. They are not substituted for this run's receipts.
