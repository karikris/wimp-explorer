# All-maize publication delivery

The designated manuscript candidate is `2026-12-07-all-maize-pub-v1`, manifest SHA-256 `0e29d0e3b8bbfdd16b1977aba27c2be8f525e07efec8bd4452c5fd28d8411969`. Its exact delivery was not found in the local scientific registry, recovery trees or manuscript archives. It is reconstructed under the distinct identity **`2026-12-09-all-maize-pub-v1-reconstructed`**, manifest SHA-256 **`be91dd3f679153eb061797ac4ac653b41ef461a792afe3dde6ac7cb010f90e0c`**. The old `2026-12-07-ten-plant-cleanup` candidate is retained solely as a historical comparison baseline and authenticated projection donor.

## Scientific equivalence before qualification

The [original audit](historical-audit.json) identifies the Weissmann parent, source hashes, complete added-link ledger, Tausta source rows and both Borba orientation checks. Its SHA-256 is `ea6756b78bdb2b8f8fc4ec5a8c57e37812595b352be4310bd06cfebed6da1f98`. The [original qualification](historical-qualification.json) records the previous software environment; it does not qualify Explorer's reconstruction.

The reconstruction authenticates parent manifest `d9a40f412f6ce4152d426a3d9850bf9bf5b8cc18d7161dad1e1d7d0608712df4`, authenticates and validates the cleanup projection donor, and executes `publication-2026-12-07`. All source hashes, policy fields, 107 added links (39 public, 68 archived), absence of removed or unsupported links, 23 excluded Tausta fits and both Borba orientation ledgers match the original audit exactly. Friso's 131 numeric feature IDs are normalized under the same policy. All 1,376 Calace rows, including the 233 incomplete-replicate observations, and the authenticated Bezrutczyk observation partition retain their original bytes. No expression values are used to infer orthology. The ten-plant inference, its canonical projected relationships and packed alignments come from the authenticated ten-plant donor. Release-bound label metadata is rebound while preserving its complete payload.

This establishes source-policy and recorded row-level scientific equivalence. It does not establish byte identity with the unavailable original full delivery. The different manifest, new release identity, explicit reconstruction receipt and fresh qualification preserve that distinction. Inherited `software_versions` describe the original compilation; the reconstruction and qualification environments are recorded separately.

## Reconstruct and qualify

Use new output paths and the source inputs listed in the historical audit and the [study input register](../ten-plant-manuscript/README.md#obtain-the-study-inputs).

```bash
python scripts/reconstruct_all_maize_release.py \
  --parent "$weissmann" --donor "$cleanup" --source "$study_inputs" \
  --historical-audit docs/evidence/all-maize-publication/historical-audit.json \
  --output "$work/2026-12-09-all-maize-pub-v1-reconstructed" \
  --receipt "$artifacts/reconstruction.json"
release="$work/2026-12-09-all-maize-pub-v1-reconstructed"
# Preserve any generated catalogue from earlier candidates outside the checkout.
if test -d web/public/gene-catalogue; then
  mv web/public/gene-catalogue "$work/previous-generated-catalogue"
fi
python scripts/build_catalogue.py --release "$release"
python scripts/resolve_web_dependencies.py --output "$artifacts/site-resolution"
uv build --wheel --out-dir "$artifacts/dist"
python scripts/package.py --release "$release" --output "$artifacts/science.tar.gz"
python scripts/prepare_all_maize_delivery.py --release "$release" \
  --baseline-delivery "$historical_delivery_arguments" --annotation-data "$annotation_data" \
  --output "$artifacts/delivery"
```

The PHP builder authenticates the baseline SQL, imports it into an empty socket-only MariaDB instance, regenerates all public expression blocks, links, aliases, canonical relationship members and complete family annotation payloads, reachable locations and support masks from this candidate, and bakes its own landing bundle. Run the [independent native and PHP qualification](../../developer/releases.md#check-a-release-before-serving-it) using the generated `delivery-arguments.json`. Use normalized Friso probe `97`, Borba `Zm00001d039669`/`borba_10h` and Nix `SEVIR.2G003900`/`nix2026_ribaq_ml`.

For the historical numerical panels, supply `--manifest-sha256` to `replay_ten_plant_panels.py`, and both `--manifest "$release/manifest.json" --manifest-sha256 "$digest"` to the renderer. This binds the new release explicitly while retaining the original numerical and marker targets; historical receipts stay unchanged. The panel receipt records the policy-authorized Friso feature-label transformation (for example, `182.0` to `182`) without changing values or observation identities.

## Current manuscript scope

[The fixed claim specification](../../../config/manuscript-gene-set-20261208.json) records eleven loci from the authenticated 384,022-byte `WIMP v2.docx` (SHA-256 `d4fd90f57691bc161d103f6b2a1c44732ba50b1f3a0fe52e4ecee608719fb888`). It was recovered from the prior local review at `3e7b068eeda01a37354d8c305b186b60591c3644`; this execution does not reauthenticate the unavailable DOCX. Its corresponding verifier and subset tests are retained and extended to support independent HTTP readers.

```bash
python scripts/replay_manuscript_gene_set.py --release "$release" \
  --manifest-sha256 "$digest" --origin "$origin" --output "$work/gene-set.json"
python scripts/replay_manuscript_subsets.py --release "$release" \
  --manifest-sha256 "$digest" --origin "$origin" \
  --workbook docs/bezrutczyk-reanalysis/Bezrutczyk_2021_re-analysis.xlsx \
  --output "$work/subsets.json"
```

The gene-set verifier exits nonzero when a printed claim differs, even when its calculation is valid. Full backend qualification and manuscript numerical agreement are separate results. The initial all-maize calculation matches ten of eleven fixed claims; PHT2 has 11 contributing datasets, whereas the manuscript says 10, with its reported mean and p-value reproduced. The LCAA prose mean/p reproduces under the seven-dataset bulk-RNA-only interpretation, while its original selector and wording still need clarification. All four detection claims now bind uniquely. Raw-to-workbook generation and the original DOCX were not rerun or reauthenticated here. [Completed qualification and publication status](README.md) records the actual clean source commit and remaining manuscript/publication actions.

## Initial qualification and serving repair

At source commit `0fe9b7c749cc58048dff7dc885ea3c303ed2111d`, both complete browser matrices passed 150 executions, but the complete qualification did not pass. Strict comparison rejected a historical generated catalogue that had been included in the raw build. Enabling the full live PHP test suite also found nine exact-response failures: the old SQL family payloads lacked annotation fields present in the scientific release. The first complete Python live run recorded 528 passes, nine failures and one MySQL 8.4 skip; its optimized repeat was stopped after identifying the same serving defect. These failures are retained rather than relabelled as successes.

The repaired preparation regenerates both relationship tables from the checksummed canonical Parquet tables, omits the unsupported stored-compartment declaration, and authenticates every decoded search-index page and gram bitmap before retaining an existing release-bound pack. Different Python set iteration can change the packed frame order without changing any index contents. A fresh build contains only the candidate's generated catalogue. These repairs change serving artifacts and verification tools; they preserve the scientific manifest and every tracked frontend file. Both readers and complete comparisons are requalified after the repair.
