# Releases

WIMP v0.1.0 is the first public software version. The designated manuscript candidate is `2026-12-07-all-maize-pub-v1`, manifest SHA-256 `0e29d0e3b8bbfdd16b1977aba27c2be8f525e07efec8bd4452c5fd28d8411969`. A distinct reconstruction and its fresh qualification are documented in the [all-maize record](../evidence/all-maize-publication/README.md); cleanup receipts remain historical. The [changelog](../../CHANGELOG.md) records the software version and its qualification evidence.

A WIMP result depends on four things: the software version (Git commit), the data release, the serving files built from it, and the selection on screen. Record all four for any value you report.

## What a data release is

A data release is a directory with a release ID, a `manifest.json`, the processing policy used to build it, and checksummed Parquet tables. The manifest lists every file with its SHA-256 checksum, the input files and their checksums, the software versions, the public datasets and the display defaults. A release is never modified; changes produce a new release with a new ID.

The running site reports its release at `/api/v2/release`.

## Package a release

```sh
python scripts/package.py --release "$release" --output "$science_archive"
python scripts/package_serving.py --site "$site" --runtime "$runtime" --dist web/dist \
  --manifest "$release/manifest.json" --output "$serving_archive"
```

- `package.py` writes the release and every file its manifest lists into one archive, restores it in an empty directory and validates it.
- `package_serving.py` builds the files the web server needs: the Astro site, the pre-rendered landing page, annotation downloads, the PHP runtime and the gene-label file. See [Hosting](hosting.md#building-the-site).

## Check a release before serving it

Two readers serve WIMP data: the PHP reader used on the public site and the Python reader used for development. Before a release is served, both are checked against the same release, from the same clean Git commit, and compared.

Set the delivery files first: `science_archive` and `serving_archive` from [Package a release](#package-a-release); `parent_sql`, `annotation_sql` and `support_sql` (the three database dumps, imported in that order); `schema` (the database name used by the dumps); `router` (the Apache router for this release); `wheel` (the built Python wheel); and `artifacts` (a new directory outside the checkout).

```bash
restore="$artifacts/restore.json"
php_evidence="$artifacts/php"
native_evidence="$artifacts/native"
files=(--science-archive "$science_archive" --serving-archive "$serving_archive"
  --parent-sql "$parent_sql" --annotation-sql "$annotation_sql" --support-sql "$support_sql")
python scripts/qualify_observation_restore.py "${files[@]}" --release-id "$release_id" --schema "$schema" --receipt "$restore"
prepared=("${files[@]}" --restore-receipt "$restore" --router "$router" --output "$php_evidence")
python scripts/qualify_browser_release.py qualify "${prepared[@]}"
python scripts/qualify_browser_release.py verify "${prepared[@]}"

native=(--release "$release" --wheel "$wheel" --output "$native_evidence")
python scripts/qualify_native_release.py qualify "${native[@]}" --annotation-data "$site/annotation-data" --run-browser
python scripts/qualify_native_release.py verify "${native[@]}"
python scripts/compare_qualified_candidate.py "${prepared[@]}" --friso-feature 97.0 \
  --native-release "$release" --native-receipt "$native_evidence" --wheel "$wheel" \
  --one-sided-gene "$one_sided_gene" --one-sided-dataset "$one_sided_dataset" \
  --nix-gene "$nix_gene" --nix-dataset "$nix_dataset" \
  --comparison-report "$artifacts/backend-comparison.json"
```

- `qualify_observation_restore.py` restores the database into an empty server, checks every stored measurement against the Parquet tables, and confirms that a deliberately damaged copy is rejected. It needs `PHP_BIN` (PHP with PDO MySQL) and `WIMP_MARIADB_BASEDIR` (a MariaDB installation).
- The two `qualify_*` scripts build the site and run the full browser test suite against each reader; `verify` re-checks the recorded result.
- `compare_qualified_candidate.py` starts both readers and checks that they return the same measurements, means and downloads. For `one_sided_gene`/`one_sided_dataset`, choose a gene measured in only one cell type; for `nix_gene`/`nix_dataset`, a Nix et al. protein group excluded from means.

Each script writes a JSON record of what was checked. Keep these records with the release. The cleanup probes use `borba_10h:10001`, linked to `Zm00001d039669`, for one-sided abundance and `SEVIR.2G003900` in `nix2026_ribaq_ml` for exclusion. Friso feature `97.0` belongs to this cleanup release. Select probes from the candidate when checking another release. Follow the [panel guide](../evidence/ten-plant-manuscript/README.md) to run the independent scientific API and panel replays against separate native and PHP origins.

## Archive a release

1. Build and test the wheel, both readers and the serving files from one clean commit. Verify the receipts against its exact commit ID and scientific manifest digest. Keep historical receipts under their original identities.
2. Tag the verified commit with the software version. Attach the matching source archive, wheel, checksums and approved verification records to a draft GitHub release. Check redistribution terms for the workbook and study-derived files before making the repository or the release public. Keep scientific deliveries and SQL dumps private.
3. After approval, publish the release and verify the archived snapshot. Record the DOI in the release metadata once issued. Include it in the next update to [CHANGELOG.md](../../CHANGELOG.md) and [CITATION.cff](../../CITATION.cff).

Retain the resolved Python and npm environments with the wheel and both browser receipts. From the clean candidate checkout, record and verify the complete artifact directory with `scripts/record_manuscript_run.py`. The [qualified cleanup example](../evidence/ten-plant-manuscript/qualification-32fd1d5/README.md) includes the exact commands, environment inventories, hashes and original failure record.
