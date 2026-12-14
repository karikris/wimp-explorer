# Reproducing results

The historical commit IDs in the qualification records identify the original runs. The first public Git snapshot starts a new history. To verify an earlier run, request its source archive and matching receipts from the [release custodian](../../README.md#contact) and check their recorded digests. Use the public checkout for the examples below.

The repository includes saved API responses for the examples in the WIMP paper, so the calculations can be checked offline without the study files. Install the project with the `paper` extra ([Setup and build](setup-and-build.md#install)) and write each output to a new file.

## The PetC example (statistics)

`docs/evidence/manuscript-petc/` holds the public API response for the *S. viridis* Rieske protein gene *PetC* (`SEVIR.1G016600`) with all 14 datasets, the three expression species and direct orthologs selected, together with the request and its SHA-256 checksum.

```sh
python scripts/reproduce_methods_example.py --snapshot docs/evidence/manuscript-petc --output petc-replay.json
```

The script recalculates both tests from the saved measurements and records each contributing measurement, dataset mean and study-group mean:

| Test | Contributions | Mean log₂(BS/M) | *p* (two-sided one-sample *t*-test) |
| --- | ---: | ---: | ---: |
| Datasets | 13 datasets (19 measurements) | −0.439 | 0.1650 |
| Datasets grouped by study | 11 study groups | −0.433 | 0.1663 |

## Abundance, contributor and ortholog examples

`docs/evidence/manuscript-examples/` holds saved responses for:

- the *S. viridis* PEPC (`SEVIR.4G143500`) and RBCS (`SEVIR.3G276100`) cell-type means and edgeR coefficients from John et al. (2014);
- the two Majeran et al. (2008) rows linked to maize plastid *ndhH* (`ZemaCp092`), and which one contributes to the dataset mean;
- the 1:1 ortholog between `SEVIR.1G000100` and `Sobic.003G328100` in orthogroup OG0017354.

```sh
python scripts/verify_manuscript_examples.py --snapshot docs/evidence/manuscript-examples --output examples-replay.json
```

These check the displayed values. Re-estimating the study coefficients themselves needs the original counts and models.

## The OrthoFinder run

```sh
(cd orthofinder && sha256sum -c orthofinder-files.sha256)
python scripts/verify_ten_plant_provenance.py --repo . --output ten-plant.json
```

These verify the tracked run records (479,044 sequence IDs and the ten input proteome checksums). Re-running the inference needs the ten protein FASTA files, which are listed with their sources and checksums in `orthofinder/`.

## Against a full release

The designated manuscript candidate is `2026-12-07-all-maize-pub-v1`, manifest SHA-256 `0e29d0e3b8bbfdd16b1977aba27c2be8f525e07efec8bd4452c5fd28d8411969`. Its exact delivery was not recovered; use the distinct [all-maize reconstruction and fresh qualification](../evidence/all-maize-publication/README.md), retaining its new identity and digest. The historical cleanup release is `2026-12-07-ten-plant-cleanup`, manifest SHA-256 `608e7fde32b48e26bb7fe2c7337be7f0c219ae8ab0a42c3a7cb640349b1810a3`. Obtain its scientific archive, annotation index, label and alias packs, and matching homology packs from the release custodian. Verify the manifest and its file inventory before serving it. [Delivery inventory](../evidence/ten-plant-manuscript/delivery-inputs.json) · [Panel replay and input checks](../evidence/ten-plant-manuscript/README.md)

With a complete data release installed, the same checks run against the release instead of the saved responses:

```sh
python scripts/reproduce_methods_example.py --release "$release" --output petc-from-release.json
python scripts/verify_ten_plant_provenance.py --repo . --release "$release" --output ten-plant-release.json
```
