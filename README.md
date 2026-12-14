# WIMP: Where Is My Protein?

WIMP shows how transcripts, ribosome footprints and proteins are distributed between mesophyll (M) and bundle sheath (BS) cells in three NADP-ME C₄ grasses: maize (*Zea mays*), sorghum (*Sorghum bicolor*) and *Setaria viridis*. It combines 14 datasets from 12 studies, expresses every measurement as log₂(BS/M), and links genes across species by orthology.

**Use WIMP at <https://wimp.plantenergy.com.au>.** It is free and needs no registration.

This documentation describes WIMP v0.1.0, the first public software version. The designated manuscript publication candidate is `2026-12-07-all-maize-pub-v1` (manifest SHA-256 `0e29d0e3b8bbfdd16b1977aba27c2be8f525e07efec8bd4452c5fd28d8411969`). The distinct reconstruction `2026-12-09-all-maize-pub-v1-reconstructed` passed fresh native/PHP qualification. Manuscript count/selection corrections and final public archival actions remain; see the [qualification and publication record](docs/evidence/all-maize-publication/README.md). Historical examples and receipts retain their original release identities. [Release notes](CHANGELOG.md#v010-first-public-release)

## What WIMP contains

| Evidence type | Maize | Sorghum | *S. viridis* |
| --- | --- | --- | --- |
| Bulk RNA-seq | Borba et al. (2023), 10 h; Chotewutmontri and Barkan (2021); Denton et al. (2017); Tausta et al. (2014), +9 cm section | Döring et al. (2016); Emms et al. (2016) | John et al. (2014) |
| Ribosome profiling (Ribo-seq) | Chotewutmontri and Barkan (2021) | | |
| Single-cell RNA-seq | Bezrutczyk et al. (2021), re-analysed | | |
| Proteomics | Friso et al. (2010); Majeran et al. (2008) | | Calace et al. (2021); Nix et al. (submitted), 300 and 600 µmol m⁻² s⁻¹ |

Genes are linked across species with an OrthoFinder 3.2 analysis of ten panicoid grasses (479,044 proteins). Positive log₂(BS/M) values indicate BS enrichment and negative values indicate M enrichment.

## Using WIMP

- Search by gene ID, gene symbol, protein name or family term (for example `SEVIR.4G143500`, `PEPC1` or `phosphoenolpyruvate carboxylase`), or upload a list of up to 100 gene IDs.
- Four views show the same selection: **Dot plot** and **Heatmap** (log₂(BS/M)), **Abundances** (M and BS values in each study's own units) and **Homologs** (gene tree and protein alignment).
- The *p*-value beside each gene tests whether the mean of the selected dataset effects differs from zero. These exploratory tests are unadjusted, and some datasets share source material. The value is recalculated whenever the selection changes.
- **Download CSV** exports the values on screen; **Download figure** exports SVG or PNG.

See the [user guide](docs/user-guide.md) for every control.

## Documentation

| Page | Contents |
| --- | --- |
| [User guide](docs/user-guide.md) | Searching, views, filters, downloads and how to read the plots |
| [Methods](docs/methods.md) | Dataset selection, log₂(BS/M), statistics, gene identifiers, orthology, data release |
| [Datasets](docs/datasets.md) | One entry per dataset: what was used, units, how log₂(BS/M) was derived, changes made by WIMP |
| [Gene identifiers and orthology](docs/identifiers-and-orthology.md) | Reference annotations, maize assembly versions, gene labels, OrthoFinder analysis, homolog view |
| [Single-cell RNA-seq re-analysis](docs/single-cell-reanalysis.md) | Re-analysis of the Bezrutczyk et al. (2021) maize leaf data |
| [CSV columns](docs/csv-columns.md) | Every column of the downloaded CSV |
| [Glossary](docs/glossary.md) | Abundance units, missing-value states and terms |
| [Developer documentation](docs/developer/) | Running WIMP locally, building a data release, hosting |
| [Changelog](CHANGELOG.md) | Data and software releases |

## How to cite

If you use WIMP, please cite the paper and the data release you used:

> Nix SJ, Kari K, Woodford R, Ermakova M. Where Is My Protein?: a web tool for exploring distribution of transcripts and proteins between mesophyll and bundle sheath cells in NADP-ME C₄ grasses. Submitted 8 December 2026.

Record the scientific release ID and software commit used for your results. Publication and archive identifiers will be added when available.

SJN and KK contributed equally. Please also cite the original studies for any datasets you report; full references are in [Datasets](docs/datasets.md). Machine-readable citation metadata are in [CITATION.cff](CITATION.cff).

## Running WIMP locally

The repository contains the data-preparation pipeline (Python), the web application (Astro and PHP) and the test suites. A synthetic test dataset lets you run the explorer without the study files. See [Setup and build](docs/developer/setup-and-build.md).

## Licence

The software is released under the [MIT licence](LICENSE). The software licence covers the code. The study measurements in the examples and qualification records remain subject to the terms of the original datasets. The full scientific and database archives are held separately. The reanalysis workbook and its archived R workflow are included under [docs/bezrutczyk-reanalysis/](docs/bezrutczyk-reanalysis/README.md), with redistribution terms recorded as awaiting author review in the [rights worksheet](docs/publication-planning/DATASET_RIGHTS_WORKSHEET.csv). See [Datasets](docs/datasets.md#source-files).

## Contact

Plant Energy and Biotechnology Lab (Ermakova Lab), School of Biological Sciences, Monash University. Corresponding author: Maria Ermakova (<maria.ermakova@monash.edu>). Please report problems through GitHub Issues. See [Contributing](CONTRIBUTING.md) for development and tests and [Security](SECURITY.md) for confidential reports.

## Acknowledgements

Supported by the Australian Research Council (DP260100980) and the Grains Research and Development Corporation (UMO2501-001RSX).
