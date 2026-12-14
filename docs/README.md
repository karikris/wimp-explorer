# WIMP v0.1.0 documentation

## Using WIMP

- [User guide](user-guide.md): searching, views, filters, statistics and downloads
- [CSV columns](csv-columns.md): every column of the downloaded file
- [Glossary](glossary.md): abundance units, missing values and terms

## How the data were prepared

- [Methods](methods.md): dataset selection, log₂(BS/M), statistics, data release
- [Datasets](datasets.md): one entry per dataset, with what was used and any changes made
- [Gene identifiers and orthology](identifiers-and-orthology.md): reference annotations, maize assembly versions, gene labels, OrthoFinder analysis and the homolog view
- [Single-cell RNA-seq re-analysis](single-cell-reanalysis.md): the Bezrutczyk et al. (2021) re-analysis

## Developers

- [Setup and build](developer/setup-and-build.md): install, run locally, test, build a release, add a dataset
- [Releases](developer/releases.md): packaging, checking and archiving a data release
- [Reproducing results](developer/reproducing-results.md): offline checks of the examples in the paper
- [Hosting](developer/hosting.md): serving WIMP on a web host

## Supporting files

- [`evidence/code-excerpts/`](evidence/code-excerpts/): the source code for dataset transformations, statistics and gene identification, checked against the current code in CI
- [`evidence/refgen-v5/maize-loci.tsv.gz`](evidence/refgen-v5/maize-loci.tsv.gz): maize B73 RefGen_v4 to v5 gene table
- [`evidence/manuscript-petc/`](evidence/manuscript-petc/) and [`evidence/manuscript-examples/`](evidence/manuscript-examples/): saved API responses for the examples in the paper
