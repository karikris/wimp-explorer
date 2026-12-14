# Methods

This page follows the Materials and Methods of the WIMP paper and adds the detail needed to reproduce each value. Dataset-specific choices are in [Datasets](datasets.md); gene identifiers and orthology are in [Gene identifiers and orthology](identifiers-and-orthology.md).

## Dataset selection

WIMP includes datasets that compare M- and BS-enriched fractions of the NADP-ME grasses maize, sorghum or *S. viridis*, and that report expression values per gene or per protein that can be linked to a current genome annotation. Datasets from NADP-ME dicots are not included because their evolutionary distance makes orthology difficult to infer.

Where a study reports several experimental conditions, WIMP uses the condition that best supports comparison across studies: the +9 cm (leaf tip) section of Tausta et al. (2014), as the most representative of a mature leaf, and the 10 h timepoint of Borba et al. (2023). The two growth irradiances of Nix et al. (submitted; 300 and 600 µmol m⁻² s⁻¹), and the RNA-seq and Ribo-seq data of Chotewutmontri and Barkan (2021), are separate datasets. This gives 14 datasets from 12 studies:

| Species | Bulk RNA-seq | Ribo-seq | Single-cell RNA-seq | Proteomics |
| --- | --- | --- | --- | --- |
| Maize | Borba et al. (2023); Chotewutmontri and Barkan (2021); Denton et al. (2017); Tausta et al. (2014) | Chotewutmontri and Barkan (2021) | Bezrutczyk et al. (2021) | Friso et al. (2010); Majeran et al. (2008) |
| Sorghum | Döring et al. (2016); Emms et al. (2016) | | | |
| *S. viridis* | John et al. (2014) | | | Calace et al. (2021); Nix et al. (submitted), two irradiances |

Bezrutczyk et al. (2021) published only genes that differed between M and BS clusters, so WIMP uses a re-analysis of their count matrix covering all detected genes. See [Single-cell RNA-seq re-analysis](single-cell-reanalysis.md).

## log₂(BS/M)

Studies report M and BS abundances in different units, so WIMP compares them through the log₂(BS/M) ratio for each gene in each dataset. Positive values indicate BS enrichment and negative values M enrichment. For each measurement, WIMP uses the first applicable of:

1. **The study's fitted coefficient** (for example DESeq2, edgeR or a moderated *t*-test), where the study reports one for that gene. Coefficients reported as M/BS are multiplied by −1.
2. **The study's published ratio** (Friso et al., 2010; Majeran et al., 2008; Calace et al., 2021), converted to log₂(BS/M).
3. **log₂ of the ratio of the mean BS and mean M abundances**, where both means are positive. These values are rounded to two decimal places.

A fitted coefficient can differ from the ratio of the displayed means because the model accounts for the experimental design. Where a gene is detected in only one cell type, its abundance is shown. A ratio of means requires positive abundances in both cell types. A finite fitted coefficient can still be displayed, as in the Chotewutmontri and Barkan datasets, with those coefficients excluded from means and tests. Which rule applies to each dataset is stated in [Datasets](datasets.md).

### Measurements and genes

Each measurement keeps its original identifier (transcript, protein accession or protein group) and its link to one or more genes. A protein group assigned to several genes (for example Friso et al. Group 182, which contains both maize Rieske protein genes *ris1* and *ris2*) is one measurement: it appears once in a query and contributes once to that dataset's mean. Separate measurements of different genes that share a name are kept apart.

## Cell-type abundance and uncertainty

The **Abundances** view shows each dataset's M and BS values in the study's own unit (see the [Glossary](glossary.md#abundance-units)). Where replicate values are available, WIMP shows the mean and its standard error (SE); otherwise it shows the uncertainty supplied by the study, if any. Values in different units (for example transcript TPM and protein riBAQ) describe different molecular pools and are not compared directly.

## Statistical analysis

A log₂(BS/M) ratio near zero can arise from high or low abundance in both cell types. To assess absolute expression, check the M and BS values, units and detection thresholds within the assay.

For each queried gene, WIMP tests whether the mean of the selected dataset effects differs from zero.

1. **Within each dataset**, all log₂(BS/M) values for the queried gene and its orthologs are averaged, so each dataset contributes one value however many gene copies it measured.
2. **Across datasets**, the dataset means are averaged. This mean is the black diamond on the dot plot. Its SE is the sample standard deviation of the dataset means divided by √*n*, where *n* is the number of datasets.
3. The dataset means are compared with zero by a two-sided, one-sample Student's *t*-test with *n* − 1 degrees of freedom. These exploratory tests are unadjusted across genes, evidence types and selections. A small *p*-value alone cannot establish biological reproducibility.

The test is run on all selected data, separately for each evidence type (bulk RNA-seq, Ribo-seq, proteomics and single-cell RNA-seq), and with datasets from the same study first averaged into a single value. Two pairs of datasets are grouped by study: the Chotewutmontri and Barkan (2021) RNA-seq and Ribo-seq data, which come from the same preparations, and the two Nix et al. irradiances, which were sampled from paired cell types within the same experiment.

Grouping by study shows how these shared measurements affect the result. Other dependencies may remain. These tests are separate from the original studies’ adjusted *q*-values.

All tests are calculated in the browser from the selected datasets, species and genes, and update when the selection changes. Genes added with **Show all homologs** or **Show similar genes** are tested separately and labelled as such; they do not change the black diamond or the *p*-value beside it.

Some values are shown but excluded from means and tests, as listed in [Datasets](datasets.md): effects that the study fitted for genes detected in only one cell type, untested descriptive effects in Nix et al., and Nix et al. protein groups flagged for unreliable quantification.

## Gene identifiers and genome versions

Each species has one reference annotation, from Ensembl Plants: maize B73 RefGen_v4 (release 47), sorghum BTx623 Sorghum_bicolor_NCBIv3 (gene set v3.1.1; release 63) and *S. viridis* A10.1 Setaria_viridis_v2.0 (release 63). Identifiers in each dataset were standardised to these annotations; older maize gene models (B73 RefGen_v3) were mapped to RefGen_v4, and maize RefGen_v5 identifiers can also be searched. Plastid- and mitochondrion-encoded genes keep their own organellar identifiers and are not linked between species. Details, including the order of sources used for gene names, are in [Gene identifiers and orthology](identifiers-and-orthology.md).

## Orthology inference

Genes were linked across species with OrthoFinder 3.2 (Emms and Kelly, 2019; Emms et al., 2026) run on the predicted proteomes of ten panicoid grasses, with gene trees inferred from multiple sequence alignments. Nuclear genes only were included. The orthogroups, and the ortholog and paralog relationships OrthoFinder infers from gene duplications in each gene tree, are used to link maize, sorghum and *S. viridis* genes. Inputs, settings and the homolog view are described in [Gene identifiers and orthology](identifiers-and-orthology.md#orthofinder-analysis).

## Data compilation and release

The source datasets, with log₂(BS/M) values, standardised gene identifiers and orthogroups, are compiled into typed Apache Parquet tables. Each data release has an identifier based on its date and content, and is not modified after publication. A release manifest records the software used for data preparation, each input file with its SHA-256 checksum, the public datasets and the display defaults.

The current release and the software that built it are reported at <https://wimp.plantenergy.com.au/api/v2/release>. The designated manuscript candidate is `2026-12-07-all-maize-pub-v1`; its distinct [reconstruction and qualification](evidence/all-maize-publication/README.md) preserve the adopted publication policy. The historical comparison baseline `2026-12-07-ten-plant-cleanup` is listed with the preparation versions reported in the manuscript. The original execution environment has yet to be authenticated. Its manifest SHA-256 is `608e7fde32b48e26bb7fe2c7337be7f0c219ae8ab0a42c3a7cb640349b1810a3`. The [qualification receipts](evidence/ten-plant-manuscript/qualification-32fd1d5/README.md) record the separately resolved reader environment.


| Software | Version |
| --- | --- |
| WIMP | 0.1.0 |
| pandas | 2.3.3 |
| PyArrow | 26.0.0 |
| DuckDB | 2.0.0 |
| openpyxl | 3.1.5 |

## Web application

The Parquet tables are loaded into a MySQL or MariaDB database served by PHP. The user interface is static HTML, CSS and JavaScript generated with Astro. Expression data are stored as gzip-compressed JSON blocks, located through indexes that point to each measurement; separate tables hold dataset metadata, genes, aliases and orthogroups. When a query is submitted, WIMP retrieves the stored measurements for the queried genes and their orthologs, and the browser draws the plots and calculates the statistics. Alignments are displayed with JBrowseMSA (react-msaview 11.3.0 in the qualified reader environment; Diesh et al., 2023).

## Code and data availability

WIMP is freely available at <https://wimp.plantenergy.com.au> without registration. This repository contains the source code for the data-preparation pipeline, dataset adapters and website, release records, the [archived diagnostic R workflow and exact workbook used for single-cell import](bezrutczyk-reanalysis/README.md), and documentation of dataset-specific processing. The remaining study inputs and their sources are described in [Datasets](datasets.md). The manuscript was submitted on 8 December 2026. Publication and archive identifiers will be added when available.
