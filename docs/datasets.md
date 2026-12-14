# Datasets

WIMP contains 14 datasets from 12 studies: seven bulk RNA-seq, one Ribo-seq, one single-cell RNA-seq and five proteomics datasets. Each entry below gives the same fields in the same order. How log₂(BS/M) is derived in general is described in [Methods](methods.md#log₂bsm).

## Overview

| Dataset | Species | Evidence type | Unit shown | log₂(BS/M) from | Study significance shown |
| --- | --- | --- | --- | --- | --- |
| [Borba et al. (2023), 10 h](#borba-et-al-2023) | Maize | Bulk RNA-seq | TPM | DESeq2 coefficient; otherwise ratio of means | DESeq2 adjusted *p* < 0.01 |
| [Chotewutmontri and Barkan (2021), RNA](#chotewutmontri-and-barkan-2021-rna-seq-and-ribo-seq) | Maize | Bulk RNA-seq | RPKM | DESeq2 coefficient; otherwise ratio of means | FDR < 0.05 |
| [Chotewutmontri and Barkan (2021), Ribo](#chotewutmontri-and-barkan-2021-rna-seq-and-ribo-seq) | Maize | Ribo-seq | Footprint RPKM | DESeq2 coefficient; otherwise ratio of means | FDR < 0.05 |
| [Denton et al. (2017)](#denton-et-al-2017) | Maize | Bulk RNA-seq | TPM | Ratio of means across five leaf slices | FDR < 0.05 in ≥ 3 of 5 slices |
| [Tausta et al. (2014), +9 cm](#tausta-et-al-2014) | Maize | Bulk RNA-seq | TPM | edgeR coefficient | FDR < 0.05 |
| [Bezrutczyk et al. (2021)](#bezrutczyk-et-al-2021) | Maize | Single-cell RNA-seq | SCT-corrected UMI per cell | Re-analysis fold change | Not shown |
| [Friso et al. (2010)](#friso-et-al-2010) | Maize | Proteomics (chloroplasts) | nSAF × 1,000 | Published ratio | None reported |
| [Majeran et al. (2008)](#majeran-et-al-2008) | Maize | Proteomics (chloroplast membranes) | Spectral counts | Published ratio | None reported |
| [Döring et al. (2016)](#döring-et-al-2016) | Sorghum | Bulk RNA-seq | RPKM | Published coefficient | *q* < 0.01 |
| [Emms et al. (2016)](#emms-et-al-2016) | Sorghum | Bulk RNA-seq | TPM | Ratio of means | None reported |
| [John et al. (2014)](#john-et-al-2014) | *S. viridis* | Bulk RNA-seq | CPM | edgeR coefficient | FDR < 0.05 |
| [Calace et al. (2021)](#calace-et-al-2021) | *S. viridis* | Proteomics | Normalised abundance | Perseus log₂ difference; otherwise ratio of means | *p* < 0.05 and \|log₂(BS/M)\| ≥ 1 |
| [Nix et al. (submitted), 300 µmol m⁻² s⁻¹](#nix-et-al-submitted) | *S. viridis* | Proteomics | riBAQ (ppm) | Moderated *t*-test coefficient | Storey *q* ≤ 0.05 |
| [Nix et al. (submitted), 600 µmol m⁻² s⁻¹](#nix-et-al-submitted) | *S. viridis* | Proteomics | riBAQ (ppm) | Moderated *t*-test coefficient | Storey *q* ≤ 0.05 |

## Maize

### Borba et al. (2023)

Borba AR, Reyna-Llorens I, Dickinson PJ, Steed G, Gouveia P, Górska AM, Gomes C, Kromdijk J, Webb AAR, Saibo NJM, et al. 2023. Compartmentation of photosynthesis gene expression in C₄ maize depends on time of day. *Plant Physiology* 193: 2306–2320. <https://doi.org/10.1093/plphys/kiad447>

- **What WIMP uses:** the 10 h (after dawn) timepoint only. Supplementary Table 2 (TPM, 39,295 genes) and Supplementary Table 3 (DESeq2 results).
- **Abundance:** TPM, mean of three preparations per cell type.
- **log₂(BS/M):** for genes in Supplementary Table 3 (DESeq2 adjusted *p* < 0.01), the DESeq2 coefficient multiplied by −1, because the study reports positive values as M-enriched. For other genes, log₂ of the ratio of mean TPM.
- **Significance shown:** DESeq2 adjusted *p* < 0.01. The study lists significant genes only, so other genes have no reported test.
- **Note:** samples were taken at one time of day; the study shows that M/BS partitioning of some genes changes over the day.

### Chotewutmontri and Barkan (2021): RNA-seq and Ribo-seq

Chotewutmontri P, Barkan A. 2021. Ribosome profiling elucidates differential gene expression in bundle sheath and mesophyll cells in maize. *Plant Physiology* 187: 59–72. <https://doi.org/10.1093/plphys/kiab272>

- **What WIMP uses:** two datasets from the same preparations. RNA-seq and ribosome footprint RPKM from Table S12 (39,324 genes each); DESeq2 results for RNA (Table S13) and footprints (Table S5).
- **Abundance:** RPKM (RNA) or footprint RPKM (Ribo-seq), mean of three preparations per cell type.
- **log₂(BS/M):** the DESeq2 coefficient where the study tested the gene (mean of at least 100 reads in either cell type, with an FDR reported); otherwise log₂ of the ratio of mean RPKM.
- **Significance shown:** DESeq2 FDR < 0.05.
- **Excluded from means:** coefficients the study fitted for genes detected in only one cell type. These are shown on the plot.
- **Grouping:** the two datasets count as one study in the study-grouped test.

For maize *pep1*, the fitted RNA effect is −2.76, the footprint effect −5.07 and the XTAIL estimate of translation efficiency −2.46.
- **Translation efficiency:** the study's XTAIL estimates (Table S1; 9,476 genes; FDR < 0.001 and |log₂| > 1.585) are provided in the API download. They are not part of the dot plot or the statistics.

### Denton et al. (2017)

Denton AK, Maß J, Külahoglu C, Lercher MJ, Bräutigam A, Weber APM. 2017. Freeze-quenched maize mesophyll and bundle sheath separation uncovers bias in previous tissue-specific RNA-Seq data. *Journal of Experimental Botany* 68: 147–160. <https://doi.org/10.1093/jxb/erw463>

- **What WIMP uses:** the leaf-gradient data (39,475 genes), five leaf slices with three libraries per cell type in each slice.
- **Abundance:** TPM, mean of the five slice means. The SE is the standard deviation of the five slice means divided by √5, so it describes variation along the developmental gradient rather than between biological replicates.
- **log₂(BS/M):** log₂ of the ratio of mean TPM across the five slices.
- **Significance shown:** the number of slices with edgeR FDR < 0.05; a gene is called significant when at least three of five slices meet the threshold.

### Tausta et al. (2014)

Tausta SL, Li P, Si Y, Gandotra N, Liu P, Sun Q, Brutnell TP, Nelson T. 2014. Developmental dynamics of Kranz cell transcriptional specificity in maize leaf reveals early onset of C₄-related processes. *Journal of Experimental Botany* 65: 3543–3555. <https://doi.org/10.1093/jxb/eru152>

- **What WIMP uses:** the +9 cm section (leaf tip, 9 cm above the sink–source transition), as compiled in the Denton et al. (2017) workbook (39,475 genes). These samples were first reported by Li et al. (2010); WIMP includes them once, as Tausta et al., so the same material is not counted twice.
- **Abundance:** TPM.
- **log₂(BS/M):** edgeR coefficient. Undefined when both means are zero. For 23 genes the workbook gives no TPM in either cell type but reports a coefficient of 0 (FDR 1); release `2026-12-07-ten-plant-cleanup` shows the reported 0 and includes it in means. Fresh builds using `publication-2026-12-07` retain these rows with unavailable effects and exclude them from means.
- **Significance shown:** edgeR FDR < 0.05.

Li P, Ponnala L, Gandotra N, Wang L, Si Y, Tausta SL, Kebrom TH, Provart N, Patel R, Myers CR, Reidel EJ, Turgeon R, Liu P, Sun Q, Nelson T, Brutnell TP. 2010. The developmental dynamics of the maize leaf transcriptome. *Nature Genetics* 42: 1060–1067. <https://doi.org/10.1038/ng.703>

### Bezrutczyk et al. (2021)

Bezrutczyk M, Zöllner NR, Kruse CPS, Hartwig T, Lautwein T, Köhrer K, Frommer WB, Kim JY. 2021. Evidence for phloem loading via the abaxial bundle sheath cells in maize leaves. *The Plant Cell* 33: 531–547. <https://doi.org/10.1093/plcell/koaa055>

- **What WIMP uses:** a WIMP re-analysis of data set A (GEO GSM4774629), the library the original study used for its M/BS comparison, covering all 46,430 genes in the B73 RefGen_v4 annotation. Full method in [Single-cell RNA-seq re-analysis](single-cell-reanalysis.md).
- **Abundance:** mean SCTransform-corrected UMI count per cell in the BS (54 cells) and M (3,988 cells) populations. The hover card also gives the percentage of cells of each type in which the gene was detected.
- **log₂(BS/M):** Seurat fold change converted to base 2, for the 20,848 genes detected in at least five cells. Genes detected in one to four cells have a detection status only.
- **Significance shown:** none. All cells come from one library, so cell-level tests describe variation among cells from one sample, not between plants. They are not reported as significance.
- **On the plot:** single-cell points are hollow.

### Friso et al. (2010)

Friso G, Majeran W, Huang M, Sun Q, van Wijk KJ. 2010. Reconstruction of metabolic pathways, protein expression, and homeostasis machineries across maize bundle sheath and mesophyll chloroplasts: large-scale quantitative proteomics using the first maize genome assembly. *Plant Physiology* 152: 1219–1250. <https://doi.org/10.1104/pp.109.152694>

- **What WIMP uses:** Table S3 (923 chloroplast proteins or protein groups).
- **Abundance:** normalised spectral abundance factor (nSAF) × 1,000.
- **log₂(BS/M):** the authors' value.
- **Significance shown:** none; the study reports no per-protein test.
- **Protein groups:** where peptides could not distinguish related genes, the study reports one value for the group. The group is linked to every gene it contains and counted once. For example, Group 182 contains both maize Rieske protein genes (*ris1*, Zm00001d016134; *ris2*, Zm00001d053432). Stored feature 182 (182.0 in earlier snapshots) identifies the same group. Its abundance is 4.06 in M and 4.26 in BS (nSAF × 1,000). The RNA coefficients are separate values for ris1 (−2.57) and ris2 (−2.52).

### Majeran et al. (2008)

Majeran W, Zybailov B, Ytterberg AJ, Dunsmore J, Sun Q, van Wijk KJ. 2008. Consequences of C₄ differentiation for chloroplast membrane proteomes in maize mesophyll and bundle sheath cells. *Molecular & Cellular Proteomics* 7: 1609–1638. <https://doi.org/10.1074/mcp.M800016-MCP200>

- **What WIMP uses:** Supplemental Table S7 (590 chloroplast membrane proteins). Most are identified by 2008-era sequence accessions; 34 of 590 could be linked to a current maize gene.
- **Abundance:** spectral counts.
- **log₂(BS/M):** log₂ of the reported BS/M ratio. Proteins detected in only one cell type keep their spectral counts but have no ratio.
- **Significance shown:** none; the study reports no per-protein test.
- **Plastid NdhH:** two rows in Table S7 are linked to plastid *ndhH* (ZemaCp092). NP_043093 is NdhH: all 25 of its peptides in Supplemental Tables 2, 5 and 6 match maize NdhH (UniProt P25709). TC294644, a sequence contig that the authors annotated as a misassembly, has peptides from three plastid NDH subunits: of its 46 distinct peptides, 19 match NdhH, 12 NdhA (P25706) and 14 NdhI (P46722), and one matches none of them. Its spectral counts therefore combine three proteins, so the dataset mean for *ndhH* uses NP_043093 only. Both rows are shown on the plot.

## Sorghum

### Döring et al. (2016)

Döring F, Streubel M, Bräutigam A, Gowik U. 2016. Most photorespiratory genes are preferentially expressed in the bundle sheath cells of the C₄ grass *Sorghum bicolor*. *Journal of Experimental Botany* 67: 3053–3064. <https://doi.org/10.1093/jxb/erw041>

- **What WIMP uses:** Supplementary Table 1 (34,211 genes).
- **Abundance:** RPKM, one preparation per cell type, so no SE is available.
- **log₂(BS/M):** the reported M/BS coefficient multiplied by −1 and rounded to two decimal places, where both abundances are positive.
- **Significance shown:** *q* < 0.01, as reported by the study.

### Emms et al. (2016)

Emms DM, Covshoff S, Hibberd JM, Kelly S. 2016. Independent and parallel evolution of new genes by gene duplication in two origins of C₄ photosynthesis provides new insight into the mechanism of phloem loading in C₄ species. *Molecular Biology and Evolution* 33: 1796–1806. <https://doi.org/10.1093/molbev/msw057>

- **What WIMP uses:** the Expression Atlas processed data for this study (experiment E-MTAB-4021; 22,541 genes). <https://www.ebi.ac.uk/gxa/experiments/E-MTAB-4021>
- **Abundance:** TPM as published by Expression Atlas, rounded, each the mean of three samples. Replicate values are not available, so no SE is shown.
- **Missing values:** Expression Atlas reports baseline expression above a minimum of 0.5 TPM. Blank values in the downloaded matrix are read as 0, so a gene blank in one cell type is treated as detected in only the other.
- **log₂(BS/M):** log₂ of the ratio of mean TPM, where both are positive.
- **Significance shown:** none.

## *Setaria viridis*

### John et al. (2014)

John CR, Smith-Unna RD, Woodfield H, Covshoff S, Hibberd JM. 2014. Evolutionary convergence of cell-specific gene expression in independent lineages of C₄ grasses. *Plant Physiology* 165: 62–75. <https://doi.org/10.1104/pp.114.238667>

- **What WIMP uses:** the genome-wide re-analysis with *S. viridis* gene IDs in the Denton et al. (2017) workbook (35,214 genes; six libraries, three per cell type). Please cite both John et al. (2014) and Denton et al. (2017).
- **Abundance:** counts per million (CPM), mean of three libraries per cell type.
- **log₂(BS/M):** edgeR coefficient.
- **Significance shown:** edgeR FDR < 0.05.
- **Changes made by WIMP:** one row with no gene identifier or read counts was removed.

### Calace et al. (2021)

Calace P, Tonetti T, Margarit E, Figueroa CM, Lobertti C, Andreo CS, Gerrard Wheeler MC, Saigo M. 2021. The C₄ cycle and beyond: diverse metabolic adaptations accompany dual-cell photosynthetic functions in *Setaria*. *Journal of Experimental Botany* 72: 7876–7890. <https://doi.org/10.1093/jxb/erab381>

- **What WIMP uses:** the Perseus output (1,376 proteins); replicates PC01–PC04 (BS) and PC05–PC08 (M).
- **Abundance:** normalised precursor-ion intensity, mean of the available replicates. The SE is the sample standard deviation divided by √4 (the planned number of replicates) when at least two values are available; a single value gives a mean without SE.
- **log₂(BS/M):** for the 1,250 proteins tested in Perseus, the reported BS − M log₂ difference; for the others, log₂ of the ratio of means where both are positive.
- **Significance shown:** *p* < 0.05 and |log₂(BS/M)| ≥ 1, the study's criteria. *P*-values are recovered from the reported −log₁₀ *p*.
- **Changes made by WIMP:** five *q*-values in the Perseus output (2, 8, 76, 105 and 952) fall outside 0–1. WIMP shows them divided by 1,000, assuming a misplaced decimal; the original values, *p*-values and effect sizes are unchanged. None of the five proteins meets the study's significance criteria.

### Nix et al. (submitted)

Nix SJ, Ermakova M, Furbank RT. submitted. S-Trap-based proteomics provides new insights into cell-partitioning of metabolism in NADP-ME C₄ plant *Setaria viridis* under different light conditions. Plant Biotechnology Journal. Publication details will be added when available.

- **What WIMP uses:** S-Trap proteomics of *S. viridis* (accession ME034V-1) grown at 300 and 600 µmol photons m⁻² s⁻¹, as two datasets. Each has 3,284 protein groups from three plants with paired M and BS preparations. Abundances from Supplementary Table S2; differential abundance from Table S6.
- **Abundance:** riBAQ in parts per million. The SE is the standard deviation across quantified plants divided by √*n* when at least two plants contribute.
- **log₂(BS/M):** the coefficient from a paired, moderated *t*-test after trimmed mean of M-values (TMM) normalisation, multiplied by −1 because the study reports M/BS.
- **Significance shown:** Storey *q* ≤ 0.05.
- **Excluded from plots and means:** the 18 protein groups that Supplementary Table S17 flags as class T1 (quantification depends on a peptide with an inconsistent chromatographic peak), namely A0A4U6SS41; A0A4U6SVL0;A0A4U6SSP8; A0A4U6T4W3; A0A4U6T5Y5;A0A4U6T7I9; A0A4U6T820;A0A4U6T5F5;A0A4U6T3Z0;A0A4U6T6D9;A0A4U6T6K1;A0A4U6T3X8; A0A4U6TB99;A0A4U6T1G5; A0A4U6UV64; A0A4U6UVT3; A0A4U6V1A8; A0A4U6VDV6;A0A4U6UNQ2; A0A4U6VFQ7; A0A4U6VIS0; A0A4U6VX75;A0A4U6VX65;A0A4U6W251; A0A4U6W088; A0A4U6WH44; A0A4U6WI74; A0A4V6DCH4; and A0A4V6Y8H4. Their abundances remain in the data. Descriptive ratios for protein groups the study did not test are shown but excluded from means. WIMP excludes untested descriptive effects from cross-dataset summaries.
- **Grouping:** the two irradiances count as one study in the study-grouped test. Testing whether irradiance changes M/BS partitioning would need an irradiance × cell type interaction, which WIMP does not calculate.

## Source files

This repository does not include source files or supplementary data from any of the publications above. Each entry names the file WIMP uses and links to the article; download the files from there to rebuild WIMP. The deposited reanalysis workbook is under [docs/bezrutczyk-reanalysis/](bezrutczyk-reanalysis/README.md) (see [Single-cell RNA-seq re-analysis](single-cell-reanalysis.md)), which WIMP produced from the count matrix deposited in NCBI GEO.

Please cite the original study for any dataset you use.

## Adding a dataset

A new dataset needs quantitative M and BS values (or a fitted contrast) per gene or protein, identifiers that can be linked to the reference annotations, and a stated unit. See [Setup and build](developer/setup-and-build.md#adding-a-dataset).
