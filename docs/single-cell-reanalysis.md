# Single-cell RNA-seq re-analysis (Bezrutczyk et al., 2021)

Bezrutczyk et al. (2021) published only genes that differed between M and BS clusters. WIMP imports the re-analysis workbook covering all detected genes. The following sections describe the procedure reported in the workbook. The exact code and environment that produced it have yet to be authenticated.

## Data

Bezrutczyk et al. (2021) deposited two 10x Genomics 3′ single-cell RNA-seq libraries of maize leaf protoplasts (GEO series [GSE157757](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157757), part of GSE157759). Their M/BS comparison used data set A (sample GSM4774629), which the workbook identifies as its source. Its Cell Ranger filtered matrix contains 7,340 cell barcodes and 46,430 genes from the B73 RefGen_v4 annotation. Data set B (GSM4774630, 6,104 barcodes) was used in the original study only for a supplementary figure and is not included in WIMP.

## Cell filtering, normalisation and clustering

Software: R 3.6.3, Seurat 3.1.5 (Stuart et al., 2019) and sctransform 0.2.1 (Hafemeister and Satija, 2019).

1. Cells were retained if they expressed more than 1,800 and fewer than 7,000 genes, and if plastid and mitochondrial reads made up less than 4% and 0.75% of total counts. This retained 4,042 cells (the publication reports 3,763; see [Validation](#validation)).
2. Counts were normalised with SCTransform, without regressing additional covariates.
3. Cells were clustered by Louvain clustering on principal components 1–50 at a resolution of 0.2.
4. The BS cluster (54 cells) was identified by expression of *RBCS*, *ME1*, *PCK1* and *FBPA*. The remaining 3,988 cells were classed as M.

## BS/M values

BS and M cells were compared with Seurat `FindMarkers` on the SCT assay (bimodal likelihood-ratio test), with the minimum fold-change and minimum detection-fraction thresholds set to zero and both directions retained.

Seurat reports natural-log fold changes. These were divided by ln(2) to give

```latex
\log_2\frac{\bar{X}_{BS} + 1}{\bar{X}_{M} + 1}
```

where X̄ is the mean SCT-corrected UMI count per cell in each population. The pseudocount of 1 is part of Seurat's estimator; it shrinks contrasts for genes with low counts.

| Detection in the 4,042 retained cells | Genes | Shown in WIMP |
| --- | ---: | --- |
| At least five cells | 20,848 | BS and M means and log₂(BS/M) |
| One to four cells | 3,732 | Detection status only |
| Not detected | 21,850 | Not detected in this library |
| Total | 46,430 | |

The archived diagnostic analysis adjusted cell-level *p*-values by Benjamini–Hochberg across genes with a computable *p*-value (1,583 sparsely detected genes have a fold change but no defined *p*-value). Because all cells come from one library, these tests describe variation among cells within one sample, not between plants. WIMP keeps them in the source table but does not report them as significance.

The 54 BS cells describe the recovered protoplast population; their proportion of all retained cells does not estimate the proportion of BS cells in an intact leaf.

## Validation

Across 1,618 markers, the workbook gives a Pearson correlation of 0.9998 (0.9997664350002508 before rounding) with the published combined-cluster effects. All 1,402 BS and 216 M directions agree, and the re-analysed effects match the main worksheet exactly. The retained cell sets differ (4,042 versus 3,763 cells), so individual fold changes and *p*-values can differ. These checks verify the workbook and its import. Reproducing the workbook from raw counts remains an open question.

## Files

- Re-analysis output: [`Bezrutczyk_2021_re-analysis.xlsx`](bezrutczyk-reanalysis/Bezrutczyk_2021_re-analysis.xlsx), sheet `Data_BS_vs_M`, column `log2_BS_over_M` (SHA-256 `3e104f9ad60c9f2c2591785097b13e8cb44cf17396c50a0a2704e7abb5788a1d`). WIMP checks this checksum before importing the file.
- Re-analysis files: [the workbook and frozen R scripts](bezrutczyk-reanalysis/README.md), with their checksums and provenance. The scripts are the archived November 14 diagnostic workflow. Their exact relationship to the final workbook has yet to be established.

## References

Bezrutczyk M, Zöllner NR, Kruse CPS, Hartwig T, Lautwein T, Köhrer K, Frommer WB, Kim JY. 2021. Evidence for phloem loading via the abaxial bundle sheath cells in maize leaves. *The Plant Cell* 33: 531–547. <https://doi.org/10.1093/plcell/koaa055>

Hafemeister C, Satija R. 2019. Normalization and variance stabilization of single-cell RNA-seq data using regularized negative binomial regression. *Genome Biology* 20: 296. <https://doi.org/10.1186/s13059-019-1874-1>

Stuart T, Butler A, Hoffman P, Hafemeister C, Papalexi E, Mauck WM, Hao Y, Stoeckius M, Smibert P, Satija R. 2019. Comprehensive integration of single-cell data. *Cell* 177: 1888–1902. <https://doi.org/10.1016/j.cell.2019.05.031>
