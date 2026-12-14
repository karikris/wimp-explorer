# Bezrutczyk reanalysis scripts and workbook

The deposited [Bezrutczyk reanalysis workbook](Bezrutczyk_2021_re-analysis.xlsx) is the exact input to dataset `bez` in the historical release `2026-12-07-ten-plant-cleanup` and the qualified all-maize reconstruction `2026-12-09-all-maize-pub-v1-reconstructed`; its observation partition is unchanged. The spelling of the containing directory is part of the release manifest. For a rebuild, copy this workbook to `Datasets/Bezrytczyk et al 2021/Bezrutczyk_2021_re-analysis.xlsx` beneath the local source root.

| Workbook identity | Value |
| --- | --- |
| SHA-256 | `3e104f9ad60c9f2c2591785097b13e8cb44cf17396c50a0a2704e7abb5788a1d` |
| Size | 4,666,049 bytes |
| Imported worksheet | `Data_BS_vs_M` |
| Stable feature key | `Gene_ID_B73v4` |
| Workbook effects | `log2_BS_over_M` for all 20,848 tested genes |
| Remaining features | 3,732 detected but untested and 21,850 undetected, retained with missing effects |

The original study deposited its raw data as GEO GSE157757. The WIMP reanalysis retained 54 bundle-sheath and 3,988 mesophyll cells from one library. WIMP treats the effects as descriptive and leaves its significance fields empty. The workbook includes the reanalysis notes and validation sheets. Cite the original study alongside this versioned workbook when reporting the displayed effects. [Source study](https://doi.org/10.1093/plcell/koaa055) · [GEO accession](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157757) · [Release importer](../../src/wimp/bezrutczyk.py) · [Manuscript input hashes](../evidence/ten-plant-manuscript/panel-values.json)

To check the workbook directly from the repository root, run

```bash
printf '%s  %s\n' 3e104f9ad60c9f2c2591785097b13e8cb44cf17396c50a0a2704e7abb5788a1d \
  'docs/bezrutczyk-reanalysis/Bezrutczyk_2021_re-analysis.xlsx' | sha256sum -c -
```

Obtain the other datasets individually from the relevant publications and their data deposits. See the [reviewer guide](../evidence/ten-plant-manuscript/README.md) for the worksheet consumed by each adapter.

## Frozen R workflow

The `R/` directory was extracted byte for byte from `reproducibility/frozen_code/R/` in `Bezrutczyk2021_James_handoff_20261114T051320Z.zip`, SHA-256 `5fcaa6976afd166fb4b7a800a36f28d09d5814bbc775b0bb2541e84799432a3f`. The original ZIP remains in the local scientific archive. [File provenance](provenance.json) records the archive member and SHA-256 for each deposited file.

- `common.R` supplies the shared Seurat functions.
- `stageA.R` performs QC, normalisation, clustering and cell-group assignment.
- `stageB.R` exports differential expression and cell-type abundance values.
- `stageC_plots.R` draws validation plots.
- `stageD.R` performs the additional dataset audit.

These scripts use the configuration files and pinned environment preserved in the full handoff. That November 14 snapshot records a diagnostic analysis that failed the original-paper reproduction criteria. Its exact relationship to the November 23 workbook has yet to be established. The workbook identity above is independently authenticated against the manuscript scientific release.
