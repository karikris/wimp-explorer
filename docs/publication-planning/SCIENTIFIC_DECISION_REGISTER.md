# Scientific ingestion decisions

The Ermakova Lab has settled the ingestion choices below. The [Data Sources article](../datasets.md) describes the transformations, and the [Methods](../methods.md) describe how WIMP combines measurements.

| Dataset | Decision |
|---|---|
| Calace 2021 | Keep all five rows. WIMP divides the out-of-range q-values 2, 8, 76, 105 and 952 by 1,000 as an integration decision. Retain the source p-values, effects and abundances. Retain all 233 observations with incomplete replicate intensities as currently reported. For each cell type, WIMP averages the available intensities and reports SE as sample SD / √4 when at least two intensities are available. A single intensity supplies a mean with unavailable SE. |
| Tausta 2014 | The designated all-maize publication policy retains the 23 unresolved Section 14 rows with unavailable effects and excludes them from means. The qualified reconstruction is `2026-12-09-all-maize-pub-v1-reconstructed`, manifest `be91dd3f679153eb061797ac4ac653b41ef461a792afe3dde6ac7cb010f90e0c`. The earlier cleanup release retains its original zero coefficients solely as a historical comparison baseline. |
| Bezrutczyk 2021 | Accept the independent WIMP reanalysis and its reported cell population. Further methodological detail belongs in the forthcoming publication. |
| Nix 2026 | James Nix approved the current work. Keep both light conditions and the workbook digest. Record the accession and terms for distributing the exact file when available. |
| Chotewutmontri and Barkan 2021 | RNA-seq and Ribo-seq use the same lysate. Keep both assays selectable and count them as one study. |
| Denton 2017 | Five slices each have three replicates per cell type. Significance counts come from per-slice FDRs. Error bars describe variation along the developmental gradient. R16 concerns a synthetic input. |
| John 2014 | Use Denton's genome-wide reanalysis with *Setaria viridis* IDs. Cite John and Denton. |
| Emms 2016 | Use the rounded TPMs from Expression Atlas E-MTAB-4021. Distinguish the retained file's header date from the Atlas release version. |
| Borba 2023 and Döring 2016 | Retain the current results. The lab has excluded further reanalysis from this publication work. |

## Questions for the lab

| Dataset | Question and evidence needed |
|---|---|
| Majeran 2008 | Can a historical accession crosswalk or original protein sequences resolve more of the 590 features? Report exact, ambiguous and unresolved matches separately. |
| Friso 2010 | When should a shared protein-group measurement contribute to an individual locus summary? Preserve all supported links and count the measurement once per aggregate. |

Escalate a question with its source rows, release ID and measured impact. Report mapping coverage for the release examined.
