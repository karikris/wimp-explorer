# Manuscript claim coverage

All rows use reconstructed release `2026-12-09-all-maize-pub-v1-reconstructed`, manifest `be91dd3f679153eb061797ac4ac653b41ef461a792afe3dde6ac7cb010f90e0c`. Native and independently restored PHP calculations agree. The original DOCX identity comes from the prior authenticated review; this run did not reread that file.

| Figure | Locus | Dataset n | Mean log₂(BS/M) | Two-sided p | Printed claim |
| --- | --- | ---: | ---: | ---: | --- |
| 1 | `SEVIR.4G143500` | 12 | -3.928384 | 6.350438e-07 | Matches |
| 1 | `SEVIR.3G276100` | 13 | 4.124387 | 5.0284923e-06 | Matches |
| 1 | `SEVIR.1G016600` | 13 | -0.438797 | 0.16497245 | Matches |
| 2 | `Sobic.005G231500` | 12 | 2.919704 | 0.0064678453 | Matches |
| 2 | `SEVIR.3G264600` | 13 | 0.256189 | 0.71279641 | Matches |
| 2 | `SEVIR.5G464900` | 13 | 2.815077 | 0.0092073133 | Matches |
| 2 | `SEVIR.9G420000` | 13 | -0.495261 | 0.2243919 | Matches |
| 2 | `SEVIR.5G037900` | 13 | 0.882220 | 0.039919091 | Matches |
| 2 | `SEVIR.1G220000` | 11 | 3.260412 | 1.9657248e-05 | **Count differs: printed n = 10, actual n = 11** |
| 2 | `SEVIR.9G133900` | 9 | 4.074654 | 0.00069924263 | Matches |
| 2 | `Zm00001d027854` | 10 | 3.297594 | 8.6158612e-05 | Matches |

| Additional claim | Result |
| --- | --- |
| Figure 1, 153 records | Matched in both interfaces; includes effect points and M/BS measurement records |
| Four RER4 species subsets | All four mean/p targets match |
| CRD1 proteomics and bulk-RNA subsets | Both mean/p targets match; proteomics range 0.64–3.41 also matches |
| Four single-cell detection summaries | All match; each binds to one workbook locus |
| RCA Döring effect −4.3 | Matches |
| SUT1 single-cell effect 0.20 | Matches |
| LCAA protein effects 2.27, 1.21, 0.16 | Present in Calace, Nix 300 and Friso; the all-public selection also includes Nix 600 at 0.41 |
| LCAA prose mean −1.25, p = 0.023 | Matches the seven-dataset bulk-RNA-only interpretation; original selector and six-dataset/Ribo wording remain unresolved |
| RER4 absolute-expression interpretation | Requires within-assay thresholds; ratios alone do not establish this claim |
| Raw-count-to-Bezrutczyk-workbook generation | Not rerun; authenticated workbook import and numerical checks passed |

[Proposed manuscript amendments](PUBLICATION-AMENDMENTS.md) retain the original failed count claim and state the remaining author decisions.

The seven bulk-RNA LCAA datasets are `borba_10h`, `chote_rna`, `denton`, `doring`, `emms`, `john` and `tausta_p9cm`. Their independently captured values yield mean −1.2525177295848857, p = 0.02279261683447528. Including Ribo yields eight dataset means, −1.225953013386775 and p = 0.01103379126377087. These are assay-defined interpretations, with no arbitrary dataset-subset search.
