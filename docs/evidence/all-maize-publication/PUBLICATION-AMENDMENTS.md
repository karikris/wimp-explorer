# Manuscript amendments and publication dependencies

The fixed claims refer to the previously authenticated `WIMP v2.docx`, 384,022 bytes, SHA-256 `d4fd90f57691bc161d103f6b2a1c44732ba50b1f3a0fe52e4ecee608719fb888`. The original DOCX was unavailable in this checkout; this run uses the recovered, checksummed claim specification and does not claim to reauthenticate the document or modify it.

The adopted scientific policy is reconstructed as `2026-12-09-all-maize-pub-v1-reconstructed`, manifest SHA-256 `be91dd3f679153eb061797ac4ac653b41ef461a792afe3dde6ac7cb010f90e0c`. The designated original `2026-12-07-all-maize-pub-v1` remains a distinct identity. Cleanup is historical.

## PHT2 contributing dataset count

For `SEVIR.1G220000`, the explicit all-public/direct-orthologue selection produces **11** contributing dataset means, mean log₂(BS/M) **3.260411501695799**, SE **0.43229745607123565**, two-sided one-sample t-test p **1.9657248027016567 × 10⁻⁵**. The printed mean 3.26 and p < 0.001 agree; the manuscript's n = 10 does not.

The contributors are `bez`, `borba_10h`, `chote_ribo`, `chote_rna`, `denton`, `doring`, `emms`, `john`, `nix2026_ribaq_hl`, `nix2026_ribaq_ml` and `tausta_p9cm`. Full observation identities and per-dataset values are in both readers' gene-set receipts.

Proposed replacement, if the documented all-public selection is intended:

> PHT2;1 and its direct orthologues had a mean log₂(BS/M) of 3.26 across 11 contributing dataset means (two-sided one-sample t-test, p = 1.97 × 10⁻⁵).

The original printed claim is retained in the specification and continues to fail its agreement gate. This proposal is not an author-approved manuscript revision.

## LCAA selection

The all-public LCAA result agrees with Figure 2's printed p = 0.224. The prose's separate mean −1.25 and p = 0.023 require the original dataset selection. The canonical bulk-RNA-only layer gives **seven** contributing dataset means, mean **−1.2525177295848857** and p **0.02279261683447528**, reproducing the printed −1.25 and 0.023. The alternative bulk-RNA-plus-ribosome-profile layer gives eight contributing dataset means, mean −1.225953013386775 and p = 0.01103379126377087. These are two assay-defined interpretations computed offline from both readers’ captured point inventories; no arbitrary dataset-subset search was performed. The text’s count of six bulk-RNA datasets and its reference to ribosome profiling therefore still require clarification.

Recover the original selection receipt (release, loci/species, dataset IDs and exclusions), or state an explicit revised selection and update its mean, p-value and contributor count. A filter set chosen merely to match the printed numbers would not establish reproduction.

## Other checks and interpretation

All ten other fixed Figure 1/2 claims, six explicit species/assay subset claims, and four uniquely mapped workbook detection summaries agree at printed precision. Both readers reproduce Figure 1’s 153 interface records; that count includes effect points and M/BS measurements, rather than independent test contributions. RCA’s Döring effect −4.3, SUT1’s single-cell effect 0.20, and CRD1’s proteomics range 0.64–3.41 also reproduce. The quoted LCAA protein effects are present (Calace 2.27, Friso 0.16, Nix 300 1.21); the all-public selection additionally includes Nix 600 at 0.41. Check RCA’s wording “ten other datasets” against the actual twelve-dataset contributor list. Detection checks use the recorded 54 BS and 3,988 M cells and the workbook's original fraction precision. The manuscript coverage table and raw receipts retain each result separately.

Describe the across-dataset test as an unadjusted, descriptive one-sample test of equally weighted selected dataset means. Known shared preparations and study groups limit claims of independence; the study-group sensitivity result does not establish biological replication. Single-cell detection fractions and workbook coefficients remain descriptive within the original library. Workbook authentication/import replay does not reproduce raw-count-to-workbook generation.

## Publication dependencies

- Resolve the PHT2 count and LCAA selector in the actual manuscript, and retain the revised document's identity.
- Confirm terms for public redistribution of the exact deposited Bezrutczyk workbook and retain the Nix supplement acquisition/rights record. Study-data deliveries remain local under the existing release policy.
- The GitHub repository is currently private. A release draft and source snapshot do not establish public code availability. Public visibility and archival publication require the corresponding final publication action.
- Add real source archive/publication identifiers after issuance. No DOI or public archive accession is invented here.

Suggested code-availability wording for use after public release:

> WIMP Explorer v0.1.0 source code and reproducibility records are available from https://github.com/karikris/wimp-explorer. The analysis used reconstructed scientific release `2026-12-09-all-maize-pub-v1-reconstructed` (manifest SHA-256 `be91dd3f679153eb061797ac4ac653b41ef461a792afe3dde6ac7cb010f90e0c`). The release records identify the qualified software commit, exact environments, original study-input checksums and acquisition routes. The authenticated Bezrutczyk reanalysis workbook and archived R workflow accompany the source under their recorded redistribution terms. Insert the issued source-archive DOI here.
