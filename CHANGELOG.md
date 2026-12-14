# Changelog

Software versions identify the application and its documentation. Each scientific data release has its own release ID and is not changed after publication. The earlier data releases are listed below the current software version.

## v0.1.0 (first public release)

- First public software version, with user and developer documentation, the archived diagnostic R workflow and authenticated Bezrutczyk workbook, and qualification receipts. The manuscript was submitted on 8 December 2026.
- The dot plot legend reads **Average**. Release preparation records the annotation producer separately from the orthology run.
- Designated manuscript publication candidate: `2026-12-07-all-maize-pub-v1`, manifest SHA-256 `0e29d0e3b8bbfdd16b1977aba27c2be8f525e07efec8bd4452c5fd28d8411969`. The exact delivery was unavailable. Distinct reconstruction `2026-12-09-all-maize-pub-v1-reconstructed` (manifest `be91dd3f679153eb061797ac4ac653b41ef461a792afe3dde6ac7cb010f90e0c`) passed qualification at `9b5e5805f2fd92b4a495605683314b81bb9cfe23`: both 150-execution browser matrices, strict backend/landing parity and complete normal/optimized Python runs (539 passed, one MySQL 8.4 skip each). [Evidence and remaining manuscript/publication actions](docs/evidence/all-maize-publication/README.md)
- Historical scientific release `2026-12-07-ten-plant-cleanup` qualified with software commit `561e92a900da7097d17c230cbc1af536e846ca18`. Both prepared browser matrices passed 150/150 executions, and the strict backend comparison and independent scientific and panel replays passed. [Qualification report](docs/evidence/ten-plant-manuscript/qualification-561e92a/README.md)
- Publication and archive identifiers will be added when available.

## 2026-12-04-annotation-weissmann-07

- Gene labels from an eight-level source order, starting with the transporter nomenclature of Weissmann et al. (2021).
- Search across gene symbols and names, *A. thaliana* best hits, Swiss-Prot names and Mercator4 families.
- Maize B73 RefGen_v5 identifiers searchable.
- Built on 2026-12-02-expression-deed24c3046dd8c8; expression data unchanged.

## 2026-12-02-expression-deed24c3046dd8c8

- 14 datasets from 12 studies across maize, sorghum and *S. viridis*.
- Genes linked by an OrthoFinder 3.2 analysis of ten panicoid grasses.
- Homologs view with gene trees and full-length alignments.
- Bezrutczyk et al. (2021) single-cell data from a re-analysis covering all detected genes.
