# Glossary

## Abundance units

| Unit | Definition | Datasets |
| --- | --- | --- |
| TPM | Transcripts per million: a transcript's share of the sample after adjusting for length, scaled to a total of one million | Borba, Denton, Tausta, Emms |
| RPKM | Reads per kilobase of transcript per million mapped reads, adjusting for transcript length and sequencing depth | Chotewutmontri and Barkan (RNA), Döring |
| Footprint RPKM | Length- and depth-normalised counts of ribosome-protected fragments; reflects both transcript abundance and ribosome loading | Chotewutmontri and Barkan (Ribo-seq) |
| CPM | Counts per million reads in the library; comparable across samples for a given gene, not adjusted for transcript length | John |
| SCT-corrected UMI per cell | Mean SCTransform-corrected count of unique molecular identifiers per cell in each cell population | Bezrutczyk |
| Spectral counts | Number of mass spectra assigned to a protein or protein group | Majeran |
| nSAF × 1,000 | Normalised spectral abundance factor (a protein's share of total length-adjusted spectral counts) multiplied by 1,000 | Friso |
| Normalised abundance | Precursor-ion intensity after between-sample normalisation | Calace |
| riBAQ (ppm) | Relative intensity-based absolute quantification: each protein's intensity, adjusted for its number of theoretical peptides, as parts per million of the total | Nix |

Units describe different molecular pools (for example transcripts versus proteins), so abundances can be compared between genes within a dataset but not between datasets.

## Missing values

| What you see | Meaning |
| --- | --- |
| No point for a dataset | The gene was not detected, not quantified, not reported, or could not be matched to the study's identifiers. This is not evidence of absence. |
| Point at 0 | The M and BS abundances were equal, or the study's coefficient was 0. |
| Abundance shown, no log₂(BS/M) | Detected in only one cell type, so there is no finite ratio. |
| Single-cell gene with detection status only | Detected in one to four cells, too few to calculate a fold change. |
| Grey "Unavailable" heatmap cell | No value for that species and evidence type. |
| No *p*-value | Fewer than two datasets, or no variation between dataset means. |

## Terms

| Term | Meaning in WIMP |
| --- | --- |
| log₂(BS/M) | log₂ of the ratio of bundle sheath to mesophyll abundance, or the study's equivalent fitted coefficient. Positive: BS-enriched; negative: M-enriched. +1 is a twofold BS enrichment |
| Dataset | One set of M/BS measurements from one study and condition. Some studies contribute two datasets |
| Evidence type | Bulk RNA-seq, single-cell RNA-seq, Ribo-seq or proteomics |
| Measurement | One reported value for one gene, protein or protein group in one dataset |
| Protein group | Proteins that the study's peptides could not tell apart, reported as one value and linked to each gene in the group |
| Orthogroup | The set of genes descended from a single gene in the last common ancestor of the ten species analysed |
| Ortholog | A gene in another species separated from the query by speciation |
| Paralog | A gene separated from the query by duplication |
| Unresolved | An orthogroup member that OrthoFinder classified as neither ortholog nor paralog of the query |
| Data release | A versioned, unchangeable build of the WIMP data, identified by a release ID |
