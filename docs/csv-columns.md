# CSV columns

**Download CSV** saves the values behind the current plot as `wimp-evidence.csv`. It contains exactly the records on screen after dataset, species and gene filters, including genes measured in only one cell type. Values keep the precision supplied to the explorer.

## Columns in every file

The download is named `wimp-evidence.csv`. Every file begins with the same 13 columns, in this order: `Query`, `Locus`, `Species`, `log2 (BS/M)`, `Dataset`, `M abundance`, `BS abundance`, `Abundance unit`, `Source feature`, `Test rule`, `P-value`, `Q-value`, `Significance`.

| Column | Contents |
| --- | --- |
| `Query` | The search term or gene ID the row belongs to |
| `Locus` | The gene the measurement is linked to. For a protein group, several gene IDs separated by semicolons |
| `Species` | Maize, sorghum or *S. viridis* |
| `log2 (BS/M)` | The value plotted (positive, BS-enriched; negative, M-enriched). Blank where no finite value exists |
| `Dataset` | The dataset label |
| `M abundance`, `BS abundance` | Mean abundance in each cell type, in the dataset's unit |
| `Abundance unit` | The unit of the two abundance columns (see the [Glossary](glossary.md#abundance-units)) |
| `Source feature` | The identifier used in the original study (transcript, protein accession or protein group) |
| `Test rule` | The study's own significance criterion for this dataset |
| `P-value`, `Q-value` | The study's own statistics for this measurement, where reported |
| `Significance` | Whether the measurement meets the study's criterion |

## Columns that appear only when relevant

Additional columns appear when the selected records supply them: `Quantity`, `Condition`, `Material`, `Tissue`, `Sample`, `Replicate`, `Cell type`, `Other abundance`, `M status`, `BS status`, `status`, `Family relationship`, `Annotation match`.

| Column | Contents |
| --- | --- |
| `Quantity`, `Condition`, `Material`, `Tissue`, `Sample`, `Replicate` | Experimental context supplied by the study |
| `Cell type`, `Other abundance` | Measurements for cell types other than M and BS |
| `M status`, `BS status`, `status` | A status other than measured, for example detected in too few cells to compare |
| `Family relationship` | Why a related gene was added (paralog or unresolved, from **Show all homologs**) |
| `Annotation match` | The shared *A. thaliana* best hit and orthogroup for genes added by **Show similar genes** |

A `Marker contrast` column, before these, holds any cluster-versus-other-cells contrast, kept separate from log₂(BS/M).

## Reading the file

- A blank cell means the value is unavailable or not applicable. A measured zero is written as `0`.
- When one measurement has several abundance rows within a query, its log₂(BS/M) value appears only on the first row.
- The study-level *p*-value, *q*-value and significance belong to the source measurement. WIMP's cross-dataset *p*-value is a separate calculation shown in the statistics card.
- When opening the file in a spreadsheet, import it as UTF-8 and set identifier and label columns to text. Text that begins with a tab, a line break or a formula character carries a leading apostrophe so spreadsheets do not run it as a formula; numbers keep their sign.

The API provides fuller downloads, including all measurements and the translation-efficiency estimates of Chotewutmontri and Barkan (2021).
