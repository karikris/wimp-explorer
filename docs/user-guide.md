# User guide

WIMP plots, for each queried gene and its orthologs, the log₂(BS/M) value reported by each dataset. Positive values indicate bundle sheath (BS) enrichment and negative values indicate mesophyll (M) enrichment.

## Search

Type one or more queries in the search box and press **Explore**. Separate up to 100 queries with commas or new lines.

| You can search by | Example |
| --- | --- |
| Gene ID (maize B73 RefGen_v4, sorghum, *S. viridis*) | `Zm00001d046170`, `Sobic.007G161500`, `SEVIR.4G143500` |
| Maize B73 RefGen_v5 or v3 gene ID | `Zm00001eb383680`, `GRMZM5G853723` |
| Gene symbol or protein name | `PEPC1`, `PGR5`, `PHT2;1` |
| Family or description term | `phosphoenolpyruvate carboxylase` |
| *Arabidopsis thaliana* best hit (AGI or symbol) | `AT2G15620`, `NIR1` |

- Greek letters and their spelled-out forms are equivalent (α and alpha, β and beta, γ and gamma).
- Common punctuation variants are equivalent: `PHT2;1`, `PHT2-1` and `PHT2.1` return the same genes.
- When a name matches several genes, WIMP lists the matches grouped by orthogroup. Each suggestion shows species, gene ID, symbol, gene name, Swiss-Prot name and Mercator family, and states which field matched. Choose the gene you want to view.
- A gene in the reference annotation with no measurement in any WIMP dataset is reported as having no WIMP data.

### Upload a gene list

**Upload CSV / TXT** accepts up to 100 exact gene IDs, one per line in a single column, with an optional `gene_id` header. WIMP checks every line before running the query and reports the line numbers of any IDs it does not recognise; nothing is changed until all lines are valid.

## Views

Four tabs above the plot show the same selection in different ways.

### Dot plot

Each point is one log₂(BS/M) value from one dataset for the queried gene or one of its orthologs in the other two species.

- Shape shows species: maize ●, sorghum ■, *S. viridis* ▲. Single-cell RNA-seq points are hollow.
- The black diamond is the mean across datasets (see [Statistics](#statistics)).
- Hover over, or focus, a point to see the dataset, gene, M and BS values, source identifier and the study's own significance result.

### Heatmap

Each cell is one measurement, arranged by query, species and evidence type (bulk RNA-seq, single-cell RNA-seq, proteomics, Ribo-seq). Blue cells indicate BS enrichment, red cells M enrichment and grey cells zero. Colour intensity reflects the size of the value. Within each block, cells run from largest to smallest when the block's median is positive, and from smallest to largest otherwise. A grey "Unavailable" cell means that species and evidence type have no value for that gene.

### Abundances

Shows the M (red) and BS (blue) values reported by each dataset, in that study's own unit (TPM, RPKM, CPM, spectral counts and so on; see the [Glossary](glossary.md)). Intervals show the SE or SD supplied with the data; points without intervals have no reported uncertainty. Values can be compared between genes within a dataset, but not between datasets that use different units.

Genes detected in only one cell type appear in this view. A ratio of mean abundances requires positive measurements in both cell types. A finite coefficient fitted by the study can still appear in the Dot plot and Heatmap. The Chotewutmontri and Barkan coefficients for these genes are shown but excluded from means and tests.

### Homologs

Shows one orthogroup at a time: the OrthoFinder gene tree beside a full-length alignment of the proteins, in the same row order.

- By default the three expression species are shown. Open **Plants/Genes** below the alignment to add any of the ten grasses in the OrthoFinder analysis, or to include or exclude individual genes.
- Each gene is labelled as the query, an ortholog, a paralog or unresolved, from the OrthoFinder classification.
- Residues are coloured by agreement with the anchor protein (match, difference or insertion, gap, ambiguous). Choose a different anchor to change the comparison.
- The toolbar offers zoom, fit, find a gene or alignment column, a conservation track, and downloads: tree as Newick or SVG, alignment as aligned FASTA or SVG.

See [Gene identifiers and orthology](identifiers-and-orthology.md#homolog-view) for how the tree and alignment are produced.

## Adding related genes

Two checkboxes appear under the search box when they would add data.

- **Show all homologs** adds paralogs and other members of the queried gene's orthogroup. Each added gene keeps its relationship label (paralog or unresolved).
- **Show similar genes** adds genes from a different orthogroup that share the queried gene's *A. thaliana* best hit. This finds related gene copies that OrthoFinder placed in separate orthogroups. If several orthogroups qualify, choose one from the list.

Neither option changes the black diamond, which always summarises the queried gene and its orthologs. Their genes receive their own labelled test in the statistics card.

## Filters

- **Plants/Genes**: show or hide species and individual genes.
- **Datasets**: select or clear any of the 14 datasets. All 14 are selected by default. The two light conditions of Nix et al. (300 and 600 µmol m⁻² s⁻¹) are treated as separate datasets.

Plots, means and *p*-values update immediately when filters change.

## Statistics

To the right of each gene, WIMP reports a *p*-value testing whether the dataset means differ consistently from zero. Select it to open the statistics card, which repeats the test:

- for all selected data;
- separately for bulk RNA-seq, Ribo-seq, proteomics and single-cell RNA-seq;
- with datasets from the same study first averaged into one value.

How to read it:

- A small *p*-value suggests that the mean of the selected dataset effects differs from zero under the assumptions of the test. It does not rule out a bias shared by the methods used to separate M and BS cells (for example, contamination of BS preparations with vascular tissue).
- *P*-values are not adjusted for testing many genes.
- The test needs at least two datasets with different values. Ribo-seq and single-cell RNA-seq each have one dataset, so they have no separate test.
- The study's own significance result for each value is in the point's hover card and in the CSV.

The calculation is described in [Methods](methods.md#statistical-analysis).

## What a missing point means

A dataset may have no point for a gene because the gene was not detected, not quantified, not reported, or could not be matched to the study's identifiers. A missing point is not evidence that the transcript or protein is absent from either cell type. See the [Glossary](glossary.md#missing-values) for the different cases.

## Downloads

- **Download CSV** saves the values behind the current plot as `wimp-evidence.csv`, including genes measured in only one cell type. Columns are described in [CSV columns](csv-columns.md).
- **Download figure** saves the plot as SVG (vector) or PNG (image).
- **Show log₂(BS/M) values**, below the plot, lists the plotted values in a table.
- The [annotations page](https://wimp.plantenergy.com.au/annotations/) lets you browse gene labels and their sources and download the full annotation tables.

## Identifying the data release

Each version of the WIMP data has a release ID. The current release and its software versions are reported at <https://wimp.plantenergy.com.au/api/v2/release>. Record the release ID when you report values from WIMP.
