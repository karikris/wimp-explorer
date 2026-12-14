# Gene identifiers and orthology

WIMP attaches every measurement to a gene in one reference annotation per species, names each gene from a fixed order of sources, and links genes across species with OrthoFinder.

## Reference annotations

| Species | Annotation | Assembly | Source | Identifiers |
| --- | --- | --- | --- | --- |
| Maize (*Zea mays*) | B73 RefGen_v4 | GCA_000005005.6 | Ensembl Plants release 47 | `Zm00001d…` |
| Sorghum (*Sorghum bicolor*) | BTx623 Sorghum_bicolor_NCBIv3, gene set v3.1.1 | GCA_000003195.3 | Ensembl Plants release 63 | `Sobic.…` |
| *Setaria viridis* | A10.1 Setaria_viridis_v2.0, JGI annotation | GCA_005286985.1 | Ensembl Plants release 63 | `SEVIR.…` |

These annotations are used to display and link all genes, and their proteins are three of the ten proteomes in the OrthoFinder analysis.

### Standardising identifiers

Each dataset's identifiers were converted to a canonical form, for example sorghum `SORBI_3` identifiers to `Sobic`, *S. viridis* identifiers to `SEVIR`, and transcript or protein suffixes removed. Every measurement also keeps the identifier used in the original study, which is shown in the hover card and the CSV.

### Maize assembly versions

**B73 RefGen_v3 to v4.** Maize datasets annotated with RefGen_v3 gene models (`GRMZM…` and `AC…` identifiers) were mapped to RefGen_v4 with the MaizeGDB B73 v3–v4 gene-lookup tables (Portwood et al., 2019). Where one v3 gene mapped to several v4 genes, or several v3 genes to one v4 gene, each resulting pair was retained, and the original identifier is shown alongside the v4 identifier.

**B73 RefGen_v5.** Measurements stay attached to RefGen_v4 genes, but v5 identifiers (`Zm00001eb…`; Hufford et al., 2021) can be searched. A v4–v5 pair is accepted when MaizeGDB Pan-genes and MaizeMine each identify the two genes as each other's only partner. This applies to 26,308 of the 46,430 v4 genes. For 55 genes the two resources name different partners; WIMP lists the candidates and asks you to choose. All 44,303 v5 gene models can be searched; a v5 model without an accepted v4 partner returns its annotation but no WIMP data.

For example, maize phosphoenolpyruvate carboxylase 1 (*pep1*) is `Zm00001d046170` (v4) and `Zm00001eb383680` (v5); both return the same measurements. The RNA measurement has a fitted log₂ (BS/M) of −2.76.

The per-gene v4–v5 table, including which resource supported each pair and whether the v4 protein matches a v5 isoform, is [`docs/evidence/refgen-v5/maize-loci.tsv.gz`](evidence/refgen-v5/maize-loci.tsv.gz).

### Plastid and mitochondrial genes

Not all datasets mapped reads or peptides to the organellar genomes, so only nuclear genes were included in the orthology analysis. Organellar genes therefore have no orthogroup and are not linked between species. Their measurements are shown under their own organellar identifiers (for example `ZemaCp032`, maize *rbcL*, and `KT289405.1:ALF36099.1` in *S. viridis*), so they must be searched separately in each species. Excluding them also prevents nuclear fragments of organellar origin (such as *nad7*-like fragments annotated as NdhH) from being mistaken for the organellar genes.

## Gene labels

The symbol or name shown for each nuclear gene is taken from the first available source in this order:

1. DCT transporter nomenclature curated by Weissmann et al. (2021)
2. *S. viridis* protein annotations from Nix et al. (submitted)
3. Agreed maize RefGen_v5 gene models
4. MaizeGDB RefGen_v4 annotations
5. The *Arabidopsis thaliana* best hit from Phytozome (Goodstein et al., 2011), shown as "*A. thaliana* best hit: …"
6. The Swiss-Prot description, shown as "Similar to …"
7. The Mercator4 annotation (Schwacke et al., 2019), shown as "… family"
8. A name shared by the gene's direct orthologs in the other two expression species

A name is inherited from orthologs (source 8) only when the orthologs' own names come from sources 1–4, so names cannot be passed along a chain of inferred labels. Genes with no informative label show their identifier alone.

Searches cover all of these sources, plus gene identifiers and aliases, so a gene can be found by any of its names. The [annotations page](https://wimp.plantenergy.com.au/annotations/) lists the label and source for every gene and provides the full tables for download.

## OrthoFinder analysis

### Proteomes

OrthoFinder 3.2 (Emms and Kelly, 2019; Emms et al., 2026) was run on the predicted proteomes of ten panicoid grasses: the three expression species and seven others that help place gene duplications on the species tree.

| Species | Annotation and source | Nuclear genes |
| --- | --- | ---: |
| *Zea mays* | B73 RefGen_v4, Ensembl Plants release 47 | 39,324 |
| *Sorghum bicolor* | BTx623 NCBIv3, gene set v3.1.1, Ensembl Plants release 63 | 34,118 |
| *Setaria viridis* | A10.1 v2.0 (JGI), Ensembl Plants release 63 | 38,334 |
| *Andropogon gerardii* | Kellogg1272 haplotype 2, AgerardiiHAP2 v1.0, NCBI GCA_060683995.1 | 88,435 |
| *Cenchrus americanus* | Tift23D2B1-P1-P5 (Ramu et al., 2023), Figshare 21261129 v1 | 36,510 |
| *Cenchrus purpureus* | cv. Purple, CNCB Genome Warehouse GWHAORA00000000 | 65,485 |
| *Paspalum notatum* var. *saurae* | IICAR_Pnotatum_1.0, NCBI GCA_036689595.1 | 45,090 |
| *Saccharum spontaneum* | AP85-441 Sspon.HiC_chr_asm, Ensembl Plants GCA_003544955.1 | 53,284 |
| *Setaria italica* | Yugu1, annotation v2.2, Phytozome | 34,584 |
| *Themeda triandra* | ThtriWBW_v1.0, NCBI GCA_057662145.1 | 43,880 |
| **Total** | | **479,044** |

Download links and SHA-256 checksums for each input are in [`orthofinder/`](../orthofinder/).

### Representative proteins

Each nuclear gene is represented by one protein, so that alternative splice forms are not counted as gene duplications:

- the longest encoded protein (for maize, sorghum and *S. viridis*, with terminal stop codons removed and ties resolved by file order; for the other genomes, ties resolved by protein accession);
- for *S. italica*, the protein of the transcript Phytozome flags as primary.

Separate genes keep separate identifiers even when their proteins are identical.

### Settings

DIAMOND 2.2.8 (Buchfink et al., 2021) for similarity searches (BLOSUM62; gap opening 11, extension 1), MCL 22-282 (Enright et al., 2002) for clustering, MAFFT 7.526 (Katoh and Standley, 2013) for alignment and FastTree 2.2.0 (Price et al., 2010) for gene trees, inferred from multiple sequence alignments:

```sh
orthofinder -f proteomes/ -M msa -A mafft -T fasttree -n cohort -t 12 -a 3
```

### Relationships used by WIMP

An orthogroup contains the descendants of a single gene in the last common ancestor of the ten species. Within an orthogroup, OrthoFinder uses the gene tree to classify each pair of genes as orthologs (separated by speciation) or paralogs (separated by duplication); members with neither classification are labelled unresolved. The WIMP release contains 39,353 orthogroups.

- A query returns the queried gene and its orthologs in the other two expression species.
- **Show all homologs** adds the other members of the orthogroup, labelled paralog or unresolved.
- **Show similar genes** adds genes from a different orthogroup when both the queried gene and the candidate have exactly one, shared, *A. thaliana* best hit.

Orthology describes shared ancestry, not shared function. Equivalent biochemical function needs evidence such as substrate specificity, subcellular localisation or enzyme activity.

## Homolog view

The **Homologs** tab shows the OrthoFinder gene tree for the queried gene's orthogroup beside a full-length alignment of the representative proteins used for orthology inference.

- The tree is shown with its OrthoFinder branch lengths. Node support values are OrthoFinder duplication support, not bootstrap support.
- OrthoFinder trims alignments before inferring trees, so its alignment is displayed only when it contains every member at full length. Otherwise the unique protein sequences of the orthogroup are realigned with MAFFT 7.526 (`--amino --anysymbol --auto`), with identical proteins sharing one row. This display alignment does not affect the tree or the orthology assignments.
- Alignments are drawn with JBrowseMSA (react-msaview 11.3.0 in the qualified reader environment; Diesh et al., 2023), with rows in gene-tree order.

## References

Buchfink B, Reuter K, Drost H-G. 2021. Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods* 18: 366–368.

Emms DM, Kelly S. 2019. OrthoFinder: phylogenetic orthology inference for comparative genomics. *Genome Biology* 20: 238. <https://doi.org/10.1186/s13059-019-1832-y>

Emms DM, Liu Y, Belcher L, Holmes J, Kelly S. 2026. OrthoFinder: improved phylogenetic orthology inference with enhanced accuracy and scalability. *Nature Methods* 23: 1327–1333. <https://doi.org/10.1038/s41592-026-03126-6>

Full references for the remaining citations are in the WIMP paper.
