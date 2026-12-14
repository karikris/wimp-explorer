# OrthoFinder run records

Records of the OrthoFinder 3.2 analysis (run `deed24c3046dd8c8`) used to link genes across species in WIMP. Ten grass proteomes contributed 479,044 nuclear proteins, one representative protein per gene. Methods are described in [Gene identifiers and orthology](../docs/identifiers-and-orthology.md#orthofinder-analysis).

| File | Contents |
| --- | --- |
| `current-10-plants/Results_cohort/Log.txt` | OrthoFinder's own run log, unmodified (it includes the original command and paths on the machine that ran it) |
| `current-10-plants/Results_cohort/Citation.txt` | OrthoFinder's software citations |
| `current-10-plants/Results_cohort/WorkingDirectory/SpeciesIDs.txt` | OrthoFinder species index and input file name |
| `current-10-plants/Results_cohort/WorkingDirectory/SequenceIDs.txt` | OrthoFinder sequence index and input gene identifier |
| `orthofinder-files.sha256` | SHA-256 checksums of the four files above |
| `proteome-checksums.tsv` | Each input FASTA file, its number of genes and its SHA-256 checksum |

## Input proteomes

| Input | Species | Source |
| --- | --- | --- |
| `Zm.fa` | *Zea mays* B73 RefGen_v4 | [Ensembl Plants release 47 peptide FASTA](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-47/fasta/zea_mays/pep/Zea_mays.B73_RefGen_v4.pep.all.fa.gz) |
| `Sb.fa` | *Sorghum bicolor* BTx623 NCBIv3, gene set v3.1.1 | [Ensembl Plants release 63 peptide FASTA](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/sorghum_bicolor/pep/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.pep.all.fa.gz) |
| `Sv.fa` | *Setaria viridis* A10.1 v2.0 | [Ensembl Plants release 63 peptide FASTA](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/setaria_viridis/pep/Setaria_viridis.Setaria_viridis_v2.0.pep.all.fa.gz) |
| `Ag.fa` | *Andropogon gerardii* Kellogg1272 haplotype 2 | [NCBI GCA_060683995.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_060683995.1/) |
| `Ca.fa` | *Cenchrus americanus* Tift23D2B1-P1-P5 | [Figshare 21261129 v1](https://doi.org/10.6084/m9.figshare.21261129.v1) (`Tift_fil_prot.fa`, `Tift_fil.gff3`) |
| `Cp.fa` | *Cenchrus purpureus* cv. Purple | [CNCB Genome Warehouse GWHAORA00000000](https://ngdc.cncb.ac.cn/gwh/Assembly/10340/show) |
| `Pn.fa` | *Paspalum notatum* var. *saurae* | [NCBI GCA_036689595.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_036689595.1/) |
| `Ssp.fa` | *Saccharum spontaneum* AP85-441 | [Ensembl Plants release 63 peptide FASTA](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/saccharum_spontaneum/pep/Saccharum_spontaneum.Sspon.HiC_chr_asm.pep.all.fa.gz) |
| `Si.fa` | *Setaria italica* Yugu1, annotation v2.2 | [Phytozome](https://phytozome-next.jgi.doe.gov/info/Sitalica_v2_2) |
| `Tt.fa` | *Themeda triandra* ThtriWBW_v1.0 | [NCBI GCA_057662145.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_057662145.1/) |

The FASTA files themselves are not in the repository. Each was filtered to one representative protein per nuclear gene before the run, as described in the methods; `proteome-checksums.tsv` identifies the exact filtered files.

## Verify

From the repository root:

```sh
(cd orthofinder && sha256sum -c orthofinder-files.sha256)
python scripts/verify_ten_plant_provenance.py --repo . --output ten-plant.json
```
