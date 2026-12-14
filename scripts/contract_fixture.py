"""Generate clearly labeled synthetic observations for isolated browser CI, never publication."""

import argparse
import json
from pathlib import Path
from wimp.adapters import DATASETS, adapt
from wimp.build import write

p = argparse.ArgumentParser()
p.add_argument("--output", type=Path, required=True)
a = p.parse_args()
if a.output.exists():
    raise SystemExit("Choose a new fixture directory")
genes = []
aliases = []
links = []
observations = []
symbols = ["PGR5", "PGRL1alpha", "PGRL1beta", "KEA3", "VCCN1", "CLCe", "PHT4;1", "PEPC1"]
for i, symbol in enumerate(symbols):
    for sp in ["Zm", "Sv", "Sb"]:
        gene = f"{sp}SYNTHETIC{i}"
        genes.append(
            dict(
                gene_id=gene,
                species=sp,
                assembly="synthetic",
                description="Synthetic phosphoenolpyruvate carboxylase"
                if symbol == "PEPC1"
                else "Synthetic contract fixture",
                compartment="nuclear",
            )
        )
        aliases.append(dict(alias=symbol, gene_id=gene, method="curated_symbol"))
        aliases.append(dict(alias=gene, gene_id=gene, method="native_id"))
        for d in DATASETS:
            if d["species"] != sp:
                continue
            raw = dict(
                id=gene,
                M_mean="2",
                BS_mean="4",
                M_se=".1",
                BS_se=".2",
                n_sig="4",
                min_fdr=".001",
                log2_BS_M="1",
                logFC="1",
                FDR=".001",
                padj=".001",
                log2_BS_M_deseq2="1",
                sheet="BS (both clusters)",
                lnFC=".69314718",
                pct_in=".8",
                pct_other=".2",
                log2="-1",
                q=".001",
                diff="1",
                p=".001",
                rna_M_mean="2",
                rna_BS_mean="4",
                rna_M_se=".1",
                rna_BS_se=".2",
                rna_cutoff="yes",
                rna_l2="1",
                rna_fdr=".001",
                ribo_M_mean="2",
                ribo_BS_mean="4",
                ribo_M_se=".1",
                ribo_BS_se=".2",
                ribo_cutoff="yes",
                ribo_l2="1",
                ribo_fdr=".001",
            )
            if d["dataset_id"] in ["majeran08", "majeran05", "friso", "manandhar"]:
                continue
            if d["dataset_id"] == "bez":
                raw.update(Gene_ID_B73v4=gene, Status="Tested", log2_BS_over_M=1.0,
                           M_mean_SCT_UMI=2.0, BS_mean_SCT_UMI=4.0)
            o = adapt(d, raw, 100 + i)
            observations.append(o)
            links.append(dict(observation_id=o["observation_id"], gene_id=gene, method="synthetic"))
# Exercise archived Nix eligibility without requiring laboratory inputs in CI.
nix_dataset = dict(
    next(d for d in DATASETS if d["dataset_id"] == "calace"),
    dataset_id="nix2026_cl",
    label="Nix SYNTHETIC CI",
    metric="apLFQ ppm",
    reference="SYNTHETIC CI ONLY",
)
DATASETS = [*DATASETS, nix_dataset]
for gene in [g["gene_id"] for g in genes if g["species"] == "Sv"]:
    original = next(o for o in observations if o["feature_id"] == gene and o["dataset_id"] == "calace")
    row = dict(
        original,
        dataset_id="nix2026_cl",
        observation_id="nix2026_cl:" + gene,
        effect=1.3930718735097074,
        summary_eligible=False,
        source_file="SYNTHETIC CI ONLY",
    )
    observations.append(row)
    links.append(dict(observation_id=row["observation_id"], gene_id=gene, method="synthetic"))
write(
    a.output / "translation_effects.parquet",
    [
        dict(
            feature_id=o["feature_id"],
            dataset_id="chote_ribo",
            effect=0.75,
            q=0.01,
            rna_effect=1.0,
            ribo_effect=1.75,
            quantity_type="translation_efficiency",
            significance="not_significant",
            test_rule="SYNTHETIC CI ONLY",
            effect_semantics="XTAIL log2(BS/M TE)",
            source_file="SYNTHETIC-CI-ONLY",
            source_sheet="fixture",
            source_row=o["source_row"],
            source_file_sha256="synthetic",
        )
        for o in observations
        if o["dataset_id"] == "chote_ribo"
    ],
)
write(a.output / "genes.parquet", genes)
write(a.output / "aliases.parquet", aliases)
write(a.output / "links.parquet", links)
write(a.output / "datasets.parquet", DATASETS)
write(a.output / "observations/dataset=fixture/part.parquet", observations)
(a.output / "manifest.json").write_text(
    json.dumps(dict(schema_version=1, release_id="SYNTHETIC-CI-ONLY", staging=True))
)
