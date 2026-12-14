"""Authoritative, unfiltered Bezrutczyk 2021 workbook import.

The workbook already supplies log2(BS/M). Cell-level tests from a single
library are provenance, not biological-replicate significance tests.
"""

from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import shutil

import openpyxl
import pyarrow as pa
import pyarrow.parquet as pq

WORKBOOK = "Datasets/Bezrytczyk et al 2021/Bezrutczyk_2021_re-analysis.xlsx"
WORKBOOK_NAME = Path(WORKBOOK).name
WORKBOOK_SHA256 = "3e104f9ad60c9f2c2591785097b13e8cb44cf17396c50a0a2704e7abb5788a1d"
SHEET = "Data_BS_vs_M"
SOURCE_ROOT = "HANDOFF_M-vs-BS_expression_2026-10-29"
ATTRIBUTION = (
    "Reanalyzed from Bezrutczyk et al. (2021) raw data (GEO GSE157757) "
    "using the authors' published method."
)
METADATA = dict(
    dataset_id="bez",
    label="Bezrutczyk 2021 (scRNA-seq reanalysis)",
    cache="bezrutczyk",
    species="Zm",
    assay="RNA",
    dataset_type="single_cell_rna",
    evidence_class="direct_M_BS",
    metric="SCT-corrected UMI per cell",
    abundance_unit="SCT-corrected UMI per cell",
    sample_design="One library; 54 BS cells / 3988 M cells; cells are not biological replicates",
    test_rule="Descriptive log2(BS/M); all tested genes retained; cell-level p/FDR not used for significance",
    publication_status="published",
    experiment_family="Bezrutczyk 2021",
    source_authority=ATTRIBUTION,
    source_file=WORKBOOK_NAME,
    source_sheet=SHEET,
    effect_column="log2_BS_over_M",
    effect_unit="log2(BS/M)",
    citation_doi="10.1093/plcell/koaa055",
    citation_url="https://doi.org/10.1093/plcell/koaa055",
    reference=(
        "Bezrutczyk M et al. 2021. Evidence for phloem loading via the abaxial bundle sheath cells "
        "in maize leaves. The Plant Cell 33:531–547. doi:10.1093/plcell/koaa055. " + ATTRIBUTION
    ),
    reanalysis_caveat="4042 retained cells versus 3763 reported; author cell set and p-values not reproduced",
)


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def verify_workbook(path, expected_sha256=WORKBOOK_SHA256):
    if not path.is_file():
        raise ValueError(f"Missing Bezrutczyk workbook: {path}")
    if digest(path) != expected_sha256:
        raise ValueError(f"Bezrutczyk workbook SHA-256 mismatch: {path}")


def _row_dict(columns, cells, location):
    if len(cells) > len(columns) and any(v is not None for v in cells[len(columns):]):
        raise ValueError(f"Unexpected extra column values at {location}")
    padded = (*cells[:len(columns)], *(None,) * max(0, len(columns) - len(cells)))
    return dict(zip(columns, padded, strict=True))


def read_workbook(path):
    workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        values = iter(workbook[SHEET].values)
        columns = next(values)
        required = {"Gene_ID_B73v4", "Status", "log2_BS_over_M", "M_mean_SCT_UMI", "BS_mean_SCT_UMI"}
        if not required.issubset(columns):
            raise ValueError("Bezrutczyk reanalysis workbook columns changed")
        rows, seen = [], set()
        for line, cells in enumerate(values, 2):
            row = _row_dict(columns, cells, f"{SHEET}:{line}")
            gene = row["Gene_ID_B73v4"]
            if not isinstance(gene, str) or not gene or gene in seen:
                raise ValueError(f"Missing or duplicate source gene at {SHEET}:{line}")
            seen.add(gene)
            effect = row["log2_BS_over_M"]
            if row["Status"] == "Tested":
                if not isinstance(effect, (int, float)) or not math.isfinite(effect):
                    raise ValueError(f"Tested gene lacks finite log2 effect: {gene}")
            elif row["Status"] not in {"Detected, not tested", "Not detected"} or effect is not None:
                raise ValueError(f"Unexpected detection/effect state: {gene}")
            rows.append((line, row))
        if not rows:
            raise ValueError("Empty Bezrutczyk reanalysis workbook")
        return rows
    finally:
        workbook.close()


def observation(row, line):
    tested = row["Status"] == "Tested"
    effect = row["log2_BS_over_M"] if tested else None
    status = "observed" if tested else "detected_not_tested" if row["Status"] == "Detected, not tested" else "not_detected"
    detail = ATTRIBUTION + " " + METADATA["reanalysis_caveat"] + ". "
    detail += (
        "Combined BS/M comparison; workbook log2 effect retained without filtering or conversion."
        if tested else "Detected in too few cells to compare." if status == "detected_not_tested"
        else "Not detected in this dataset."
    )
    detail += (
        f" Detection fractions BS/M: {row.get('BS_pct_cells_detected')}/{row.get('M_pct_cells_detected')}."
        " One library; cell-level p/FDR are retained only in source provenance."
    )
    return dict(
        observation_id="bez:" + row["Gene_ID_B73v4"], dataset_id="bez", species="Zm",
        feature_id=row["Gene_ID_B73v4"], cluster="BS vs M (combined)",
        m=row["M_mean_SCT_UMI"] if tested else None, bs=row["BS_mean_SCT_UMI"] if tested else None,
        m_se=None, bs_se=None, effect=effect, metric=METADATA["metric"],
        sample_design=METADATA["sample_design"], n_m=3988, n_bs=54,
        sample_unit="cells from one library; not biological replicates",
        significance="not_tested", p=None, q=None, effect_origin="workbook_reanalysis_log2_BS_over_M",
        effect_semantics="direct", clipped=False, sign_flipped=False, status=status, detail=detail,
        source_file=WORKBOOK_NAME, source_row=line, source_json=json.dumps(row, ensure_ascii=False, allow_nan=False),
        summary_eligible=tested,
    )


def source_receipt(path, rows):
    counts = Counter(row["Status"] for _, row in rows)
    return dict(
        source_file=WORKBOOK_NAME, source_sheet=SHEET, source_sha256=digest(path),
        effect_column="log2_BS_over_M", effect_unit="log2(BS/M)",
        gene_count=len(rows), tested_gene_count=counts["Tested"],
        detected_not_tested_gene_count=counts["Detected, not tested"],
        not_detected_gene_count=counts["Not detected"], significance_filter=False,
        attribution=ATTRIBUTION, reanalysis_caveat=METADATA["reanalysis_caveat"],
        cell_level_statistics="Provenance only; no biological-replicate significance claim",
    )


def reference_gene(row):
    gene = row["Gene_ID_B73v4"]
    return dict(
        gene_id=gene, species="Zm", assembly="B73_v4",
        description=row.get("Published_description") or "",
        compartment="organellar" if gene.startswith(("ZemaCp", "ZeamMp")) else "nuclear",
    )


def _write(path, rows, schema=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    # Do not mutate hard-linked immutable parent files.
    temporary = path.with_suffix(path.suffix + ".next")
    pq.write_table(pa.Table.from_pylist(rows, schema=schema), temporary, compression="zstd")
    temporary.replace(path)


def replace_release(base, workbook, output):
    """Replace only Bez evidence, retaining every other dataset and relationship."""
    from .build import validate

    base, workbook, output = Path(base).resolve(), Path(workbook).resolve(), Path(output).resolve()
    validate(base)
    if output.exists():
        raise ValueError("Choose a new immutable release directory")
    verify_workbook(workbook)
    rows = read_workbook(workbook)
    receipt = source_receipt(workbook, rows)
    shutil.copytree(base, output, copy_function=os.link)
    part = next((output / "observations").glob("*/part.parquet"))
    schema = pq.read_schema(part)
    observations = [observation(row, line) for line, row in rows]
    for old in (output / "observations").glob("*/part.parquet"):
        if old.parent.name in {"bez", "dataset=bez"}:
            old.unlink()
    _write(output / "observations/dataset=bez/part.parquet", observations, schema)
    genes = pq.read_table(base / "genes.parquet").to_pylist()
    known = {r["gene_id"] for r in genes}
    added_genes = [reference_gene(row) for _, row in rows if row["Gene_ID_B73v4"] not in known]
    _write(output / "genes.parquet", genes + added_genes, pq.read_schema(base / "genes.parquet"))
    links = [r for r in pq.read_table(base / "links.parquet").to_pylist() if not r["observation_id"].startswith("bez:")]
    links += [dict(observation_id=o["observation_id"], gene_id=o["feature_id"], method="exact_source_locus") for o in observations]
    _write(output / "links.parquet", links)
    aliases = {tuple(r[k] for k in ("alias", "gene_id", "method")) for r in pq.read_table(base / "aliases.parquet").to_pylist()}
    for _, row in rows:
        gene = row["Gene_ID_B73v4"]
        aliases.add((gene, gene, "exact"))
        aliases.add(("bez:" + gene, gene, "namespaced_source_feature"))
    _write(output / "aliases.parquet", [dict(alias=a, gene_id=g, method=m) for a, g, m in sorted(aliases)])
    datasets = pq.read_table(base / "datasets.parquet").to_pylist()
    for ds in datasets:
        if ds["dataset_id"] == "bez":
            ds.update(METADATA, source_sha256=receipt["source_sha256"])
    keys = list(dict.fromkeys(k for ds in datasets for k in ds))
    _write(output / "datasets.parquet", [{k: ds.get(k) for k in keys} for ds in datasets])
    manifest = json.loads((base / "manifest.json").read_text())
    manifest.update(
        release_id=output.name, parent_release=base.name, parent_manifest_sha256=digest(base / "manifest.json"),
        observation_count=manifest["observation_count"] - pq.read_table(next((base / "observations").glob("*bez/part.parquet")) ).num_rows + len(observations),
        gene_count=len(genes) + len(added_genes), bezrutczyk_reanalysis=receipt,
    )
    manifest.setdefault("source_inputs", {})[WORKBOOK_NAME] = receipt["source_sha256"]
    manifest["files"] = {str(p.relative_to(output)): digest(p) for p in sorted(output.rglob("*")) if p.is_file() and p.name != "manifest.json"}
    # The manifest itself may be hard linked to the parent.
    temporary = output / "manifest.json.next"
    temporary.write_text(json.dumps(manifest, indent=2) + "\n")
    temporary.replace(output / "manifest.json")
    validate(output)
    return receipt
