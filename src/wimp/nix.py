"""Import the supplied Nix CL M/BS protein cache without executing handoff scripts."""

from .summary_rules import summary_eligible

import csv
import hashlib
import json
import math
from pathlib import Path

import pyarrow as pa

from .build import write as atomic_parquet, sha
from .build import canonical

DATASET = "nix2026_cl"
DOI = "10.1101/2024.11.28.625945"
CITATION = (
    "Nix SJ, Morton CJ, Woodford R, Furbank RT, Ermakova M. "
    "Cell-preferential PGRL1 paralogs provide distinct modes of photoprotection in C4 photosynthesis. "
    "bioRxiv, version 2, 15 July 2026. " + DOI
)
FIELDS = [
    "locus",
    "prot",
    "name",
    "M_mean",
    "M_se",
    "BS_mean",
    "BS_se",
    "M_n",
    "BS_n",
    "log2FC_M_vs_BS",
    "q_storey_M_vs_BS",
    "n_pairs",
    "id",
]


def numeric(raw, field):
    if raw is None or raw.strip().lower() in {"", "nan", "na", "n/a", "null"}:
        return None
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError("Non-finite source field: " + field)
    if field in {"M_mean", "BS_mean", "M_se", "BS_se"} and value < 0:
        raise ValueError("Negative source abundance or SE")
    if field == "q_storey_M_vs_BS" and not 0 <= value <= 1:
        raise ValueError("Source q value outside 0..1")
    if field in {"M_n", "BS_n", "n_pairs"} and (value != int(value) or not 0 <= value <= 3):
        raise ValueError("Source detection/paired counts must be integers 0..3")
    return value


def extract(source: Path, output: Path, observation_schema, known_genes):
    if output.exists() or output.with_suffix(".building").exists():
        raise ValueError("Choose a new immutable Nix stage")
    temp = output.with_suffix(".building")
    temp.mkdir(parents=True)
    digest = sha(source)
    groups = {}
    source_rows = 0
    with source.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != FIELDS:
            raise ValueError("Unexpected Nix CL cache schema")
        for line, raw in enumerate(reader, 2):
            if None in raw or any(v is None for v in raw.values()) or not raw["prot"].strip() or not raw["id"].strip():
                raise ValueError("Malformed source row or missing feature identity")
            values = {k: numeric(raw[k], k) for k in FIELDS[3:-1]}
            group = raw["prot"].strip()
            if group in groups:
                if groups[group]["values"] != values:
                    raise ValueError("Conflicting aggregate values for the same protein group")
            else:
                groups[group] = dict(values=values, raw=raw, source_rows=[], loci=set())
            groups[group]["source_rows"].append(line)
            groups[group]["loci"].update(x.strip() for x in raw["locus"].split(";") if x.strip())
            groups[group]["loci"].add(raw["id"].strip())
            source_rows += 1
    observations, links, contrasts, measurements, features, audit = [], [], [], [], [], []
    missing_both = 0
    for protein, group in groups.items():
        v, raw = group["values"], group["raw"]
        feature = DATASET + ":" + hashlib.sha256(protein.encode()).hexdigest()[:24]
        line = group["source_rows"][0]
        m, b, q, pairs = (v[k] for k in ["M_mean", "BS_mean", "q_storey_M_vs_BS", "n_pairs"])
        modeled = q is not None and pairs is not None and pairs >= 2 and v["log2FC_M_vs_BS"] is not None
        effect = (
            -v["log2FC_M_vs_BS"]
            if modeled
            else math.log2(b / m)
            if m is not None and b is not None and m > 0 and b > 0
            else None
        )
        origin = "supplied_paired_limma_model" if modeled else "ratio_of_supplied_means"
        significance = (
            ("significant" if q < 0.05 and abs(effect) >= 1 else "not_significant") if modeled else "not_tested"
        )
        detail = (
            "Nix CL M/BS protein-group aggregates from supplied analysis cache. "
            "Means and SE are apLFQ ppm; the paired TMM model uses another normalization, so its effect can differ from the raw mean ratio. "
            "Source model is log2(M/BS), negated once to log2(BS/M). "
            "M_n/BS_n count positive detections among three reported replicates; n_pairs is model-paired count. "
            "Missing values remain null; no missingness imputation or biological absence is inferred. "
            "Primary raw proteomics files were not included in the handoff. Preprint: " + DOI
        )
        row = {field.name: None for field in observation_schema}
        row.update(
            observation_id=feature,
            dataset_id=DATASET,
            species="Sv",
            feature_id=feature,
            cluster="",
            m=m,
            bs=b,
            m_se=v["M_se"],
            bs_se=v["BS_se"],
            n_m=int(v["M_n"]) if v["M_n"] is not None else None,
            n_bs=int(v["BS_n"]) if v["BS_n"] is not None else None,
            sample_unit="positive_detection_count_of_3_design_replicates",
            effect=effect,
            metric="apLFQ ppm; model log2(BS/M)",
            sample_design="CL; three reported M/BS pairs; detection counts retained",
            q=q,
            p=None,
            significance=significance,
            effect_origin=origin,
            effect_semantics="direct",
            clipped=False,
            sign_flipped=modeled,
            status="observed" if m is not None or b is not None else "missing",
            detail=detail,
            source_file=str(source),
            source_row=line,
            source_json=json.dumps(
                dict(raw, source_rows=group["source_rows"], source_loci=sorted(group["loci"])), ensure_ascii=False
            ),
            summary_eligible=False,
            dataset_type="protein",
            evolutionary_group="eg2",
            evidence_class="direct_M_BS",
            feature_kind="protein_group",
            sampled_species="Sv",
            reference_species="Sv",
            contrast_id=feature,
            original_observation_id=feature,
        )
        row["summary_eligible"] = summary_eligible(row)
        observations.append(row)
        missing_both += int(m is None and b is None)
        linked = sorted({canonical(locus) for locus in group["loci"]} & known_genes)
        for gene in linked:
            links.append(dict(observation_id=feature, gene_id=gene, method="exact_source_locus"))
        aliases = sorted(
            {feature, protein, *protein.split(";"), *group["loci"], *(canonical(g) for g in group["loci"])}
        )
        features.append(
            dict(
                feature_id=feature,
                kind="protein_group",
                source_identifier=protein,
                description=raw["name"],
                aliases=aliases,
                dataset_id=DATASET,
                species="Sv",
            )
        )
        audit.append(
            dict(
                feature_id=feature,
                source_rows=group["source_rows"],
                loci=sorted(group["loci"]),
                gene_ids=linked,
                mapping_status="exact_source_locus" if linked else "unmapped_source_feature",
                source_sha256=digest,
            )
        )
        contrasts.append(
            dict(
                contrast_id=feature,
                dataset_id=DATASET,
                species="Sv",
                feature_id=feature,
                kind="direct_M_BS",
                numerator="BS",
                denominator="M",
                evidence_class="direct_M_BS",
                effect=effect,
                effect_scale="log2",
                effect_origin=origin,
                q=q,
                source_file_sha256=digest,
                source_row=line,
                source_sheet="aplfq.csv",
                n_pairs=int(pairs) if pairs is not None else None,
            )
        )
        for cell, mean, se in [("M", m, v["M_se"]), ("BS", b, v["BS_se"])]:
            measurements.append(
                dict(
                    measurement_id=feature + ":" + cell,
                    dataset_id=DATASET,
                    species="Sv",
                    feature_id=feature,
                    sample_id=None,
                    aggregate_id=feature + ":" + cell,
                    cell_type=cell,
                    value=mean,
                    uncertainty=se,
                    uncertainty_type="SE" if se is not None else "unavailable",
                    n=None,
                    n_unit="detection_counts_are_not_effective_biological_n",
                    source_detection_n=row["n_m" if cell == "M" else "n_bs"],
                    reported_design_n=3,
                    unit="apLFQ ppm",
                    quantity_type="protein_abundance",
                    status="observed" if mean is not None else "missing",
                    evidence_class="direct_M_BS",
                    source_file=str(source),
                    source_row=line,
                    source_file_sha256=digest,
                )
            )
    if not observations:
        raise ValueError("Empty source cache")
    for table, rows in [("observations", observations), ("contrasts", contrasts), ("measurements", measurements)]:
        write_part(
            temp, table, "eg2", "protein", DATASET, 0, rows, observation_schema if table == "observations" else None
        )
    atomic_parquet(temp / "links.parquet", links)
    atomic_parquet(temp / "features.parquet", features)
    atomic_parquet(temp / "nix_mapping_audit.parquet", audit)
    atomic_parquet(
        temp / "datasets.parquet",
        [
            dict(
                dataset_id=DATASET,
                label="Nix et al. 2026 · Setaria apLFQ (CL)",
                species="Sv",
                assay="Protein",
                metric="apLFQ ppm",
                sample_design="CL M/BS; three reported biological pairs",
                test_rule="Supplied paired limma/TMM: Storey q<0.05 and |log2FC|>=1; effect negated from M/BS",
                publication_status="preprint",
                citation=CITATION,
                citation_doi=DOI,
                citation_url="https://doi.org/" + DOI,
                preprint_version="2",
                preprint_date="2026-07-15",
                source_authority="supplied analysis cache; primary raw files not included",
                dataset_type="protein",
                evolutionary_group="eg2",
                evidence_class="direct_M_BS",
                experiment_family="Nix:Setaria:CL:2026-09-30",
                light_regime="constant_light",
                abundance_unit="apLFQ ppm",
            )
        ],
    )
    atomic_parquet(
        temp / "studies.parquet",
        [
            dict(
                study_id="Nix2026CL",
                original_experiment_id="Nix:Setaria:CL:2026-09-30",
                publication=DOI,
                publication_status="preprint",
                repository_aliases=[],
                processing_version="supplied_aplfq_cache_v1",
                citation=CITATION,
                preprint_version="2",
                preprint_date="2026-07-15",
            )
        ],
    )
    atomic_parquet(
        temp / "source_files.parquet",
        [
            dict(
                source_id="Nix2026CL:aplfq_cache",
                original_url=None,
                native_path=str(source),
                sha256=digest,
                bytes=source.stat().st_size,
                source_version="handoff_2026-10-29",
                reuse_status="Supplied Nix lab cache; user explicitly requested inclusion and preprint citation",
            )
        ],
    )
    temp.rename(output)
    return dict(
        source_rows=source_rows,
        protein_groups=len(observations),
        mapped_groups=len({r["observation_id"] for r in links}),
        missing_both=missing_both,
        contrasts_with_effect=sum(r["effect"] is not None for r in observations),
        measurements=len(measurements),
        source_sha256=digest,
    )


def write_part(root, table, group, assay, dataset, index, rows, schema=None):
    path = root / table / dataset / "part.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    import pyarrow.parquet as pq

    pq.write_table(pa.Table.from_pylist(rows, schema=schema), path, compression="zstd")
