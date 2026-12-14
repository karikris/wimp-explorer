"""Versioned ingestion of the explicitly supplied Nix S-Trap workbook."""

import hashlib
import json
import math
import re
import statistics
from collections import Counter, defaultdict

import openpyxl
import pyarrow as pa
import pyarrow.parquet as pq

from .build import canonical, sha, write

SOURCE_SHA = "5466c3eec6a47e47b29581fb4ab3808648190c50e90e31e0d9175221fb6474af"
VERSION = "nix_ribaq_workbook_v1"
DATASETS = {"ML": "nix2026_ribaq_ml", "HL": "nix2026_ribaq_hl"}
STUDY = "Nix:S-Trap:ME034V-1:workbook-v1"
CITATION = (
    "Nix, Ermakova & Furbank. S-Trap-based proteomics of mesophyll and bundle sheath cells of "
    "Setaria viridis grown under moderate or high light. Supplied Supplementary Tables S1–S17; "
    "publication and manuscript version not independently verified."
)


def _row_dict(columns, cells, location):
    if len(cells) > len(columns) and any(v is not None for v in cells[len(columns):]):
        raise ValueError(f"Unexpected extra column values at {location}")
    padded = (*cells[:len(columns)], *(None,) * max(0, len(columns) - len(cells)))
    return dict(zip(columns, padded, strict=True))


def table(book, name):
    stream = book[name].iter_rows(values_only=True)
    for _ in range(3):
        next(stream)
    columns = next(stream)
    if not (len(columns) == len(set(columns))):
        raise ValueError(name + ': duplicate columns')
    return [
        {**_row_dict(columns, values, f"{name}:{row}"), "_excel_row": row}
        for row, values in enumerate(stream, 5)
        if any(v is not None for v in values)
    ]


def mean_se(values):
    values = [v for v in values if v is not None]
    if not (all(isinstance(v, (float, int)) and not isinstance(v, bool) and math.isfinite(v) and v >= 0 for v in values)):
        raise ValueError("Nix riBAQ abundances must be finite, non-negative numbers")
    return (
        statistics.mean(values) if values else None,
        statistics.stdev(values) / math.sqrt(len(values)) if len(values) >= 2 else None,
        len(values),
    )


def extract(source, output, base):
    digest = sha(source)
    if digest != SOURCE_SHA:
        raise ValueError("Workbook differs from the authorized frozen source; create a new source version")
    output.mkdir(parents=True, exist_ok=False)
    book = openpyxl.load_workbook(source, read_only=True, data_only=True)
    sheets = {
        name: table(book, name) for name in ["Table S1", "Table S2", "Table S6", "Table S12", "Table S14", "Table S17"]
    }
    book.close()
    samples, inventory, comparisons, quality = [sheets[n] for n in ["Table S1", "Table S2", "Table S6", "Table S17"]]
    if not (len(inventory) == 3284 and len(comparisons) == 3058 and len(samples) == 18 and len(quality) == 239):
        raise ValueError("Unexpected row counts in Nix tables S1, S2, S6 or S17")
    for name in ["Table S2", "Table S6", "Table S12", "Table S14", "Table S17"]:
        keys = [r["protein_group"] for r in sheets[name]]
        if not (len(keys) == len(set(keys))):
            raise ValueError(name + ': duplicate protein groups')
    if not (len({s["sample"] for s in samples}) == 18):
        raise ValueError("Expected 18 distinct Nix samples")
    if not (Counter((s["growth_light"], s["extract"]) for s in samples) == Counter(
        {(light, cell): 3 for light in DATASETS for cell in ["M", "BS", "WL"]}
    )):
        raise ValueError("Each Nix irradiance and extract combination requires three preparations")
    master = {r["protein_group"]: r for r in inventory}
    contrasts = {r["protein_group"]: r for r in comparisons}
    qc = {r["protein_group"]: r for r in quality}
    if not (set(contrasts) <= master.keys() and set(qc) <= master.keys()):
        raise ValueError("An S6 contrast or S17 QC entry refers to an unknown S2 group")
    genes = {r["gene_id"]: r for r in pq.read_table(base / "genes.parquet").to_pylist()}
    accession_map = defaultdict(set)
    for alias in pq.read_table(base / "aliases.parquet").to_pylist():
        if alias["method"] in {"protein_accession", "versioned_chloroplast_reference"}:
            g = genes[alias["gene_id"]]
            if g["species"] == "Sv":
                accession_map[alias["alias"]].add(g["gene_id"])
    schema = pq.read_schema(base / "observations/nix2026_cl/part.parquet")
    observations, links, features, audit, measurements, aggregates = [], [], [], [], [], []
    source_mean_checks = 0
    for protein, record in master.items():
        group_hash = hashlib.sha256(protein.encode()).hexdigest()[:24]
        feature = VERSION + ":" + group_hash
        assigned = set()
        raw_loci = re.split(r"[;,\s]+", record["gene_locus"] or "")
        for locus in raw_loci:
            gid = canonical(locus)
            if gid in genes and genes[gid]["species"] == "Sv":
                assigned.add(gid)
        for accession in protein.split(";"):
            assigned.update(accession_map.get(accession, set()))
        tier = str(qc[protein]["QC_tier"]).split(":")[0] if protein in qc else None
        if not (record["peptide_QC_flag"] == (qc[protein]["QC_tier"] if protein in qc else None)):
            raise ValueError(f"{protein}: S2 and S17 peptide-quality classifications disagree")
        audit.append(
            dict(
                feature_id=feature,
                protein_group=protein,
                gene_ids=sorted(assigned),
                mapping_status="exact_source_reference" if assigned else "unmapped_source_feature",
                source_gene_locus=record["gene_locus"],
                source_row=record["_excel_row"],
                qc_tier=tier,
            )
        )
        features.append(
            dict(
                feature_id=feature,
                protein_group=protein,
                gene_locus=record["gene_locus"],
                name=record["name"],
                protein_name=record["protein_name"],
                qc_tier=tier,
                source_row=record["_excel_row"],
                source_sha256=digest,
            )
        )
        c = contrasts.get(protein)
        for light, ds in DATASETS.items():
            values = {}
            for cell in ["M", "BS", "WL"]:
                numbers = [record[f"riBAQ_ppm_{light}-{cell}-{i}"] for i in [1, 2, 3]]
                mean, se, n = mean_se(numbers)
                original = record[f"mean_riBAQ_ppm_{light}_{cell}"]
                if not ((mean is None and original is None) or (
                    mean is not None
                    and original is not None
                    and math.isclose(mean, original, rel_tol=1e-10, abs_tol=1e-8)
                )):
                    raise ValueError(f"{protein} {light} {cell}: calculated mean {mean!r} differs from S2 mean {original!r}")
                source_mean_checks += 1
                values[cell] = (original, se, n)
                aggregates.append(
                    dict(
                        feature_id=feature,
                        growth_light=light,
                        cell_type=cell,
                        mean=original,
                        se=se,
                        n_quantified=n,
                        uncertainty_origin="derived_sample_SD_over_sqrt_n",
                        source_row=record["_excel_row"],
                        source_sha256=digest,
                    )
                )
                for plant, v in enumerate(numbers, 1):
                    sample = f"{light}-{cell}-{plant}"
                    measurements.append(
                        dict(
                            measurement_id=f"{feature}:{sample}",
                            feature_id=feature,
                            protein_group=protein,
                            sample_id=sample,
                            growth_light=light,
                            cell_type=cell,
                            plant_id=f"{light} plant {plant}",
                            value=v,
                            unit="riBAQ ppm",
                            status="quantified" if v is not None else "not_quantified",
                            source_sheet="Table S2",
                            source_row=record["_excel_row"],
                            source_column=f"riBAQ_ppm_{sample}",
                            source_sha256=digest,
                        )
                    )
            tested = c[f"log2_M_BS_{light}"] if c else None
            descriptive = c[f"log2_M_BS_untested_{light}"] if c else None
            p = c[f"P_{light}"] if c else None
            q = c[f"q_{light}"] if c else None
            pairs = c[f"n_pairs_{light}"] if c else None
            for v in [p, q]:
                if not (v is None or (isinstance(v, (int, float)) and math.isfinite(v) and 0 <= v <= 1)):
                    raise ValueError(f"{protein} {light}: invalid differential-abundance probability {v!r}")
            if tested is not None:
                if not (pairs is not None and pairs >= 2 and p is not None and q is not None):
                    raise ValueError(f"{protein} {light}: tested effect requires at least two pairs and both probabilities")
            effect = -tested if tested is not None else -descriptive if descriptive is not None else None
            modeled = tested is not None
            for cell in ["M", "BS"]:
                if c:
                    if not (c[f"mean_riBAQ_ppm_{cell}_{light}"] == values[cell][0]):
                        raise ValueError(f"{protein} {light} {cell}: S6 and S2 mean riBAQ disagree")
            provenance = dict(
                source_sha256=digest,
                source_sheet="Table S6" if c else "Table S2",
                source_row=c["_excel_row"] if c else record["_excel_row"],
                inventory_row=record["_excel_row"],
                protein_group=protein,
                growth_light=light,
                gene_locus=record["gene_locus"],
                qc_tier=tier,
                peptide_QC_flag=record["peptide_QC_flag"],
                source_class=c[f"class_{light}"] if c else "not listed for M/BS comparison",
                n_pairs=pairs,
                n_quantified_m=values["M"][2],
                n_quantified_bs=values["BS"][2],
                n_detected_m=c[f"n_plants_detected_M_{light}"] if c else None,
                n_detected_bs=c[f"n_plants_detected_BS_{light}"] if c else None,
                model_status="tested"
                if modeled
                else "descriptive_untested"
                if descriptive is not None
                else "not_tested",
                source_effect=tested,
                source_descriptive_effect=descriptive,
            )
            row = {f.name: None for f in schema}
            oid = f"{ds}:{group_hash}"
            row.update(
                observation_id=oid,
                dataset_id=ds,
                species="Sv",
                feature_id=feature,
                cluster="",
                m=values["M"][0],
                bs=values["BS"][0],
                m_se=values["M"][1],
                bs_se=values["BS"][1],
                effect=effect,
                p=p,
                q=q,
                metric="riBAQ ppm; source log2(BS/M)",
                n_m=values["M"][2],
                n_bs=values["BS"][2],
                sample_unit="quantified_biological_plants",
                sample_design=f"{light}; three paired M/BS plants; ME034V-1; source means over quantified plants",
                significance=("significant" if q <= 0.05 else "not_significant") if modeled else "not_tested",
                effect_origin="source_paired_moderated_t_TMM"
                if modeled
                else "source_descriptive_untested"
                if descriptive is not None
                else "unavailable",
                effect_semantics="direct",
                clipped=False,
                sign_flipped=effect is not None,
                status="observed" if values["M"][0] is not None or values["BS"][0] is not None else "missing",
                detail=(
                    f"Supplied Nix S-Trap workbook v1; {light}; riBAQ ppm. Source M/BS effect negated once. "
                    "Tested ratios use TMM-normalised riBAQ; untested descriptive ratios do not. "
                    "Abundance SE is derived from quantified biological plants (SD/sqrt(n)); n<2 gives no SE. "
                    f"Source class: {provenance['source_class']}; QC: {tier or 'unflagged'}. "
                    "Identification q is not the differential-abundance q. Missing values do not establish absence."
                ),
                source_file="Supplementary_Tables_S1-S17.xlsx",
                source_row=provenance["source_row"],
                source_json=json.dumps(provenance, ensure_ascii=False),
                summary_eligible=modeled and tier != "T1",
            )
            observations.append(row)
            for gid in sorted(assigned):
                links.append(dict(observation_id=oid, gene_id=gid, method="exact_workbook_reference"))
    pq.write_table(
        pa.Table.from_pylist(observations, schema=schema), output / "observations.parquet", compression="zstd"
    )
    for name, records in [
        ("links", links),
        ("features", features),
        ("mapping_audit", audit),
        ("sample_measurements", measurements),
        ("aggregates", aggregates),
        ("samples", samples),
    ]:
        write(output / (name + ".parquet"), records)
    for name in ["Table S12", "Table S14", "Table S17"]:
        write(output / (name.replace(" ", "_") + ".parquet"), sheets[name])
    old = {
        json.loads(r["source_json"])["prot"]
        for r in pq.read_table(base / "observations/nix2026_cl/part.parquet").to_pylist()
    }
    report = dict(
        source_sha256=digest,
        source_groups=len(master),
        comparison_groups=len(contrasts),
        observations=len(observations),
        raw_sample_slots=len(measurements),
        samples=len(samples),
        mean_checks=source_mean_checks,
        mapping_status=dict(Counter(r["mapping_status"] for r in audit)),
        qc=dict(Counter(r["qc_tier"] or "unflagged" for r in audit)),
        exact_old_group_overlap=len(old & master.keys()),
        old_only_keys=sorted(old - master.keys()),
        new_only_keys=sorted(master.keys() - old),
    )
    (output / "receipt.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def dataset_rows(digest):
    return [
        dict(
            dataset_id=ds,
            label=f"Nix supplementary riBAQ · {light} ({300 if light == 'ML' else 600} µmol m⁻² s⁻¹)",
            species="Sv",
            assay="Protein",
            metric="riBAQ ppm",
            abundance_unit="riBAQ ppm",
            light_regime=light,
            growth_light=light,
            growth_ppfd=300 if light == "ML" else 600,
            publication_status="user_supplied",
            source_authorization="user_requested_workbook_replacement",
            source_sha256=digest,
            citation=CITATION,
            reference=CITATION,
            citation_doi=None,
            citation_url=None,
            source_authority="User-supplied Supplementary Tables S1–S17; publication/version unverified",
            source_version=VERSION,
            processing_version=VERSION,
            experiment_family=STUDY,
            sample_design=f"{light} M/BS; three matched plants; ME034V-1",
            test_rule="Source paired moderated t-test; Storey q <= 0.05; no fold-change threshold; M/BS negated once",
            default_selected=True,
        )
        for light, ds in DATASETS.items()
    ]
