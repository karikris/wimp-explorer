"""Release-scoped observation and measurement downloads for the Python API."""

import csv
import io
import json

from fastapi import HTTPException
from fastapi.responses import Response

from .service import EFFECT_COLUMN, export_semantics

COMPACT_FIELDS = (
    "release_id", "observation_id", "dataset_id", "gene_ids", "species", "light_regime", "m", "m_se",
    "bs", "bs_se", "effect", EFFECT_COLUMN, "effect_semantics", "q_value", "significance",
    "abundance_unit", "effect_origin", "status", "reference",
)
FULL_FIELDS = (
    "release_id", "requested_genes", "summary_for", "observation_id", "dataset_id", "species", "gene_ids",
    "mapping_methods", "feature_id", "cluster", "m", "m_se", "bs", "bs_se", "effect", EFFECT_COLUMN,
    "effect_semantics", "effect_origin", "sign_flipped", "clipped", "status", "significance", "p", "q",
    "metric", "sample_design", "n_m", "n_bs", "sample_unit", "source_file", "source_row", "source_json",
    "detail", "light_regime", "reference",
)


def csv_response(rows, fields, filename, provenance):
    output = io.StringIO()
    writer = csv.writer(output)
    writer.writerow(fields)
    for row in rows:
        values = []
        for field in fields:
            value = row.get(field)
            if isinstance(value, (list, dict)):
                value = json.dumps(value, ensure_ascii=False)
            if isinstance(value, str) and (value.startswith(("\t", "\r", "\n")) or value.lstrip().startswith(("=", "+", "-", "@"))):
                value = "'" + value
            values.append(value)
        writer.writerow(values)
    return Response(output.getvalue(), media_type="text/csv",
                    headers={"X-WIMP-Selection": json.dumps(provenance, separators=(",", ":")),
                             "Content-Disposition": f'attachment; filename="{filename}"'})


def merge_selected_mappings(record, point):
    """Union selection-scoped associations without changing the individual evidence points."""
    for field in ("gene_ids", "mapping_methods"):
        if field in point:
            record[field] = sorted(set(record.get(field, ())).union(point[field]))


def _collect_observation_records(evidence, metadata):
    records = {}
    for result in evidence["results"]:
        for point in result["points"]:
            key = point["observation_id"]
            if key not in records:
                ds = metadata[point["dataset_id"]]
                records[key] = dict(
                    point, requested_genes=[], summary_for=[], release_id=evidence["release_id"],
                    reference=ds.get("reference") or ds["label"], light_regime=ds.get("light_regime"),
                    abundance_unit=ds.get("abundance_unit") or ds.get("metric"),
                    effect_semantics=export_semantics(point), q_value=point.get("q"),
                )
            else:
                merge_selected_mappings(records[key], point)
            for route in result.get("lookup_provenance", []):
                records[key].setdefault("lookup_provenance", {})[route["selection_id"]] = route
            if result["input"] not in records[key]["requested_genes"]:
                records[key]["requested_genes"].append(result["input"])
            if point["contributes_to_summary"] and result["input"] not in records[key]["summary_for"]:
                records[key]["summary_for"].append(result["input"])
    return records


def observation_csv(evidence, datasets, columns, extra=(), filename="wimp-evidence.csv", input_order=()):
    if columns not in {"compact", "full"}:
        raise HTTPException(422, "Use compact or full columns")
    fields = list(dict.fromkeys((COMPACT_FIELDS if columns == "compact" else FULL_FIELDS) + tuple(extra)))
    records = _collect_observation_records(evidence, {d["dataset_id"]: d for d in datasets})
    if any("lookup_provenance" in r for r in evidence["results"]):
        from .assembly_lookup import export_routes
        fields = list(dict.fromkeys([
            *fields, "feature_id", "source_identifier", "requested_identifiers",
            "resolved_wimp_ids", "v5_gene_ids", "mapping_status", "lookup_provenance",
        ]))
        for r in records.values():
            r["source_identifier"] = r.get("protein_group") or r.get("source_identifier") or r["feature_id"]
            r.update(export_routes(list(r.get("lookup_provenance", {}).values()), input_order))
    provenance = evidence.get("selection_provenance")
    if provenance is None:
        ids = evidence.get("datasets")
        provenance = dict(release_id=evidence["release_id"], selection_revision=evidence.get("selection_revision"),
                          selection_mode="unknown" if ids is None else "explicit", datasets=ids)
    return csv_response(records.values(), fields, filename, provenance)
