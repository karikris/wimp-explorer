"""Capabilities depend on actual selected values and reviewed comparison identities."""

import json
import math
from collections import defaultdict

from .resources import packaged_file

registry_resource = packaged_file("visualisations.json", "config/visualisations.json")
REGISTRY = json.loads(registry_resource.read_text(encoding="utf-8"))
EVIDENCE_METADATA = json.loads(
    packaged_file("evidence-metadata.json", "config/evidence-metadata.json").read_text(encoding="utf-8")
)
VIEWS = [
    ("direct_M_BS", "Direct M/BS"),
    ("context", "Context · cell markers and cell-specific assays"),
    ("targeted", "Targeted assays"),
]


def finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def comparisons(data):
    profiles, scatter = [], []
    # Source-reviewed study/condition pairs, not inferred from arbitrary label numbers.
    conditions = {
        "borba_6h": ("Borba 2023", 6, "h"),
        "borba_10h": ("Borba 2023", 10, "h"),
        "tausta_m1cm": ("Tausta 2014", -1, "cm"),
        "tausta_p4cm": ("Tausta 2014", 4, "cm"),
        "tausta_p9cm": ("Tausta 2014", 9, "cm"),
    }
    for result in data["results"]:
        groups = defaultdict(list)
        for p in result["points"]:
            if displayable(p, "effect") and p.get("dataset_id") in conditions:
                study, x, unit = conditions[p["dataset_id"]]
                groups[(study, p["species"], p["feature_id"], unit)].append(dict(p, x=x))
        for (study, species, feature, unit), points in groups.items():
            if len({p["x"] for p in points}) >= 2:
                profiles.append(
                    dict(
                        gene=result["input"],
                        study=study,
                        species=species,
                        feature_id=feature,
                        unit=unit,
                        points=sorted(points, key=lambda p: p["x"]),
                    )
                )
        for p in result.get("translation_effects", []):
            if p.get("status") not in INVALID_STATUSES and finite(p.get("rna_effect")) and finite(p.get("ribo_effect")):
                scatter.append(dict(p, gene=result["input"]))
    return dict(profiles=profiles, scatter=scatter)


INVALID_STATUSES = {"missing", "not_detected", "censored"}


def displayable(row, field):
    return (finite(row.get(field)) and row.get("status") not in INVALID_STATUSES
            and (field != "effect" or row.get("effect_display_eligible", True)))


def region(row):
    return row.get("feature_kind") == "rna_region" or row.get("quantity_type") in {
        "small_RNA_footprint_signal",
        "long_RNA_signal",
        "small_to_long_RNA_ratio",
    }


def plot_records(plot, data, measurements, source_means=True):
    """The exact records that may contribute marks to a plot, including its prerequisites."""
    if plot == "homologs":
        return [r for r in data["results"] if r.get("status") == "resolved" and r.get("evolutionary_groups")]
    if plot in {"dots", "heatmap"}:
        return [p for r in data["results"] for p in r["points"] if displayable(p, "effect")]
    if plot == "abundance_dots":
        return [
            m
            for m in measurements
            if displayable(m, "value") and not region(m) and m.get("cell_type") in {"M", "BS"}
        ]
    return []


def plot_support(view, data, measurements, source_means=True):
    support = {}
    for plot in REGISTRY:
        if view not in plot["views"]:
            continue
        records = plot_records(plot["id"], data, measurements, source_means)
        if records:
            support[plot["id"]] = dict(
                species=sorted({r["species"] for r in records if r.get("species")}),
                observation_ids=sorted({r["observation_id"] for r in records if r.get("observation_id")}),
                measurement_ids=sorted({r["measurement_id"] for r in records if r.get("measurement_id")}),
            )
    return support


def available_plots(view, data, measurements, source_means=True):
    support = plot_support(view, data, measurements, source_means)
    return [dict(p) for p in REGISTRY if p["id"] in support]
