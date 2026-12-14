"""Python companion for the additive production PHP API and parity tests."""

import copy
import os
from pathlib import Path
from collections import defaultdict

from fastapi import APIRouter, HTTPException, Query, Request
from pydantic import BaseModel, ConfigDict, Field

from .bezrutczyk import SHEET, WORKBOOK
from .exports import csv_response, merge_selected_mappings, observation_csv
from .service import DECEMBER_POLICY, EvidenceUnavailable, EFFECT_COLUMN, EFFECT_ORIENTATION, december_summary, december_sum, display_dataset, normalized, orient_evidence, orient_effects, summary
from .visualisations import EVIDENCE_METADATA, REGISTRY, VIEWS, comparisons, displayable, plot_support

TYPES = {"RNA": "rna_seq", "Ribo": "ribo_seq", "Protein": "protein", "Marker": "single_cell_rna"}
QUANTITIES = {"RNA": "transcript_abundance", "Ribo": "ribosome_footprint_abundance", "Protein": "protein_abundance"}
MEASUREMENT_FIELDS = [
    "release_id",
    "measurement_id",
    "observation_id",
    "requested_identifiers",
    "dataset_id",
    "species",
    "gene_ids",
    "feature_id",
    "cell_type",
    "quantity_type",
    "value",
    "unit",
    "uncertainty",
    "uncertainty_type",
    "n",
    "source_reported_n",
    "n_semantics",
    "status",
    "source_file",
    "source_row",
    "reference",
]
TRANSLATION_FIELDS = [
    "release_id",
    "observation_id",
    "requested_identifiers",
    "dataset_id",
    "species",
    "gene_ids",
    "feature_id",
    "quantity_type",
    "effect",
    "effect_semantics",
    "rna_effect",
    "ribo_effect",
    "q",
    "significance",
    "test_rule",
    "source_file",
    "source_sheet",
    "source_row",
    "source_file_sha256",
    "reference",
]


class SavedSelection(BaseModel):
    release_id: str
    selection_revision: str | None = None
    selection_mode: str | None = None
    datasets: list[str] | None = Field(default=None, max_length=1000)


class DatasetSelection(BaseModel):
    datasets: list[str] | None = Field(default=None, max_length=1000)
    selection_revision: str | None = None
    replay: SavedSelection | None = None


class SelectionV2(DatasetSelection):
    identifiers: list[str] = Field(min_length=1, max_length=100)
    species: list[str] = Field(default_factory=lambda: list(EVIDENCE_METADATA["species"]), max_length=len(EVIDENCE_METADATA["species"]))
    loci: list[str] | None = Field(default=None, max_length=10000)
    related: bool = True
    release_id: str | None = None
    evidence_class: str = "direct_M_BS"
    excluded_loci: list[str] = Field(default_factory=list, max_length=10000)
    include_plant_options: bool = False
    include_context_markers: bool = False
    include_comparison_support: bool = False
    include_qc: bool = False
    source_means: bool = True


class ExportSelectionV2(SelectionV2):
    model_config = ConfigDict(extra="forbid")


def attach_plot_labels(labels, rows):
    try:
        labels.attach(rows)
    except (KeyError, ValueError, TypeError) as exc:
        raise EvidenceUnavailable("Incomplete release plot-label catalogue") from exc


def summarise_workbook_points(result):
    """Summarise the displayed observations and retain the workbook provenance."""
    eligible = [p for p in result["points"] if displayable(p, "effect")]
    single = [p for p in eligible if p["dataset_id"] == "bez"]
    result["summary"] = summary(eligible)
    ids = set(result["summary"]["observation_ids"])
    raw = {p["feature_id"]: p["source_json"] for p in result["points"] if p["dataset_id"] == "bez"}
    published = []
    for p in result["points"]:
        if p["dataset_id"] == "bez" and p["source_json"].get("Published_log2_BS_over_M") is not None:
            source = p["source_json"]
            published.append(orient_effects(dict(
                p, effect=source["Published_log2_BS_over_M"], cluster=source["Published_marker_list"],
                q=None, observation_id="workbook-published:" + p["feature_id"],
                contributes_to_summary=p["observation_id"] in ids,
            )))
    for p in result["points"]:
        p["contributes_to_summary"] = p["observation_id"] in ids
    result["local_diagnostic"] = dict(
        status="included" if single else "no_recomputed_effect",
        source_gene_ids=list(raw), source_rows=raw, published_cluster_points=published,
        source=dict(source_file=Path(WORKBOOK).name, source_sheet=SHEET, effect_column=EFFECT_COLUMN,
                    units=EFFECT_ORIENTATION, source_effect_column="log2_BS_over_M", source_units="log2(BS/M)"),
        display_policy="one_point_per_source_observation",
    )


def december_workbook_points(result):
    """Keep source observations separate and give each contributing dataset one vote."""
    eligible = [p for p in result["points"] if p.get("effect_semantics") == "direct" and displayable(p, "effect")]
    other = [p for p in eligible if p["dataset_id"] != "bez"]
    single = [p for p in eligible if p["dataset_id"] == "bez" and p["summary_eligible"]]
    result["summary"] = december_summary(eligible)
    ids = set(result["summary"]["observation_ids"])
    raw = {p["feature_id"]: p["source_json"] for p in result["points"] if p["dataset_id"] == "bez"}
    mean = december_sum(p["effect"] for p in single) / len(single) if single else None
    published = []
    for p in result["points"]:
        if p["dataset_id"] == "bez" and p["source_json"].get("Published_log2_BS_over_M") is not None:
            source = p["source_json"]
            published.append(orient_effects(dict(
                p, effect=source["Published_log2_BS_over_M"], cluster=source["Published_marker_list"],
                q=None, observation_id="workbook-published:" + p["feature_id"],
                contributes_to_summary=False,
            )))
    for p in result["points"]:
        p["contributes_to_summary"] = p["observation_id"] in ids
    baseline = december_summary(other)
    baseline_ids = set(baseline["observation_ids"])
    dataset_values = defaultdict(list)
    for p in other:
        if p["observation_id"] in baseline_ids:
            dataset_values[p["dataset_id"]].append(p["effect"])
    result["local_diagnostic"] = dict(
        status="included" if single else "no_recomputed_effect",
        baseline_summary=baseline, preview_summary=result["summary"], contribution_mean=mean,
        source_gene_ids=list(raw), source_rows=raw, published_cluster_points=published,
        baseline_dataset_values={k: december_sum(xs) / len(xs) for k, xs in dataset_values.items()},
        source=dict(source_file=Path(WORKBOOK).name, source_sheet=SHEET, effect_column=EFFECT_COLUMN,
                    units=EFFECT_ORIENTATION, source_effect_column="log2_BS_over_M", source_units="log2(BS/M)"),
        display_policy="one_point_per_source_observation",
    )


def add_measurement_loci(st, measurements):
    """Attach the measured species' full locus mapping independently of the query."""
    measurements = list(measurements)
    ids = sorted({m["observation_id"] for m in measurements})
    if not ids:
        return
    annotation_index = st.manifest.get("annotation_index", 0)
    labels = ", g.display_label, g.display_label_source" if annotation_index >= 2 else ""
    protein_ids = {m["observation_id"] for m in measurements
                   if m.get("quantity_type") == "protein_abundance" or m.get("dataset_type") == "protein"}
    if protein_ids and annotation_index >= 3:
        labels += ", g.symbol"
    rows = st.query(
        f"""SELECT DISTINCT l.observation_id, g.species, g.gene_id, to_json(g)->>'compartment' AS compartment{labels}
            FROM links l JOIN genes g USING(gene_id)
            WHERE l.observation_id IN (SELECT unnest(?)) ORDER BY l.observation_id, g.gene_id""",  # noqa: S608 -- fixed projection fragments, selected observation IDs are bound
        [ids],
    )
    source = defaultdict(list)
    for row in rows:
        key = row.pop("observation_id"), row.pop("species")
        if key[0] not in protein_ids:
            row.pop("symbol", None)
        if row.get("compartment") is None:
            row.pop("compartment", None)
        source[key].append(row)
    for m in measurements:
        m["source_loci"] = source[(m["observation_id"], m["species"])]


def restrict_point_links(st, results, selection):
    if selection.loci is None and not selection.excluded_loci:
        return
    included = set(selection.loci) if selection.loci is not None else None
    excluded = set(selection.excluded_loci)
    partial = defaultdict(list)
    for result in results:
        for point in result["points"]:
            genes = [g for g in point["gene_ids"] if g not in excluded and (included is None or g in included)]
            if genes != point["gene_ids"]:
                point["gene_ids"] = genes
                if genes and len(point["mapping_methods"]) > 1:
                    partial[point["observation_id"]].append(point)
    if partial:
        methods = defaultdict(set)
        for row in st.query("SELECT observation_id,gene_id,method FROM links WHERE observation_id IN (SELECT unnest(?))",
                            [list(partial)]):
            methods[row["observation_id"], row["gene_id"]].add(row["method"])
        for oid, points in partial.items():
            for point in points:
                point["mapping_methods"] = sorted({m for g in point["gene_ids"] for m in methods[oid, g]})


def add_gene_names(st, data):
    gene_ids = sorted({g["gene_id"] for r in data["results"] for g in r.get("genes", [])})
    names = defaultdict(list)
    if gene_ids:
        for row in st.query(
            "SELECT DISTINCT gene_id,alias FROM aliases WHERE method='curated_symbol' AND gene_id IN (SELECT unnest(?)) ORDER BY gene_id,alias",
            [gene_ids],
        ):
            if normalized(row['alias']) not in st.manifest.get('curated_name_review', {}):
                names[row["gene_id"]].append(row["alias"])
    for result in data["results"]:
        for gene in result.get("genes", []):
            gene["names"] = names[gene["gene_id"]]


def bundle(st, base, selection, view, *, family_bundle=False):
    base = copy.deepcopy(base)
    add_gene_names(st, base)
    restrict_point_links(st, base["results"], selection)
    return view_bundle(st, base, selection, view, copy_base=False, family_bundle=family_bundle)


def view_bundle(st, base, selection, view, *, copy_base=True, options_only=False, family_bundle=False):
    data = orient_evidence(copy.deepcopy(base) if copy_base else base)
    data.update(schema_version=2, evidence_class=view)
    datasets = {d["dataset_id"]: d for d in st.datasets}
    ids = {p["feature_id"] for r in base["results"] for p in r["points"] if p["dataset_id"] == "chote_ribo"}
    translations = {}
    if ids and view == "direct_M_BS" and (st.path / "translation_effects.parquet").exists():
        import pyarrow.parquet as pq

        translations = {
            r["feature_id"]: orient_effects(r)
            for r in pq.read_table(st.path / "translation_effects.parquet").to_pylist()
            if r["feature_id"] in ids
        }
    measurements = {}
    for r in data["results"]:
        if "relationships" in r:
            r["relationships"].sort(key=lambda x: (x["gene_id"], x["related_gene_id"], x["group_id"]))

        def keep(p):
            evidence = "context" if datasets[p["dataset_id"]]["assay"] == "Marker" else "direct_M_BS"
            return (
                (
                    evidence == view
                    or (
                        view == "direct_M_BS"
                        and selection.include_context_markers
                        and p["effect_semantics"] == "marker"
                    )
                )
                and p["species"] in selection.species
                and bool(p["gene_ids"])
            )

        r["points"] = [p for p in r["points"] if keep(p)]
        r.update(summary=dict(n=0, mean=None, se=None, observation_ids=[]), translation_effects=[])
        for p in r["points"]:
            d = datasets[p["dataset_id"]]
            p.update(
                contributes_to_summary=False,
                evidence_class="context" if d["assay"] == "Marker" else "direct_M_BS",
                dataset_type=d.get("dataset_type") or TYPES[d["assay"]],
                effect_display_eligible=p.get("effect") is not None and (p.get("qc_tier") != "T1" or selection.include_qc),
            )
            if p["dataset_id"] == "chote_ribo" and p["feature_id"] in translations:
                r["translation_effects"].append(
                    dict(
                        p,
                        **{
                            **translations[p["feature_id"]],
                            "observation_id": p["observation_id"] + ":TE",
                            "effect_origin": "native_XTAIL_model",
                            "detail": "Native XTAIL translation efficiency, displayed as log2(BS/M TE).",
                        },
                    )
                )
            if view != "direct_M_BS" or p["effect_semantics"] == "marker":
                continue
            for cell, field in [("M", "m"), ("BS", "bs")]:
                mid = p["observation_id"] + ":" + cell
                if mid not in measurements:
                    se = p[field + "_se"]
                    measurements[mid] = dict(
                        measurement_id=mid,
                        aggregate_id=mid,
                        observation_id=p["observation_id"],
                        dataset_id=p["dataset_id"],
                        species=p["species"],
                        feature_id=p["feature_id"],
                        source_identifier=p["feature_id"],
                        description="",
                        value=p[field],
                        uncertainty=se,
                        uncertainty_type="unavailable" if se is None else "SE",
                        n=None,
                        source_reported_n=p["n_" + field],
                        n_semantics=p["sample_unit"],
                        unit=d["metric"],
                        quantity_type=QUANTITIES[d["assay"]],
                        cell_type=cell,
                        condition=d.get("light_regime") or "",
                        material_id=p["dataset_id"],
                        sample_id=None,
                        tissue="",
                        status="missing" if p[field] is None else p["status"],
                        gene_ids=p["gene_ids"],
                        mapping_methods=p["mapping_methods"],
                        source_file=p["source_file"],
                        source_row=p["source_row"],
                        citation=d.get("reference") or d.get("citation") or d["label"],
                        reference=d.get("reference") or d.get("citation") or d["label"],
                        detail=p["detail"]
                        + "; "
                        + p["sample_design"]
                        + "; source aggregate, not an individual sample",
                        requested_identifiers=[],
                    )
                    if p["dataset_id"].startswith("nix2026_ribaq_"):
                        measurements[mid].update(
                            source_identifier=p["protein_group"], n=p["n_" + field],
                            uncertainty_origin="derived_sample_SD_over_sqrt_n", source_sheet="Table S2",
                            source_row=p["inventory_row"], source_detection_n=p["n_detected_" + field],
                            n_pairs=p["n_pairs"], source_sha256=p["source_sha256"], qc_tier=p["qc_tier"],
                            model_status=p["model_status"], growth_light=p["growth_light"],
                        )
                else:
                    merge_selected_mappings(measurements[mid], p)
                if r["input"] not in measurements[mid]["requested_identifiers"]:
                    measurements[mid]["requested_identifiers"].append(r["input"])
                if "lookup_provenance" in r:
                    measurements[mid].setdefault("lookup_provenance",{}).update({x["selection_id"]:x for x in r["lookup_provenance"]})
        if view == "direct_M_BS" and not family_bundle:
            if r.get("evidence_policy")=="december-8020":
                december_workbook_points(r)
            else:
                summarise_workbook_points(r)
    from .assembly_lookup import export_routes
    for m in measurements.values():
        if "lookup_provenance" in m:
            m.update(export_routes(list(m["lookup_provenance"].values()), selection.identifiers))
    if not options_only and len(measurements) > 20000:
        raise HTTPException(422, "More than 20000 measurements; narrow the selection")
    add_measurement_loci(st, measurements.values())
    if not family_bundle:
        data["comparisons"] = comparisons(data)
    return dict(evidence=data, measurements=list(measurements.values()))


def comparison_support(st, seeds):
    from .annotation_search import similar_gene_matches
    hits = similar_gene_matches(st.annotation_db_path(), seeds) if seeds else []
    families = sorted({row["orthogroup_id"] for row in hits if row["orthogroup_id"]})
    members = st.query("""SELECT gene_id,genes.species,split_part(group_id, ':', -1) AS orthogroup_id
                          FROM evolution_members JOIN genes USING(gene_id) WHERE split_part(group_id, ':', -1)
                          IN (SELECT unnest(?)) ORDER BY gene_id""", [families]) if families else []
    anchors = {}
    for member in members:
        anchors.setdefault((member["orthogroup_id"], member["species"]), member.copy())
    ids = sorted({r["gene_id"] for r in [*members, *hits]})
    coverage = defaultdict(list)
    if ids:
        rows = st.query("""SELECT DISTINCT l.gene_id,o.dataset_id,o.species,o.observation_id,o.effect,o.m,o.bs,o.status,
                           o.effect_semantics,to_json(o)->>'qc_tier' AS tier,o.source_json FROM links l
                           JOIN observations o USING(observation_id) WHERE l.gene_id IN (SELECT unnest(?))
                           AND o.dataset_id IN (SELECT unnest(?)) ORDER BY o.dataset_id,o.observation_id""", [ids, st.public_dataset_ids])
        from .visualisations import displayable
        import json
        datasets = {d["dataset_id"]: d for d in st.datasets}
        for row in rows:
            dataset = datasets[row["dataset_id"]]
            if (dataset.get("evidence_class") or ("direct_M_BS" if dataset["assay"] != "Marker" else "context")) != "direct_M_BS":
                continue
            tier = row["tier"]
            if not tier and row["dataset_id"].startswith("nix2026_ribaq_"):
                tier = json.loads(row["source_json"]).get("qc_tier")
            mask = int(tier != "T1" and displayable(row, "effect"))
            if row["effect_semantics"] != "marker":
                mask |= 2*int(displayable(row, "m")) + 4*int(displayable(row, "bs"))
            if mask:
                coverage[row["gene_id"]].append([row["dataset_id"], row["species"], row["observation_id"], mask])
    anchor_rows = list(anchors.values())
    if st.plot_labels:
        attach_plot_labels(st.plot_labels, anchor_rows)
        attach_plot_labels(st.plot_labels, hits)
    hit_ids = {r["gene_id"] for r in hits}
    return dict(comparison_hits=[dict(r, coverage=coverage[r["gene_id"]]) for r in hits],
                comparison_family_members=[dict(r, coverage=coverage[r["gene_id"]]) for r in members
                                           if r["gene_id"] not in hit_ids and coverage[r["gene_id"]]],
                comparison_family_anchors=anchor_rows)


def _release_metadata_response(st):
    names = EVIDENCE_METADATA["species"]
    counts = st.query("SELECT species, count(*) AS gene_count FROM genes GROUP BY species ORDER BY species")
    return dict(
        st.manifest,
        **({"contributor_policy_revision": DECEMBER_POLICY["revision"]}
           if st.manifest.get("evidence_policy") == "december-8020" else {}),
        **({"plot_label_revision": st.plot_labels.revision} if st.plot_labels else {}),
        effect_orientation=EFFECT_ORIENTATION,
        datasets=[
            dict(
                display_dataset(d),
                dataset_type=d.get("dataset_type") or TYPES[d["assay"]],
                evidence_class="context" if d["assay"] == "Marker" else "direct_M_BS",
            )
            for d in sorted(st.datasets, key=lambda row: row["dataset_id"])
        ],
        species=[
            dict(**row, name=names.get(row["species"], row["species"]), common_name="", core=True, reference_only=False, evolutionary_group=None)
            for row in counts
        ],
        service_features=dict(
            prepared_query=bool(st.manifest.get("prepared_reference")),
            homolog_workspace=bool(st.manifest.get("relationship_contract"))
            and (Path(os.environ.get("WIMP_HOMOLOGY_ROOT", st.path / "homology")) / "cohort.json").is_file(),
        ),
        plot_registry=REGISTRY,
        dataset_groups=[
            dict(group_id=k, label=v)
            for k, v in [
                ("rna_seq", "Transcript expression"),
                ("ribo_seq", "Ribosome profiling"),
                ("protein", "Protein abundance"),
                ("single_cell_rna", "Single-cell RNA"),
            ]
        ],
    )


def _annotation_review_response(st, gene, species, annotation_source, flag, offset):
    import json
    import sqlite3
    from contextlib import closing
    from .annotation_catalogue import FLAGS

    if st.manifest.get("annotation_index", 0) < 2:
        raise HTTPException(404, "Annotation catalogue unavailable")
    where, params = [], []
    for col, val in [("v.gene_id", gene), ("species", species), ("display_label_source", annotation_source)]:
        if val:
            where.append(col + "=?")
            params.append(val)
    filters = {
        "review": "json_array_length(annotation_review_flags)>0",
        "clear": "json_array_length(annotation_review_flags)=0",
        "untested": "annotation_review_flags IS NULL",
        "missing": "display_label IS NULL",
    }
    if flag in FLAGS:
        where.append("EXISTS(SELECT 1 FROM json_each(annotation_review_flags) WHERE value=?)")
        params.append(flag)
    elif flag in filters:
        where.append(filters[flag])
    elif flag:
        raise HTTPException(422, "Unknown annotation review flag")
    with closing(sqlite3.connect(f"file:{st.annotation_db_path()}?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        sql = "SELECT v.*,g.species FROM ann_values v JOIN ann_gene g USING(gene_id)"
        clause = " WHERE " + " AND ".join(where) if where else ""
        rows = [dict(r) for r in db.execute(sql + clause + " ORDER BY v.gene_id LIMIT 51 OFFSET ?", [*params, offset])]
    for r in rows:
        for k in ("annotation_review_flags", "comparisons_evaluated"):
            if r[k] is not None:
                r[k] = json.loads(r[k])
    return dict(release_id=st.manifest["release_id"], rows=rows[:50], more=len(rows) > 50)


def _legacy_search_response(st, q, limit):
    q = normalized(q)
    if len(q) < 2:
        return dict(release_id=st.manifest["release_id"], matches=[])
    words = q.split()
    rows = st.query(
        """SELECT g.gene_id,g.species,coalesce(g.description,'') description,coalesce(list(DISTINCT a.alias ORDER BY a.alias) FILTER(WHERE a.method='curated_symbol'),[]) names FROM genes g LEFT JOIN aliases a USING(gene_id) GROUP BY ALL"""
    )
    reviewed = st.manifest.get("curated_name_review", {})
    for row in rows:
        row["names"] = [n for n in row["names"] if normalized(n) not in reviewed]

    def matches(r):
        return (
            q in normalized(r["gene_id"])
            or any(q in normalized(n) for n in r["names"])
            or all(w in normalized(r["description"]) for w in words)
        )

    def rank(r):
        return (
            0 if q in [normalized(n) for n in r["names"]]
            else 1 if normalized(r["gene_id"]) == q
            else 2 if normalized(r["gene_id"]).startswith(q)
            else 3,
            r["species"],
            r["gene_id"],
        )

    return dict(release_id=st.manifest["release_id"], matches=sorted(filter(matches, rows), key=rank)[:limit])


def _query_response(st, base, s):
    b = bundle(st, base, s, "direct_M_BS", family_bundle=True)
    b["selection_provenance"] = base["selection_provenance"]
    if st.manifest.get("evidence_policy") == "december-8020":
        b["contributor_policy_revision"] = DECEMBER_POLICY["revision"]
    if st.plot_labels:
        b["plot_label_revision"] = st.plot_labels.revision
        for m in b["measurements"]:
            attach_plot_labels(st.plot_labels, m["source_loci"])
    for row in b["evidence"]["results"]:
        if st.plot_labels:
            attach_plot_labels(st.plot_labels, row["genes"])
        for g in row["genes"]:
            g.pop("relationship_by_seed", None)
        for key in ("relationships", "typed_relationships"):
            row.pop(key, None)
    if (
        s.include_comparison_support
        and s.related
        and st.manifest.get("annotation_index", 0) >= 3
        and st.manifest.get("relationship_contract")
    ):
        seeds = sorted({g for r in base["results"] for g in r.get("seed_genes", [])})
        b.update(comparison_support(st, seeds))
    return b


def _attach_availability_labels(labels, chosen_bundle, options):
    chosen_bundle["plot_label_revision"] = labels.revision
    try:
        for result in chosen_bundle["evidence"]["results"]:
            labels.attach(result["genes"])
        for measurement in chosen_bundle["measurements"]:
            labels.attach(measurement["source_loci"])
        for option in options:
            labels.attach(option["genes"])
    except (KeyError, ValueError, TypeError) as exc:
        raise EvidenceUnavailable("Incomplete release plot-label catalogue") from exc


def _available_views_response(st, s, evidence_for):
    broad = s.model_copy(update=dict(species=list(EVIDENCE_METADATA["species"]), loci=None, excluded_loci=[]))
    base = evidence_for(broad, limit_selection=s) if s.include_plant_options else evidence_for(s)
    add_gene_names(st, base)
    filtered = base
    if s.loci is not None or s.excluded_loci:
        filtered = copy.deepcopy(base)
        restrict_point_links(st, filtered["results"], s)
    same_scope = filtered is base and set(s.species) == set(broad.species)
    views, options, bundles, supports = [], [], {}, {}
    for view, label in VIEWS:
        b = view_bundle(st, filtered, s, view)
        sup = plot_support(view, b["evidence"], b["measurements"])
        plots = [p for p in REGISTRY if p["id"] in sup]
        if plots:
            views.append(dict(id=view, label=label, plots=plots))
        bundles[view], supports[view] = b, sup
        if s.include_plant_options:
            full = b if same_scope else view_bundle(st, base, broad, view, options_only=True)
            fs = sup if same_scope else plot_support(view, full["evidence"], full["measurements"])
            options.append(
                dict(
                    id=view,
                    label=label,
                    plots=[dict(p, species=fs[p["id"]]["species"]) for p in REGISTRY if p["id"] in fs],
                    genes=[dict(g, query=r["input"]) for r in full["evidence"]["results"] for g in r["genes"]],
                )
            )
    chosen = s.evidence_class
    if not supports[chosen] and not any(v["id"] == chosen and v["plots"] for v in options) and views:
        chosen = views[0]["id"]
    if st.manifest.get("evidence_policy") == "december-8020":
        bundles[chosen]["contributor_policy_revision"] = DECEMBER_POLICY["revision"]
    if st.plot_labels:
        _attach_availability_labels(st.plot_labels, bundles[chosen], options)
    return dict(
        release_id=st.manifest["release_id"],
        selection_provenance=base["selection_provenance"],
        views=views,
        plant_options=options,
        selected_view=chosen,
        plot_support=supports[chosen],
        **bundles[chosen],
    )


def _translation_export_rows(evidence, identifiers):
    unique = {}
    for r in evidence["results"]:
        for p in r["translation_effects"]:
            key = p["observation_id"]
            if key not in unique:
                unique[key] = dict(p, requested_identifiers=[])
            else:
                merge_selected_mappings(unique[key], p)
            row = unique[key]
            if r["input"] not in row["requested_identifiers"]:
                row["requested_identifiers"].append(r["input"])
            for route in r.get("lookup_provenance", []):
                row.setdefault("lookup_provenance", {})[route["selection_id"]] = route
    from .assembly_lookup import export_routes
    rows = list(unique.values())
    for row in rows:
        if "lookup_provenance" in row:
            row.update(export_routes(list(row["lookup_provenance"].values()), identifiers))
    return rows


def _export_response(release, b, s, kind, columns):
    if kind == "observations":
        extra = ("protein_group", "growth_light", "qc_tier", "source_class", "model_status", "n_pairs", "n_m",
                 "n_bs", "n_detected_m", "n_detected_bs", "inventory_row", "source_sheet", "source_row", "source_sha256")
        return observation_csv(b["evidence"], release.datasets, columns, extra, "wimp-evidence.csv", s.identifiers)
    rows = _translation_export_rows(b["evidence"], s.identifiers) if kind == "translation" else b["measurements"]
    fields = list(MEASUREMENT_FIELDS if kind == "measurements" else TRANSLATION_FIELDS)
    if kind == "translation":
        fields.insert(fields.index("effect") + 1, EFFECT_COLUMN)
    fields = list(dict.fromkeys(fields + ["growth_light", "qc_tier", "model_status", "uncertainty_origin",
                                           "source_sheet", "source_row", "source_detection_n", "n_pairs", "source_sha256"]))
    if release.manifest.get("annotation_index", 0) >= 2:
        fields = list(dict.fromkeys(fields + ["requested_identifiers", "resolved_wimp_ids", "v5_gene_ids", "mapping_status", "lookup_provenance"]))
    datasets = {d["dataset_id"]: d for d in release.datasets}
    for row in rows:
        d = datasets[row["dataset_id"]]
        row.update(release_id=release.manifest["release_id"], reference=d.get("reference") or d.get("citation") or d["label"])
    return csv_response(rows, fields, f"wimp-{kind}.csv", b["evidence"]["selection_provenance"])


def _validate_selection_v2(validate_selection, s):
    validate_selection(s)
    if s.evidence_class not in {v for v, _ in VIEWS}:
        raise HTTPException(422, "Unknown evidence class")
    if any(len(x) > 800 for x in s.excluded_loci):
        raise HTTPException(422, "Invalid excluded loci")


def _relationships_response(st, gene_id, release_id):
    if release_id is not None and release_id != st.manifest["release_id"]:
        raise HTTPException(409, "Release changed")
    if not st.manifest.get("relationship_contract"):
        raise HTTPException(404, "Evolutionary contract unavailable")
    return dict(
        release_id=st.manifest["release_id"],
        contract=st.manifest["relationship_contract"],
        **st.relationship_context([gene_id]),
    )


def _similar_genes_response(st, identifiers):
    from .annotation_search import similar_gene_matches
    if st.manifest.get("annotation_index", 0) < 3 or not st.manifest.get("relationship_contract"):
        raise HTTPException(404, "Annotation comparison unavailable for this release")
    return dict(release_id=st.manifest["release_id"], matches=similar_gene_matches(st.annotation_db_path(), identifiers))


def _search_response(st, q, release_id, limit):
    if release_id is not None and release_id != st.manifest["release_id"]:
        raise HTTPException(409, "Gene search release changed; refresh")
    if st.manifest.get("annotation_index"):
        from .annotation_search import search_release
        return dict(release_id=st.manifest["release_id"], matches=search_release(st.annotation_db_path(), q, limit))
    return _legacy_search_response(st, q, limit)


def _alignment_response(st, group_id, gene, release_id, plot_labels):
    from .homology import FamilyFrames
    if release_id != st.manifest["release_id"]:
        raise HTTPException(409, "Select the current release to load this alignment")
    if group_id is None and not gene:
        raise HTTPException(422, "Select a family or locus")
    with st.request_connection():
        return FamilyFrames(st).family(gene, group_id).alignment(plot_labels)


def _family_response(st, gene, plants, group, offset, start, width, release_id):
    from .homology import FamilyFrames
    if release_id is not None and release_id != st.manifest["release_id"]:
        raise HTTPException(409, "Release changed; refresh")
    with st.request_connection():
        archive = FamilyFrames(st)
        fam = archive.family_for_gene(gene, fallback_group=group)
        return fam.page(gene, list(dict.fromkeys(plants.split(","))) if plants else [], offset, start, width)


def _export_request(st, selected, s, request, kind, columns):
    if set(request.query_params) - {"kind", "columns"}:
        raise HTTPException(422, "Unknown export option")
    if kind not in {"observations", "measurements", "translation"}:
        raise HTTPException(422, "Invalid export kind")
    return _export_response(st, selected(s), s, kind, columns)


def router(current, validate_selection, evidence_for):
    api = APIRouter(prefix="/api/v2")

    def selected(s):
        _validate_selection_v2(validate_selection, s)
        st = current()
        with st.request_connection():
            return bundle(st, evidence_for(s), s, s.evidence_class)

    @api.get('/relationships')
    def relationships(gene_id: str = Query(min_length=1, max_length=200), release_id: str | None = None):
        return _relationships_response(current(), gene_id, release_id)

    @api.post("/gene-ids")
    def gene_ids(s: SelectionV2):
        st = validate_selection(s)
        return dict(release_id=st.manifest["release_id"], gene_ids=st.known_gene_ids(s.identifiers))

    @api.post("/similar-genes")
    def similar_genes(s: SelectionV2):
        return _similar_genes_response(validate_selection(s), s.identifiers)

    @api.get("/release")
    def metadata():
        return _release_metadata_response(current())

    @api.get("/annotation-review")
    def annotation_review(gene: str = "", species: str = "", annotation_source: str = "", flag: str = "", offset: int = Query(0, ge=0, le=1000000)):
        return _annotation_review_response(current(), gene, species, annotation_source, flag, offset)

    @api.get("/search")
    def search(
        q: str = Query(min_length=2, max_length=200),
        release_id: str | None = None,
        limit: int = Query(default=12, ge=1, le=50),
    ):
        return _search_response(current(), q, release_id, limit)

    @api.get("/homology/alignment")
    def alignment(
        group_id: str | None = None,
        gene: str | None = Query(default=None, max_length=200),
        release_id: str | None = None,
        plot_labels: bool = False,
    ):
        return _alignment_response(current(), group_id, gene, release_id, plot_labels)

    @api.get("/homology")
    def family(gene: str = Query(min_length=1, max_length=200), plants: str = "Zm,Sb,Sv",
               group: str | None = None, offset: int = Query(0, ge=0), start: int = Query(0, ge=0),
               width: int = 100, release_id: str | None = None):
        return _family_response(current(), gene, plants, group, offset, start, width, release_id)

    @api.post("/query")
    def query(s: SelectionV2):
        _validate_selection_v2(validate_selection, s)
        st = current()
        with st.request_connection():
            return _query_response(st, evidence_for(s, family_bundle=True), s)

    @api.post("/evidence")
    def evidence(s: SelectionV2):
        return selected(s)["evidence"]

    @api.post("/measurements")
    def measurements(s: SelectionV2):
        b = selected(s)
        return dict(release_id=current().manifest["release_id"], selection_provenance=b["evidence"]["selection_provenance"],
                    measurements=b["measurements"])

    @api.post("/availability")
    def availability(s: SelectionV2):
        _validate_selection_v2(validate_selection, s)
        st = current()
        with st.request_connection():
            return _available_views_response(st, s, evidence_for)

    @api.post("/export")
    def export(s: ExportSelectionV2, request: Request, kind: str = "measurements", columns: str = "compact"):
        return _export_request(current(), selected, s, request, kind, columns)

    return api
