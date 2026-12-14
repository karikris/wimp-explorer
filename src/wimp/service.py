"""Release-bound queries and deterministic descriptive summaries."""

import json
import math
import os
import statistics
import threading
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path, PurePosixPath

from .adapters import CALACE_NOTE
from .build import connect
from .identifiers import ALIAS_KEY_SQL, SEARCH_ALIASES_SQL, normalized
from .expression_contract import ANNOTATION_SELECTION_REVISION
from .relationships import RelationshipIntegrityError, Relationships, validate_relationship_contract
from .plot_label_catalogue import PlotLabelCatalogue
from .summary_rules import summary_eligible


EFFECT_ORIENTATION = "log2(BS/M)"
EFFECT_COLUMN = "log2_BS_over_M"
RIBAQ_FIELDS = (
    "protein_group", "growth_light", "qc_tier", "source_class", "n_pairs",
    "n_quantified_m", "n_quantified_bs", "n_detected_m", "n_detected_bs",
    "model_status", "source_sheet", "source_sha256", "inventory_row",
)


def public_source_name(value):
    if isinstance(value, str) and ("/" in value or "\\" in value):
        return PurePosixPath(value.replace("\\", "/")).name
    return value


def orient_effects(row):
    # Direct effects and XTAIL effects are stored in the serving orientation.
    if row.get("effect_semantics") in {"direct", "XTAIL log2(BS/M TE)"}:
        row[EFFECT_COLUMN] = row.get("effect")
    if "source_file" in row and row["source_file"] is not None:
        row["source_file"] = public_source_name(row["source_file"])
    return row


def orient_evidence(data):
    data["effect_orientation"] = EFFECT_ORIENTATION
    for result in data["results"]:
        for point in result["points"]:
            orient_effects(point)
    return data


def display_dataset(dataset):
    dataset = dict(dataset)
    if dataset.get("source_file"):
        dataset["source_file"] = public_source_name(dataset["source_file"])
    if dataset.get("dataset_id") == "calace" and (dataset.get("note") or "").startswith(
        "A data output error in the Perseus results provided by Calace"
    ):
        dataset["note"] = CALACE_NOTE
    if dataset.get("effect_unit") != EFFECT_ORIENTATION:
        return dataset
    return dict(
        dataset,
        source_effect_unit=dataset["effect_unit"],
        source_effect_column=dataset["effect_column"],
        effect_unit=EFFECT_ORIENTATION,
        effect_column=EFFECT_COLUMN,
    )


def export_semantics(row):
    meaning = row["effect_semantics"]
    return f"{EFFECT_ORIENTATION} direct" if meaning == "direct" else meaning


def summary(rows):
    from .visualisations import displayable
    chosen = {r["observation_id"]: r["effect"] for r in rows if displayable(r, "effect")
              and r.get("effect_display_eligible", r.get("qc_tier") != "T1")}
    values = list(chosen.values())
    return dict(
        n=len(values),
        mean=statistics.mean(values) if values else None,
        se=statistics.stdev(values) / math.sqrt(len(values)) if len(values) > 1 else None,
        observation_ids=list(chosen),
    )


def december_sum(values):
    # PHP's array_sum accumulated the release values in observation order.
    total=0.0
    for value in values:
        total+=value
    return total


DECEMBER_POLICY = json.loads(Path(__file__).with_name("december-contributors.json").read_text())


def december_contributors(rows):
    """Select physical observations after selection has restricted their locus mappings."""
    from .visualisations import displayable
    by_dataset = defaultdict(dict)
    for row in rows:
        if summary_eligible(row) and row["effect_semantics"] == "direct" and displayable(row, "effect"):
            by_dataset[row["dataset_id"]][row["observation_id"]] = row
    dataset, locus = DECEMBER_POLICY["dataset"], DECEMBER_POLICY["locus"]
    candidates = by_dataset.get(dataset, {})
    target = [r for r in candidates.values() if locus in r["gene_ids"]]
    preferred = min((r["observation_id"] for r in target if r["feature_id"] == DECEMBER_POLICY["preferred_feature"]),
                    default=None)
    if preferred is not None or not any(r["m"] is not None or r["bs"] is not None for r in target):
        for r in target:
            # A shared physical observation can still contribute through another selected locus.
            if r["observation_id"] != preferred and all(g == locus for g in r["gene_ids"]):
                del candidates[r["observation_id"]]
    return {ds: list(rs.values()) for ds, rs in by_dataset.items() if rs}


def december_summary(rows):
    chosen = december_contributors(rows)
    values = [december_sum(r["effect"] for r in rs) / len(rs) for rs in chosen.values()]
    avg=december_sum(values)/len(values) if values else None
    return dict(
        n=len(values),
        mean=avg,
        se=math.sqrt(december_sum((v-avg)**2 for v in values)/(len(values)-1))/math.sqrt(len(values)) if len(values) > 1 else None,
        observation_ids=[r["observation_id"] for rs in chosen.values() for r in rs],
    )


class EvidenceUnavailable(RuntimeError):
    """A dependency required by the selected scientific release is unavailable."""


class SelectionLimitExceeded(ValueError):
    pass


class Store:
    def __init__(self, path: Path, *, pooled=False):
        self.path = path
        self.local = threading.local()
        self._annotation_lock = threading.Lock()
        self._annotation_verified_fingerprint = None
        self._annotation_verified_digest = None
        self._annotation_probes_cache = None
        self.manifest = json.loads((path / "manifest.json").read_text())
        validate_relationship_contract(self.manifest)
        retired = set(self.manifest.get("retired_datasets", ["chang_d", "chang_j"]))
        alias_sources = self.manifest.get("public_datasets")
        if alias_sources is None and (path / "datasets.parquet").is_file():
            import pyarrow.parquet as pq

            ds_ids = [r["dataset_id"] for r in pq.read_table(path / "datasets.parquet", columns=["dataset_id"]).to_pylist()]
            if any(ds_id in retired for ds_id in ds_ids):
                alias_sources = [ds_id for ds_id in ds_ids if ds_id not in retired]
        self._alias_sources = alias_sources
        self._root = connect(path, alias_sources=self._alias_sources, cache_search=True) if pooled else None
        # Manifests bind production partitions. Small historical fixtures can predate the inventory.
        files = self.manifest.get("files")
        if not files:
            files = [str(p.relative_to(path)) for p in path.glob("observations/*/*.parquet")]
        self.observation_files = [path / name for name in files if name.startswith("observations/") and name.endswith(".parquet")]
        configured_labels = os.environ.get("WIMP_PLOT_LABELS_FILE")
        label_path = Path(configured_labels) if configured_labels else path / "plot-labels.pack"
        self.plot_labels = (PlotLabelCatalogue(label_path, self.manifest["release_id"])
                            if configured_labels or label_path.is_file() else None)
        self.datasets = self.query("SELECT * FROM datasets")
        # Retired duplicate processing entries are kept only in the archive.
        removed = [d["dataset_id"] for d in self.datasets if d["dataset_id"] in retired]
        self.datasets = [d for d in self.datasets if d["dataset_id"] not in retired]
        self.public_dataset_ids = [d["dataset_id"] for d in self.datasets]
        if self.manifest.get("evidence_policy") == "december-8020":
            # Apply the new serving defaults to already-built annotation packages.
            if self.manifest.get("annotation_index") and self.manifest.get("selection_revision") in {
                "2026-12-03-nix-600", "2026-12-03-nix-600-opt-in",
            }:
                self.manifest["default_datasets"] = sorted(self.public_dataset_ids)
                self.manifest["selection_revision"] = ANNOTATION_SELECTION_REVISION
            for dataset in self.datasets:
                dataset["default_selected"]=dataset["dataset_id"] in self.manifest["default_datasets"]
        self.default_datasets = [d["dataset_id"] for d in self.datasets if d.get("default_selected") is not False]
        if "source_inputs" in self.manifest and isinstance(self.manifest["source_inputs"], dict):
            # Replace working directory paths and donor working filenames with public basenames.
            titles = ({d["workbook_sha256"]: d["source_workbook"] for d in self.datasets if d.get("source_workbook")}
                      if "public_datasets" in self.manifest else {})
            self.manifest["source_inputs"] = {
                public_source_name(titles.get(digest, name)): digest
                for name, digest in self.manifest["source_inputs"].items()
            }
        if isinstance(self.manifest.get("bezrutczyk_reanalysis"), dict) and self.manifest["bezrutczyk_reanalysis"].get("source_file"):
            self.manifest["bezrutczyk_reanalysis"] = dict(
                self.manifest["bezrutczyk_reanalysis"],
                source_file=public_source_name(self.manifest["bezrutczyk_reanalysis"]["source_file"]),
            )
        self.manifest["dataset_count"] = len(self.datasets)
        if removed and "observation_count" in self.manifest and "archive_observation_count" not in self.manifest:
            count = self.query("SELECT count(*) n FROM observations WHERE dataset_id IN (SELECT unnest(?))", [removed])[
                0
            ]["n"]
            self.manifest["observation_count"] -= count

    def connection(self):
        # Each synchronous caller owns a cursor. The release views and catalogue are shared.
        return self._root.cursor() if self._root is not None else connect(self.path, alias_sources=self._alias_sources)

    def close(self):
        if self._root is not None:
            self._root.close()
            self._root = None

    def check_evidence_files(self):
        if not self.observation_files or any(not part.is_file() for part in self.observation_files):
            raise EvidenceUnavailable("Missing observation partition")

    def _annotation_probes(self):
        if self._annotation_probes_cache is not None:
            return self._annotation_probes_cache
        from .annotation_search import symbol_key

        pending = set(self.manifest.get("curated_name_review", {}))
        aliases = self.query(
            """SELECT trim(a.alias) AS alias, list(DISTINCT a.gene_id) AS gene_ids
               FROM aliases a
               JOIN genes g USING(gene_id)
               WHERE a.method = 'curated_symbol' AND length(trim(a.alias)) >= 2
               GROUP BY trim(a.alias)
               ORDER BY CASE WHEN lower(trim(a.alias)) = 'pepc1' THEN 0
                             WHEN lower(trim(a.alias)) = 'pgr5' THEN 1 ELSE 2 END,
                        trim(a.alias)
               LIMIT 32"""
        )
        probes = []
        for row in aliases:
            term = row["alias"]
            if not symbol_key(term) or normalized(term) in pending:
                continue
            probes.append((term, set(row["gene_ids"])))
            if len(probes) >= 2:
                break
        seen_terms = {term for term, _ in probes}
        for order in ("ASC", "DESC"):
            locus = self.query(f"SELECT gene_id FROM genes ORDER BY gene_id {order} LIMIT 1")  # noqa: S608 -- fixed sort order
            if locus:
                gene_id = locus[0]["gene_id"]
                if gene_id not in seen_terms:
                    probes.append((gene_id, {gene_id}))
                    seen_terms.add(gene_id)
        self._annotation_probes_cache = probes
        return probes

    def check_annotation_index(self, *, require_digest=None, force_digest=False, run_probes=True):
        from .annotation_search import annotation_file_fingerprint, verify_annotation_index

        version = self.manifest.get("annotation_index", 0)
        prepared = bool(self.manifest.get("prepared_reference"))
        if not version and not prepared:
            return
        files = self.manifest.get("files") if isinstance(self.manifest.get("files"), dict) else {}
        expected_digest = files.get("annotations.sqlite")
        if require_digest is None:
            require_digest = bool(
                prepared
                or not self.manifest.get("staging")
                or "annotations.sqlite" in files
            )
        db_path = self.path / "annotations.sqlite"
        try:
            fingerprint = annotation_file_fingerprint(db_path)
        except OSError as exc:
            with self._annotation_lock:
                self._annotation_verified_fingerprint = None
                self._annotation_verified_digest = None
            raise EvidenceUnavailable("Missing release annotation index") from exc

        with self._annotation_lock:
            cache_hit = (
                not force_digest
                and self._annotation_verified_fingerprint == fingerprint
                and self._annotation_verified_digest == expected_digest
                and (expected_digest is not None or not require_digest)
            )

        if cache_hit:
            if not run_probes:
                return
            try:
                probes = self._annotation_probes()
                verify_annotation_index(
                    self.path,
                    self.manifest,
                    probes=probes[:1],
                    require_digest=False,
                    check_digest=False,
                    check_schema=False,
                )
            except (ValueError, OSError) as exc:
                with self._annotation_lock:
                    self._annotation_verified_fingerprint = None
                    self._annotation_verified_digest = None
                raise EvidenceUnavailable(str(exc)) from exc
            return

        with self._annotation_lock:
            self._annotation_verified_fingerprint = None
            self._annotation_verified_digest = None
        try:
            verify_annotation_index(
                self.path,
                self.manifest,
                probes=self._annotation_probes(),
                require_digest=require_digest,
                check_digest=True,
                check_schema=True,
            )
        except (ValueError, OSError) as exc:
            raise EvidenceUnavailable(str(exc)) from exc
        with self._annotation_lock:
            self._annotation_verified_fingerprint = fingerprint
            self._annotation_verified_digest = expected_digest

    def annotation_db_path(self) -> Path:
        self.check_annotation_index(run_probes=False)
        return self.path / "annotations.sqlite"

    def check_readiness(self):
        self.check_evidence_files()
        row = self.query("""SELECT EXISTS (SELECT 1 FROM datasets) AND EXISTS (SELECT 1 FROM genes)
                         AND EXISTS (SELECT 1 FROM aliases) AND EXISTS (SELECT 1 FROM links)
                         AND EXISTS (SELECT 1 FROM observations) AS available""")[0]
        if not row["available"]:
            raise EvidenceUnavailable("Empty scientific dependency")
        if self.manifest.get("prepared_reference") and not self.plot_labels:
            raise EvidenceUnavailable("Missing release plot-label catalogue")
        if self.manifest.get("annotation_index", 0) >= 1 or self.manifest.get("prepared_reference"):
            self.check_annotation_index()

    def query(self, sql, params=None):
        existing = getattr(self.local, "connection", None)
        con = existing or self.connection()
        try:
            cur = con.execute(sql, params or [])
            names = [d[0] for d in cur.description]
            return [dict(zip(names, r, strict=True)) for r in cur.fetchall()]
        finally:
            if existing is None:
                con.close()

    def search_aliases(self, key):
        source = "search_aliases" if self._root is not None else f"({SEARCH_ALIASES_SQL})"
        return self.query(
            f"""SELECT alias FROM {source} WHERE contains(skey, ?) GROUP BY alias
                ORDER BY min(CASE WHEN skey=? THEN 0 ELSE 1 END), length(alias), alias LIMIT 20""",  # noqa: S608 -- fixed relation, search key is bound
            [key, key],
        )

    def known_gene_ids(self, identifiers):
        keys = [normalized(value) for value in identifiers]
        rows = self.query(
            f"""SELECT gene_id AS id FROM genes WHERE gene_id IN (SELECT unnest(?))
               UNION ALL SELECT alias AS id FROM aliases WHERE {ALIAS_KEY_SQL} IN (SELECT unnest(?))
               AND (alias=gene_id OR method IN ('source_gene_identifier','assembly_crosswalk'))""",  # noqa: S608 -- fixed identifier-key expression; user values are bound
            [identifiers, keys],
        )
        known = {r["id"].lower() for r in rows}
        if self.manifest.get("annotation_index", 0) >= 2:
            from .assembly_lookup import known_models
            known.update(model.lower() for model in known_models(self.annotation_db_path(), keys))
        return [value for value in identifiers if value.lower() in known]

    def resolve(self, identifier):
        return self.resolve_many([identifier])[0]

    def resolve_many(self, identifiers):
        rows = self.query(
            f"SELECT {ALIAS_KEY_SQL} AS search_key,min(a.alias) FILTER (WHERE a.method='curated_symbol') AS matched_symbol,a.gene_id,a.method,g.species,g.description FROM aliases a JOIN genes g USING(gene_id) WHERE {ALIAS_KEY_SQL} IN (SELECT unnest(?)) GROUP BY ALL ORDER BY a.gene_id,a.method",  # noqa: S608 -- fixed SQL fragments, user identifiers and filter lists are bound
            [[normalized(x) for x in identifiers]],
        )
        grouped = defaultdict(list)
        for record in rows:
            row = dict(record)
            if row["matched_symbol"] is None:
                del row["matched_symbol"]
            grouped[row.pop("search_key")].append(row)
        result = []
        for identifier in identifiers:
            candidates = grouped[normalized(identifier)]
            symbol = any(r["method"] == "curated_symbol" for r in candidates)
            status = (
                "unknown"
                if not candidates
                else "resolved"
                if normalized(identifier) not in self.manifest.get('curated_name_review', {}) and (symbol or len({r["gene_id"] for r in candidates}) == 1)
                else "ambiguous"
            )
            index_version = self.manifest.get("annotation_index", 0)
            if index_version>=2 and not symbol and not any(r["gene_id"].casefold()==identifier.casefold() for r in candidates):
                ann_db = self.annotation_db_path()
                if index_version >= 3:
                    from .annotation_search import resolve_search
                    mapped = resolve_search(ann_db, identifier, normalized(identifier) in self.manifest.get("curated_name_review", {}))
                else:
                    from .assembly_lookup import resolve_file
                    mapped = resolve_file(ann_db, identifier)
                if mapped is not None:
                    result.append(mapped)
                    continue
            if not candidates and 0 < index_version < 3 and len(identifier)>=2:
                from .annotation_search import search_release
                candidates=search_release(self.annotation_db_path(),identifier,12)
                if candidates:
                    status="resolved" if len(candidates)==1 and candidates[0]["match_type"]=="exact symbol" else "ambiguous"
            result.append(dict(input=identifier, status=status, candidates=candidates))
        if self.manifest.get("annotation_index",0)>=3:
            from .annotation_search import enrich_resolutions
            enrich_resolutions(self.annotation_db_path(), result)
        if self.manifest.get("annotation_index",0)>=2:
            from .assembly_lookup import canonical_links
            return canonical_links(self.annotation_db_path(),result)
        return result

    def relationship_context(self, seeds):
        try:
            return Relationships(self.path).expand(seeds)
        except RelationshipIntegrityError as exc:
            raise EvidenceUnavailable(str(exc)) from exc

    @contextmanager
    def request_connection(self):
        """Reuse the release connection within nested synchronous work on this thread."""
        if getattr(self.local, "connection", None) is not None:
            yield
            return
        with self.connection() as connection:
            self.local.connection = connection
            try:
                yield
            finally:
                del self.local.connection

    def evidence(self, identifiers, species, datasets, loci, related=True, excluded_loci=(), limit_selection=None, family_bundle=False):
        self.check_evidence_files()
        with self.request_connection():
            return self._evidence(identifiers, species, datasets, loci, related, excluded_loci, limit_selection, family_bundle)

    def _evidence(self, identifiers, species, datasets, loci, related=True, excluded_loci=(), limit_selection=None, family_bundle=False):
        result = []
        total = 0
        work = 0
        resolutions=self.resolve_many(identifiers)
        if self.manifest.get("annotation_index",0)>=2:
            from .assembly_lookup import coalesce
            resolutions=coalesce(resolutions)
        for resolution in resolutions:
            identifier = resolution["input"]
            if resolution["status"] != "resolved":
                result.append(dict(**resolution, points=[], genes=[], summary=summary([])))
                continue
            seeds = {r["gene_id"] for r in resolution["candidates"]}
            gs = set(seeds)
            context = self.relationship_context(sorted(seeds)) if self.manifest.get('relationship_contract') else None
            if context and related:
                gs = set(context['gene_ids']) | seeds
            direct_loci = sorted(gs)
            if family_bundle and related and context:
                gs.update(row["gene_id"] for row in context["typed_relationships"])
            genes = self.query(
                "SELECT * FROM genes WHERE gene_id IN (SELECT unnest(?)) ORDER BY species,gene_id", [sorted(gs)]
            )
            if self.manifest.get("annotation_index",0)>=2:
                from .annotation_catalogue import SOURCES
                for g in genes:
                    for k in (*SOURCES, "symbol_source", "gene_name_source", "comparisons_evaluated"):
                        g.pop(k,None)
            relationships = context["relationships"] if context else []
            for gene in genes:
                gene["relationship"] = "query / curated locus" if gene["gene_id"] in seeds else "inferred ortholog"
                gene["ortholog_types"] = sorted(
                    {r["relation"] for r in relationships if r["related_gene_id"] == gene["gene_id"]}
                )
            if context:
                from .relationships import annotate
                annotate(genes, context, seeds)
            groups = [{"group_id": g} for g in context["group_ids"]] if context else []
            caveat = (
                "Curated loci span multiple inferred groups; inspect homolog selections." if len(groups) > 1 else None
            )
            selected_loci = sorted((gs if loci is None else gs.intersection(loci)).difference(excluded_loci))
            limit_loci = set(selected_loci)
            if limit_selection is not None:
                if limit_selection.loci is not None:
                    limit_loci.intersection_update(limit_selection.loci)
                limit_loci.difference_update(limit_selection.excluded_loci)
            limit_species = limit_selection.species if limit_selection is not None else species
            selected = " FILTER (WHERE list_contains(?, l.gene_id))"
            rows = self.query(
                f"""SELECT o.*, list(DISTINCT l.gene_id ORDER BY l.gene_id){selected} AS gene_ids,
                list(DISTINCT l.method ORDER BY l.method){selected} AS mapping_methods
                FROM links l LEFT JOIN observations o USING(observation_id)
                WHERE l.gene_id IN (SELECT unnest(?))
                  AND (o.observation_id IS NULL OR o.dataset_id IN (SELECT unnest(?)))
                GROUP BY ALL ORDER BY o.dataset_id,o.feature_id,o.observation_id LIMIT 50001""",  # noqa: S608 -- fixed SQL fragments, user identifiers and filter lists are bound
                [selected_loci, selected_loci, sorted(gs), self.public_dataset_ids],
            )
            if any(row["observation_id"] is None for row in rows):
                raise EvidenceUnavailable("Referenced observation is absent")
            work += len(rows)
            if work > 50000:
                raise SelectionLimitExceeded("Too many intermediate observations")
            shown = []
            selected_count = 0
            for r in rows:
                # Include choices in the selector even when filters hide their points.
                if r["species"] not in species or r["dataset_id"] not in datasets:
                    continue
                if not r["gene_ids"]:
                    continue
                if r["species"] in limit_species and not limit_loci.isdisjoint(r["gene_ids"]):
                    total += 1
                    selected_count += 1
                    if selected_count > 10000 or total > 50000:
                        raise SelectionLimitExceeded("Selection exceeds 50,000 observations or 10,000 per gene; request fewer genes")
                r["source_json"] = json.loads(r["source_json"])
                if r["dataset_id"].startswith("nix2026_ribaq_"):
                    r.update({key: r["source_json"].get(key) for key in RIBAQ_FIELDS})
                r["summary_eligible"] = summary_eligible(r)
                shown.append(r)
            reference=self.manifest.get("evidence_policy")=="december-8020"
            primary = december_summary(shown) if reference else summary(shown)
            for r in shown:
                r["contributes_to_summary"] = r["observation_id"] in primary["observation_ids"]
            result.append(
                dict(
                    input=identifier,
                    **({"lookup_provenance":resolution["lookup_provenance"]} if "lookup_provenance" in resolution else {}),
                    **({"evidence_policy":"december-8020"} if reference else {}),
                    status="resolved",
                    genes=genes,
                    seed_genes=sorted(seeds),
                    **({"direct_loci": direct_loci, "family_loci": sorted(gs)} if family_bundle else {}),
                    relationships=relationships,
                    typed_relationships=context['typed_relationships'] if context else [],
                    evolutionary_groups=context['group_ids'] if context else [],
                    mapping_caveat=caveat,
                    points=shown,
                    summary=primary,
                )
            )
        return dict(
            schema_version=1, release_id=self.manifest["release_id"], staging=self.manifest["staging"], results=result
        )
