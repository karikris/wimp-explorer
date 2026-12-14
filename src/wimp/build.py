"""Build and validate immutable published-data Parquet releases."""

import csv
import gzip
import hashlib
from importlib.metadata import version
import json
import re
import shutil
import tempfile
from collections import defaultdict
from pathlib import Path

import duckdb
import openpyxl
import pyarrow as pa
import pyarrow.parquet as pq

from .expression_contract import ARCHIVED_DATASETS
from .adapters import DATASETS, adapt, john_rows, tausta_tip
from .bezrutczyk import (
    WORKBOOK as BEZRUTCZYK_WORKBOOK,
    WORKBOOK_SHA256 as BEZRUTCZYK_WORKBOOK_SHA256,
    read_workbook,
    reference_gene,
    verify_workbook,
)
from .policies import DEFAULT_POLICY_ID, load_policy
from .resources import packaged_bytes
from .source_crosswalk import (
    crosswalk_accession_link,
    crosswalk_policy_config,
    maize_accessions,
    observation_aliases_for_links,
)
from .publication import publication_allowed
from .visualisations import EVIDENCE_METADATA

CORE_SPECIES = tuple(EVIDENCE_METADATA["species"])
SPECIES_CATALOG = EVIDENCE_METADATA["speciesCatalog"]


def canonical(s):
    s = str(s).strip()
    s = re.sub(r"^SORBI_3(\d{3}G\d+)(?:\.\d+)?$", r"Sobic.\1", s)
    s = re.sub(r"^(?:SEVIR|Sevir)[._](\d+G\d+)(?:v2)?$", r"SEVIR.\1", s)
    s = re.sub(r"_P\d+$", "", s)
    return re.sub(r"_FGP(\d+)$", r"_FG\1", s)


def tokens(s):
    return [
        canonical(x)
        for x in re.findall(
            r"(?:Zm00001d\d+|ZemaCp\d+|GRMZM\w+|AC\d+\.\d+_FGP?\d+|(?:Sevir|SEVIR)[._]\d+G\d+(?:v2)?|Sobic\.\d+G\d+)",
            str(s),
        )
    ]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"Empty required table: {path.name}")
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def _select_proteome(source: Path, species: str) -> Path:
    matches = sorted((source / "thylakoid_scan/proteomes").glob(f"{species}_*.pep.fa.gz"))
    if not matches:
        raise ValueError(f"Missing proteome FASTA for species {species}: expected exactly one {species}_*.pep.fa.gz")
    if len(matches) > 1:
        names = ", ".join(p.name for p in matches)
        raise ValueError(
            f"Ambiguous proteome FASTA for species {species}: expected exactly one {species}_*.pep.fa.gz, found {names}"
        )
    return matches[0]


def _publish_staging_dir(temp: Path, output: Path) -> None:
    if output.exists():
        raise ValueError("Release already exists; choose a new immutable release ID")
    try:
        temp.rename(output)
    except OSError as exc:
        if output.exists():
            raise ValueError("Release already exists; choose a new immutable release ID") from exc
        raise


def build(
    source: Path,
    output: Path,
    orthology: Path | None = None,
    staging=False,
    *,
    expected_bez_sha256: str = BEZRUTCZYK_WORKBOOK_SHA256,
    policy: str | dict | None = DEFAULT_POLICY_ID,
):
    if output.exists():
        raise ValueError("Release already exists; choose a new immutable release ID")
    if orthology is not None:
        raise ValueError(
            "Legacy 3-plant --orthology import is retired; attach the authoritative 10-plant homology contract instead."
        )
    resolved_policy = policy if isinstance(policy, dict) else load_policy(policy)
    verify_workbook(source / BEZRUTCZYK_WORKBOOK, expected_sha256=expected_bez_sha256)
    naming_bytes = packaged_bytes("gene_names.json", "curation/gene_names.json")
    naming_registry = json.loads(naming_bytes.decode("utf-8"))
    naming_registry_sha256 = hashlib.sha256(naming_bytes).hexdigest()

    output.parent.mkdir(parents=True, exist_ok=True)
    temp = Path(tempfile.mkdtemp(prefix=f".{output.name}.building.", dir=output.parent))
    datasets = [dict(d) for d in DATASETS]
    try:
        genes, aliases, links, curation = {}, set(), set(), []
        selected_proteomes = []
        work = source / "thylakoid_scan/work"
        for sp in CORE_SPECIES:
            with (work / f"{sp}_genes.tsv").open() as h:
                for r in csv.DictReader(h, delimiter="\t"):
                    g = r["id"]
                    genes[g] = dict(
                        gene_id=g,
                        species=sp,
                        assembly=SPECIES_CATALOG[sp]["assembly"],
                        description=r["description"],
                        compartment="organellar" if r["chrom"].lower() in ("pt", "mt") else "nuclear",
                    )
                    aliases.add((g, g, "exact"))
            proteome = _select_proteome(source, sp)
            selected_proteomes.append(proteome)
            with gzip.open(proteome, "rt") as h:
                for line in h:
                    if not line.startswith(">"):
                        continue
                    match = re.search(r"gene:(\S+)", line)
                    if match:
                        g = canonical(match.group(1))
                        if g in genes:
                            aliases.add((line[1:].split()[0], g, "protein_identifier"))
                            aliases.add((match.group(1), g, "source_gene_identifier"))
        cross = defaultdict(set)
        for name in ("B73v4_to_B73v3.tsv", "B73v3_to_B73v4.tsv"):
            with (source / "scripts/cache" / name).open() as h:
                for a, b in csv.reader(h, delimiter="\t"):
                    targets = b.split(",")
                    if 0 < len(targets) <= 4:
                        for t in targets:
                            if a in genes:
                                cross[canonical(t)].add(a)
                            if t in genes:
                                cross[canonical(a)].add(t)
        for a, gs in cross.items():
            for g in gs:
                aliases.add((a, g, "assembly_crosswalk"))

        crosswalk_enabled, crosswalk_datasets, crosswalk_method = crosswalk_policy_config(resolved_policy)
        accession_map = maize_accessions(source / "scripts/cache") if crosswalk_enabled else {}
        maize_genes = {g for g, row in genes.items() if row["species"] == "Zm"}

        def targets(raw):
            out = set()
            if str(raw).strip() in genes:
                out.add(str(raw).strip())
            for t in tokens(raw):
                if t in genes:
                    out.add(t)
                out.update(cross.get(t, ()))
            return out

        def observation_links(o, group=""):
            direct = targets(o["feature_id"] + " " + group)
            if direct:
                return [(o["observation_id"], g, "direct_or_crosswalk") for g in direct]
            if crosswalk_enabled:
                hit = crosswalk_accession_link(
                    o,
                    accession_map,
                    maize_genes,
                    datasets=crosswalk_datasets,
                    method=crosswalk_method,
                )
                if hit is not None:
                    return [hit]
            return []

        # Curated named sets and indirect feature links come ONLY from published workbook rows.
        wb = openpyxl.load_workbook(source / "Cross-species_M-vs-BS_expression.xlsx", read_only=True, data_only=True)
        try:
            rows = list(wb["M vs BS Summary"].values)
        finally:
            wb.close()
        public = {d["label"]: d for d in datasets}
        public["Bezrutczyk 2021 (scRNA-seq)"] = next(d for d in datasets if d["dataset_id"] == "bez")
        for d in datasets:
            if d["dataset_id"].startswith("chote"):
                public[d["label"].replace("Chotewutmontri and Barkan 2021", "Chotewutmontri 2023")] = d
        symbol = None
        curated = defaultdict(set)
        indirect = []
        preferred = []
        for i, r in enumerate(rows[4:], 5):
            if r[0]:
                symbol = str(r[0])
                continue
            ds = public.get(r[1])
            if not ds or not symbol or not r[3] or r[3] == "—":
                continue
            gs = targets(r[3])
            curated[symbol].update(gs)
            curation.append(
                dict(
                    symbol=symbol,
                    dataset_id=ds["dataset_id"],
                    original_locus=str(r[3]),
                    source_row=i,
                    provenance=str(r[15] or ""),
                    status="supplied_curated_mapping",
                )
            )
            if not gs:
                indirect.append((symbol, ds["dataset_id"], str(r[3])))
            if r[4] == "*":
                preferred.append((symbol, ds["dataset_id"], str(r[3])))
        for symbol, gs in curated.items():
            for g in gs:
                aliases.add((symbol, g, "curated_symbol"))
        observations = []
        for ds in datasets:
            print("Importing", ds["label"], flush=True)
            if ds["dataset_id"] == "bez":
                path = source / BEZRUTCZYK_WORKBOOK
                for line, r in read_workbook(path):
                    gene = r["Gene_ID_B73v4"]
                    genes.setdefault(gene, reference_gene(r))
                    aliases.add((gene, gene, "exact"))
                    o = adapt(ds, r, line)
                    observations.append(o)
                    links.add((o["observation_id"], gene, "exact_source_locus"))
                ds["source_sha256"] = sha(path)
                continue
            if ds["dataset_id"] == "tausta_p9cm":
                path = source / "Denton 2017.xls"
                for o in tausta_tip(path, ds, policy=resolved_policy):
                    observations.append(o)
                    links.update(observation_links(o))
                ds["source_sha256"] = sha(path)
                continue
            path = source / "scripts/cache" / f"{ds['cache']}.csv"
            with path.open() as h:
                rows = enumerate(csv.DictReader(h), 2)
                if ds["dataset_id"] == "john":
                    rows = john_rows(list(rows), lambda row: row[1]["id"])
                for line, r in rows:
                    o = adapt(ds, r, line, policy=resolved_policy)
                    observations.append(o)
                    links.update(observation_links(o, str(r.get("group", ""))))
            ds["source_sha256"] = sha(path)
        # Retain original feature groups and curated links without multiplying observations.
        by_feature = defaultdict(list)
        for o in observations:
            by_feature[o["dataset_id"], o["feature_id"]].append(o["observation_id"])
        for symbol, ds, raw in indirect:
            for feature in re.split(r",\s*", raw):
                for oid in by_feature.get((ds, feature), []):
                    sp = next(d["species"] for d in datasets if d["dataset_id"] == ds)
                    for g in curated[symbol]:
                        if genes[g]["species"] == sp:
                            links.add((oid, g, "curated_indirect"))
        observation_index = {o["observation_id"]: o for o in observations}
        for entry in naming_registry:
            for g in entry["genes"]:
                if g not in genes:
                    raise ValueError("Named reference is absent from the supplied genome")
                for name in [entry["symbol"], *entry["aliases"]]:
                    aliases.add((name, g, "curated_symbol"))
                for feature in entry["features"]:
                    fid = feature["feature_id"]
                    hits = by_feature.get((feature["dataset_id"], fid), [])
                    if not hits and feature["dataset_id"] == "friso" and re.fullmatch(r"[0-9]+\.0", fid):
                        hits = by_feature.get(("friso", fid[:-2]), [])
                    if not hits:
                        raise ValueError(f"Named source feature is missing: {feature['dataset_id']}:{fid}")
                    for oid in hits:
                        raw = observation_index[oid]["source_json"]
                        if entry["symbol"] == "rbcL" and "ATCG00490" not in raw:
                            raise ValueError("rbcL reference no longer matches the study annotation")
                        links.add((oid, g, "curated_plastid_reference"))
                        curation.append(
                            dict(
                                symbol=entry["symbol"],
                                dataset_id=feature["dataset_id"],
                                original_locus=feature["feature_id"],
                                source_row=0,
                                provenance=entry["provenance"],
                                status="source_reference_mapping",
                            )
                        )
        aliases.update(
            observation_aliases_for_links(
                links,
                observation_index,
                policy=resolved_policy,
                archived_datasets=ARCHIVED_DATASETS,
            )
        )
        # Typed Arrow schema prevents all-null numeric columns becoming unusable null types.
        schema = pa.schema(
            [
                (
                    k,
                    pa.bool_()
                    if k in ("clipped", "sign_flipped", "summary_eligible")
                    else pa.int64()
                    if k in ("source_row", "n_m", "n_bs")
                    else pa.float64()
                    if k in ("m", "bs", "m_se", "bs_se", "effect", "p", "q")
                    else pa.string(),
                )
                for k in observations[0]
            ]
        )
        for ds in datasets:
            selected = [o for o in observations if o["dataset_id"] == ds["dataset_id"]]
            selected.sort(key=lambda o: (o["feature_id"], o["observation_id"]))
            dest = temp / "observations" / f"dataset={ds['dataset_id']}" / "part.parquet"
            dest.parent.mkdir(parents=True)
            pq.write_table(pa.Table.from_pylist(selected, schema=schema), dest, compression="zstd")
        write(temp / "genes.parquet", list(genes.values()))
        write(temp / "aliases.parquet", [dict(alias=a, gene_id=g, method=m) for a, g, m in sorted(aliases)])
        write(temp / "links.parquet", [dict(observation_id=o, gene_id=g, method=m) for o, g, m in sorted(links)])
        dataset_fields = dict.fromkeys(key for dataset in datasets for key in dataset)
        write(temp / "datasets.parquet", [dataset_fields | dataset for dataset in datasets])
        write(temp / "curation.parquet", curation)
        write(
            temp / "species.parquet",
            [
                dict(species=s, name=SPECIES_CATALOG[s]["scientificName"])
                for s in CORE_SPECIES
            ],
        )
        manifest = dict(
            schema_version=1,
            adapter_version=1,
            tausta_section14_unresolved=resolved_policy["tausta_section14_unresolved"],
            naming_registry_sha256=naming_registry_sha256,
            software_versions={p: version(p) for p in ("wimp", "pandas", "pyarrow", "duckdb", "openpyxl")},
            source_inputs={
                p.name: sha(p)
                for p in [
                    *(work / f"{sp}_genes.tsv" for sp in CORE_SPECIES if (work / f"{sp}_genes.tsv").exists()),
                    *selected_proteomes,
                    source / "Denton 2017.xls",
                    source / "scripts/cache/B73v3_to_B73v4.tsv",
                    source / "scripts/cache/B73v4_to_B73v3.tsv",
                ]
            },
            release_id=output.name,
            staging=staging,
            orthology_run=None,
            dataset_count=len(datasets),
            retired_datasets=sorted(d["dataset_id"] for d in datasets if d["dataset_id"] in ARCHIVED_DATASETS),
            observation_count=len(observations),
            gene_count=len(genes),
            source_workbook_sha256=sha(source / "Cross-species_M-vs-BS_expression.xlsx"),
            files={str(f.relative_to(temp)): sha(f) for f in sorted(temp.rglob("*")) if f.is_file()},
        )
        if resolved_policy.get("stamp_manifest", True):
            manifest["science_policy_id"] = resolved_policy["policy_id"]
            manifest["science_policy_sha256"] = resolved_policy["policy_sha256"]
        (temp / "manifest.json").write_text(json.dumps(manifest, indent=2))
        validate(temp)
        _publish_staging_dir(temp, output)
        return manifest
    finally:
        if temp.exists():
            shutil.rmtree(temp, ignore_errors=True)


def connect(release, *, alias_sources=None, cache_search=False):
    query_threads = 2
    con = duckdb.connect(config={"threads": 1 if cache_search else query_threads, "memory_limit": "1GB", "async_threads": 2})
    try:
        from .identifiers import SEARCH_ALIASES_SQL, register_identifier_key
        register_identifier_key(con)
        for p in release.glob("*.parquet"):
            name = "archive_aliases" if p.stem == "aliases" and alias_sources is not None else p.stem
            con.read_parquet(str(p)).create_view(name)
        if alias_sources is not None:
            con.sql("SELECT unnest(?) AS dataset_id", params=[alias_sources]).create_view("alias_sources")
            con.sql("SELECT * FROM archive_aliases WHERE method <> 'namespaced_source_feature' "
                    "OR split_part(alias, ':', 1) IN (SELECT dataset_id FROM alias_sources)").create_view("aliases")
        if cache_search:
            # A single startup worker avoids duplicate aggregation buffers.
            con.sql(SEARCH_ALIASES_SQL).create("search_aliases")
            con.execute("SET threads = ?", [query_threads])
        con.read_parquet(str(release / "observations/*/*.parquet"), hive_partitioning=False).create_view("observations")
    except BaseException:
        con.close()
        raise
    return con


class ReleaseValidationError(ValueError):
    """A scientific release failed an integrity check."""


def _check_count(label, expected, actual):
    if actual != expected:
        raise ReleaseValidationError(f"{label}: expected {expected}, got {actual}")


def _validate_public_datasets(con, manifest):
    selectable = set(manifest["public_datasets"])
    counts = dict(con.execute("SELECT dataset_id, count(*) FROM observations GROUP BY dataset_id").fetchall())
    defaults = {r[0] for r in con.execute("SELECT dataset_id FROM datasets WHERE default_selected").fetchall()}
    public_ids = set(counts) - set(manifest["retired_datasets"])
    if public_ids != selectable:
        raise ReleaseValidationError(
            f"public_datasets mismatch: expected {sorted(selectable, key=repr)}, "
            f"got {sorted(public_ids, key=repr)} from non-retired observations"
        )
    expected_defaults = set(manifest["default_datasets"])
    if defaults != expected_defaults:
        raise ReleaseValidationError(
            f"default_datasets mismatch: expected {sorted(expected_defaults, key=repr)}, "
            f"got {sorted(defaults, key=repr)} from datasets.default_selected"
        )
    if not defaults <= selectable:
        unavailable = sorted(defaults - selectable, key=repr)
        raise ReleaseValidationError(f"default_datasets outside public_datasets: {unavailable}")
    _check_count("dataset_count (public datasets)", manifest["dataset_count"], len(selectable))
    _check_count("observation_count (public observations)", manifest["observation_count"], sum(counts[d] for d in selectable))
    _check_count("archive_observation_count", manifest["archive_observation_count"], sum(counts.values()))


def validate(release):
    from .relationships import validate_relationship_contract

    with connect(release) as con:
        manifest = json.loads((release / "manifest.json").read_text())
        try:
            validate_relationship_contract(manifest)
        except ValueError as exc:
            raise ReleaseValidationError(str(exc)) from exc
        for table, key in [("genes", "gene_id"), ("observations", "observation_id"), ("datasets", "dataset_id")]:
            rows, distinct = con.execute(f"SELECT count(*), count(DISTINCT {key}) FROM {table}").fetchone()  # noqa: S608 -- release validator selects fixed table and key pairs
            _check_count(f"Distinct non-null {table}.{key} values", rows, distinct)

        dataset_rows = con.execute("SELECT count(*) FROM datasets").fetchone()[0]
        expected_rows = manifest.get("archive_dataset_count", manifest["dataset_count"])
        _check_count("datasets row count", expected_rows, dataset_rows)
        if "public_datasets" in manifest:
            _validate_public_datasets(con, manifest)

        for (record,) in con.execute("SELECT to_json(d) FROM datasets d").fetchall():
            dataset = json.loads(record)
            if not publication_allowed(dataset):
                raise ReleaseValidationError(
                    f"Unapproved publication state for dataset {dataset['dataset_id']!r}: "
                    f"{dataset.get('publication_status')!r}"
                )
        for table, key in [("genes", "gene_id"), ("observations", "observation_id")]:
            orphans = con.execute(f"SELECT count(*) FROM links ANTI JOIN {table} USING ({key})").fetchone()[0]  # noqa: S608 -- release validator selects fixed table and key pairs
            _check_count(f"links.{key} without a matching {table}.{key}", 0, orphans)

    for path, expected in manifest["files"].items():
        actual = sha(release / path)
        if actual != expected:
            raise ReleaseValidationError(f"Checksum mismatch for {path}: expected {expected}, got {actual}")
    if "science_policy_id" in manifest:
        try:
            pol = load_policy(manifest["science_policy_id"])
        except ValueError as exc:
            raise ReleaseValidationError(str(exc)) from exc
        if manifest.get("science_policy_sha256") != pol["policy_sha256"]:
            raise ReleaseValidationError(
                f"science_policy_sha256 mismatch for {manifest['science_policy_id']!r}"
            )
    if manifest.get("annotation_index", 0) >= 1 and (
        not manifest.get("staging") or (release / "annotations.sqlite").is_file()
    ):
        from .annotation_search import verify_annotation_index

        try:
            verify_annotation_index(
                release,
                manifest,
                require_digest=not manifest.get("staging") or "annotations.sqlite" in manifest.get("files", {}),
            )
        except ValueError as exc:
            raise ReleaseValidationError(str(exc)) from exc
