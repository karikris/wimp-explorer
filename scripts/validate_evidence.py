"""Reproducible source, calculation/mapping and hosted audits; no application mutations."""

import argparse
import csv
import json
import math
from wimp.toolchain import executable
import subprocess
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from wimp.build import connect, sha, validate
from wimp.validation_sources import SourceReader, FILES, CONVENTIONS


def compatible(expected, actual, tolerance=1e-10):
    if expected is None or actual is None:
        return expected is actual
    if isinstance(expected, (str, bool)) or isinstance(actual, (str, bool)):
        return type(expected) is type(actual) and expected == actual
    return math.isclose(expected, actual, rel_tol=tolerance, abs_tol=tolerance)


def feature_key(value):
    text = str(value).strip()
    try:
        return str(float(text))
    except ValueError:
        return text


def aggregate_status(statuses):
    values = list(statuses)
    if "Fail" in values:
        return "Fail"
    if values and all(v == "Pass" for v in values):
        return "Pass"
    return "Not run" if not values or all(v == "Not run" for v in values) else "Partial"


def save_csv(path, rows, fields):
    with path.open("w", newline="") as h:
        writer = csv.DictWriter(h, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def source_audit(release, source, output):
    con = connect(release)
    manifest = json.loads((release / "manifest.json").read_text())
    reader = SourceReader(source, exclude_unresolved_section14=manifest.get("tausta_section14_unresolved") == "exclude")
    datasets, cases, mismatches = [], [], []
    for ds, (file, sheet) in FILES.items():
        print("Source audit:", ds, flush=True)
        entry = dict(
            dataset_id=ds,
            source_file=file,
            source_sheet=sheet,
            convention=CONVENTIONS[ds],
            source_kind="published reanalysis compilation"
            if file == "Denton 2017.xls"
            else "supplied study supplement/export",
            publisher_file_authenticated=False,
            status="Not run",
        )
        try:
            entry["source_sha256"] = sha(source / file)
            expected = reader.rows(ds)
            if not expected:
                raise ValueError("Source contained no auditable records")
            actual = con.execute(
                "SELECT observation_id,feature_id,cluster,m,bs,m_se,bs_se,effect,status,summary_eligible FROM observations WHERE dataset_id=? ORDER BY source_row",
                [ds],
            ).fetchall()
            names = [
                "observation_id",
                "feature_id",
                "cluster",
                "m",
                "bs",
                "m_se",
                "bs_se",
                "effect",
                "status",
                "summary_eligible",
            ]
            actual = [dict(zip(names, row, strict=True)) for row in actual]
            indexed = defaultdict(list)
            for r in actual:
                indexed[feature_key(r["feature_id"]), r["cluster"]].append(r)
            records = []
            checked = 0
            unmatched = 0
            used = Counter()
            for r in expected:
                key = (feature_key(r["feature_id"]), r["cluster"])
                matches = indexed.get(key, [])
                position = used[key]
                used[key] += 1
                if position >= len(matches):
                    unmatched += 1
                    mismatches.append(
                        dict(
                            dataset_id=ds,
                            feature_id=r["feature_id"],
                            sheet=r["sheet"],
                            source_row=r["source_row"],
                            field="source_membership",
                            expected="source row",
                            actual="no release row",
                        )
                    )
                    continue
                a = matches[position]
                record = dict(
                    dataset_id=ds,
                    observation_id=a["observation_id"],
                    feature_id=a["feature_id"],
                    source_file=file,
                    sheet=r["sheet"],
                    source_row=r["source_row"],
                    source_columns=r["source_columns"],
                    status=a["status"],
                    effect=a["effect"],
                    partial_replicates=r["partial_replicates"],
                    mismatches=[],
                )
                for field, value in r["values"].items():
                    checked += 1
                    if not compatible(value, a[field]):
                        diff = dict(
                            dataset_id=ds,
                            observation_id=a["observation_id"],
                            feature_id=a["feature_id"],
                            sheet=r["sheet"],
                            source_row=r["source_row"],
                            field=field,
                            expected=value,
                            actual=a[field],
                        )
                        mismatches.append(diff)
                        record["mismatches"].append(diff)
                record["expected_values"] = r["values"]
                record["actual_values"] = {f: a[f] for f in r["values"]}
                records.append(record)
            expected_count = Counter((feature_key(r["feature_id"]), r["cluster"]) for r in expected)
            actual_count = Counter((feature_key(r["feature_id"]), r["cluster"]) for r in actual)
            extra = sum((actual_count - expected_count).values())
            errors = sum(len(r["mismatches"]) for r in records) + unmatched + extra
            # Stratify inspectable examples; exhaustive comparisons are counted separately.
            chosen = {}
            for category in (
                "M_only",
                "BS_only",
                "zero_both",
                "unavailable",
                "positive",
                "negative",
                "partial_replicates",
            ):
                subset = [
                    r
                    for r in records
                    if r["status"] == category
                    or (category == "positive" and r["effect"] is not None and r["effect"] > 0)
                    or (category == "negative" and r["effect"] is not None and r["effect"] < 0)
                    or (category == "partial_replicates" and r["partial_replicates"])
                ]
                for r in subset[:2]:
                    chosen[r["observation_id"]] = r
            for r in records:
                if len(chosen) >= min(10, len(records)):
                    break
                chosen[r["observation_id"]] = r
            for r in chosen.values():
                cases.append(
                    {
                        **r,
                        "expected_values": json.dumps(r["expected_values"]),
                        "actual_values": json.dumps(r["actual_values"]),
                        "outcome": "Fail" if r["mismatches"] else "Pass",
                    }
                )
            entry.update(
                status="Fail" if errors else "Pass",
                source_rows=len(expected),
                release_rows=len(actual),
                compared_fields=checked,
                mismatches=errors,
                unmatched_source_rows=unmatched,
                extra_release_rows=extra,
                reference_rows=len(chosen),
                partial_replicate_rows=sum(r["partial_replicates"] for r in records),
            )
        except (OSError, ValueError, KeyError, TypeError) as exc:
            entry["gap"] = str(exc)
        datasets.append(entry)
    con.close()
    save_csv(
        output / "source-cases.csv",
        cases,
        [
            "dataset_id",
            "observation_id",
            "feature_id",
            "source_file",
            "sheet",
            "source_row",
            "source_columns",
            "status",
            "partial_replicates",
            "expected_values",
            "actual_values",
            "outcome",
        ],
    )
    save_csv(
        output / "source-mismatches.csv",
        mismatches,
        ["dataset_id", "observation_id", "feature_id", "sheet", "source_row", "field", "expected", "actual"],
    )
    numerical_status = aggregate_status(d["status"] for d in datasets)
    return dict(
        status="Partial" if numerical_status == "Pass" else numerical_status,
        numerical_status=numerical_status,
        datasets=datasets,
        limitation="Checks supplied files, not publisher-download identity. Reanalysis compilations validate the released reanalysis rather than the original experiment. Nominal-design SE denominators are checked as documented; incomplete replicate counts need scientific review.",
    )


def calculation_audit(release, source, output):
    from wimp.adapters import DATASETS, adapt
    from wimp.service import Store, december_summary

    cases = []

    def check(name, expected, actual):
        ok = (
            compatible(expected, actual)
            if isinstance(expected, (int, float)) or expected is None
            else expected == actual
        )
        cases.append(dict(case=name, expected=expected, actual=actual, outcome="Pass" if ok else "Fail"))

    # Constants calculated by hand: dataset one [-2,4] -> mean 1, SE 3;
    # dataset two [5] -> overall mean 3, SE 2; markers are excluded.
    points = [
        dict(observation_id=i, feature_id=i, dataset_id=d, effect=e, m=1, bs=2, gene_ids=["fixture"],
             effect_semantics="direct", summary_eligible=ok)
        for i, d, e, ok in [
            ("a", "one", -2, True),
            ("b", "one", 4, True),
            ("c", "two", 5, True),
            ("marker", "one", 20, False),
        ]
    ]
    result = december_summary(points)
    for f, v in dict(mean=3, se=2, n=2, observation_ids=["a", "b", "c"]).items():
        check("summary." + f, v, result[f])
    check("empty.mean", None, december_summary([])["mean"])
    check("single.se", None, december_summary(points[:1])["se"])
    curated = [dict(row, dataset_id="majeran08", gene_ids=["ZemaCp092"], feature_id=feature)
               for row, feature in zip(points[:2], ["NP_043093", "other"], strict=True)]
    check("curated.preference", -2, december_summary(curated)["mean"])
    ds = {d["dataset_id"]: d for d in DATASETS}
    for name, m, b, effect, status in [
        ("observed", 2, 8, 2, "observed"),
        ("M_only", 2, 0, None, "M_only"),
        ("BS_only", 0, 2, None, "BS_only"),
        ("zero_both", 0, 0, None, "zero_both"),
        ("unavailable", "", 2, None, "unavailable"),
    ]:
        row = adapt(
            ds["denton"], dict(id="synthetic", M_mean=m, BS_mean=b, M_se="", BS_se="", n_sig="0", min_fdr=""), 2
        )
        check(name + ".effect", effect, row["effect"])
        check(name + ".status", status, row["status"])
        check(name + ".eligible", name == "observed", row["summary_eligible"])
    for field in ("M_mean", "BS_mean"):
        raw = dict(id="synthetic", M_mean=2, BS_mean=8, M_se="", BS_se="", n_sig="0", min_fdr="")
        raw[field] = "inf"
        check("nonfinite." + field, None, adapt(ds["denton"], raw, 2)["effect"])
    check(
        "source_SE_missing",
        None,
        adapt(ds["denton"], dict(id="x", M_mean=2, BS_mean=8, M_se="", BS_se="", n_sig="0", min_fdr=""), 2)["m_se"],
    )
    for status, effect in [("Tested", -2), ("Tested", 2), ("Detected, not tested", None)]:
        raw = dict(Status=status, Gene_ID_B73v4="fixture", M_mean_SCT_UMI=1, BS_mean_SCT_UMI=4,
                   log2_BS_over_M=effect)
        row = adapt(ds["bez"], raw, 2)
        check(f"bez.{status}.{effect}.effect", effect, row["effect"])
        check(f"bez.{status}.{effect}.eligible", status == "Tested", row["summary_eligible"])
    row = adapt(ds["doring"], dict(id="x", M_mean=8, BS_mean=2, log2=2, q=".001"), 2)
    check("reverse_M_BS", -2, row["effect"])
    row = adapt(ds["majeran08"], dict(TC="x", M_sc="", BS_sc="", ratio="M"), 2)
    check("text_ratio.effect", None, row["effect"])
    check("text_ratio.status", "unavailable", row["status"])
    row = adapt(ds["chang_d"], dict(id="x", M_mean=0, BS_mean=0, log2_BS_M=7, FDR=".01"), 2)
    check("both_zero_model.effect", None, row["effect"])
    row = adapt(ds["friso"], dict(id="x", M_nsaf=0.1, BS_nsaf=3, log2=4.53), 2)
    check("no_inferred_clipping", False, row["clipped"])
    check("friso_source_effect", 4.53, row["effect"])
    store = Store(release)
    counts = store.query("SELECT status,count(*) n FROM observations GROUP BY status ORDER BY status")
    missing_marker_rows = store.query("""SELECT count(*) n FROM observations WHERE dataset_id='bez' AND effect_semantics <> 'direct'
       AND (try_cast(json_extract_string(source_json,'$.lnFC') AS DOUBLE) IS NULL
       OR NOT isfinite(try_cast(json_extract_string(source_json,'$.lnFC') AS DOUBLE)))""")[0]["n"]
    mapping = []

    def audit_map(label, identifier, expected, status):
        r = store.resolve(identifier)
        actual = sorted({x["gene_id"] for x in r["candidates"]})
        mapping.append(
            dict(
                case=label,
                identifier=identifier,
                expected=sorted(expected),
                actual=actual,
                expected_status=status,
                actual_status=r["status"],
                outcome="Pass" if actual == sorted(expected) and r["status"] == status else "Fail",
            )
        )

    audit_map("exact", "Zm00001d046170", ["Zm00001d046170"], "resolved")
    audit_map("plastid_rbcL", "RBCL", ["ZemaCp032"], "resolved")
    audit_map("unmapped", "WIMP_NO_SUCH_GENE", [], "unknown")
    group_file, group_sheet = FILES["friso"]
    group_source = SourceReader(source).sheet(group_file, group_sheet, 1)
    group_rows = [row for _, row in group_source.iterrows()
                  if feature_key(row["best gene model or group id"]) == feature_key("8.0")]
    imported = store.query("SELECT source_json, effect FROM observations WHERE dataset_id='friso' AND feature_id IN ('8','8.0')")
    if len(group_rows) != 1 or len(imported) != 1:
        raise ValueError("Expected one source and released record for Friso group 8")
    source_row = group_rows[0]
    imported_group = json.loads(imported[0]["source_json"])["group"]
    check("friso.group8_published_effect", float(source_row["log2(BS/M) NSAF"]), imported[0]["effect"])
    mapping.append(dict(
        case="protein_group_source_retention", identifier="friso: group 8.0",
        expected=source_row["group composition"], actual=imported_group,
        outcome="Pass" if source_row["group composition"] == imported_group else "Fail",
    ))
    save_csv(
        output / "calculation-cases.csv",
        [dict(r, expected=json.dumps(r["expected"]), actual=json.dumps(r["actual"])) for r in cases],
        ["case", "expected", "actual", "outcome"],
    )
    cross = defaultdict(set)
    for name in ("B73v4_to_B73v3.tsv", "B73v3_to_B73v4.tsv"):
        with (source / "scripts/cache" / name).open() as h:
            genes = {r["gene_id"] for r in store.query("SELECT gene_id FROM genes WHERE species='Zm'")}
            for a, b in csv.reader(h, delimiter="\t"):
                targets = b.split(",")
                if len(targets) > 4:
                    continue
                for t in targets:
                    if t in genes:
                        cross[a].add(t)
                    if a in genes:
                        cross[t].add(a)
    for label, predicate in [
        ("crosswalk_unique", lambda v: len(v) == 1),
        ("crosswalk_ambiguous", lambda v: len(v) > 1),
    ]:
        for key, expected in sorted(cross.items()):
            if predicate(expected) and key.startswith("GRMZM") and not key.endswith(("_P01", "_P02")):
                audit_map(label, key, expected, "resolved" if len(expected) == 1 else "ambiguous")
                break
        else:
            mapping.append(dict(case=label, outcome="Not run", expected="source crosswalk case", actual=None))
    for left, right in [("PGRL1alpha", "PGRL1beta"), ("tAPX", "sAPX")]:
        a = {r["gene_id"] for r in store.resolve(left)["candidates"]}
        b = {r["gene_id"] for r in store.resolve(right)["candidates"]}
        context = store.relationship_context(sorted(a)) if a and store.manifest.get("relationship_contract") else None
        related = {r["related_gene_id"] for r in context["relationships"]} if context else set()
        mapping.append(
            dict(
                case="paralog_separation",
                identifier=left + " / " + right,
                expected=[],
                actual=sorted(related & b),
                outcome="Not run" if not a or not b else "Fail" if related & b else "Pass",
            )
        )
    save_csv(
        output / "mapping-cases.csv",
        [dict(r, expected=json.dumps(r["expected"]), actual=json.dumps(r["actual"])) for r in mapping],
        ["case", "identifier", "expected", "actual", "expected_status", "actual_status", "outcome"],
    )
    totals = store.query("SELECT method,count(*) n FROM links GROUP BY method ORDER BY method")
    unmapped = store.query(
        "SELECT dataset_id,count(*) n FROM observations ANTI JOIN links USING(observation_id) GROUP BY dataset_id ORDER BY dataset_id"
    )
    numeric_status = aggregate_status(r["outcome"] for r in cases)
    mapping_cases = aggregate_status(r["outcome"] for r in mapping)
    mapping_status = "Fail" if mapping_cases == "Fail" else "Partial"
    try:
        process = subprocess.run([executable("node"), "scripts/validation_plot.mjs"], text=True, capture_output=True, check=False)  # noqa: S603 -- local git and Node qualification commands
        if not process.stdout:
            raise OSError(process.stderr)
        plot = json.loads(process.stdout)
        if process.returncode and plot["status"] != "Fail":
            raise ValueError("Plot audit exited without a valid failure result")
    except OSError as exc:
        plot = dict(status="Not run", reason=str(exc))
    (output / "plot-calculations.json").write_text(json.dumps(plot, indent=2) + "\n")
    summary_status = aggregate_status(
        r["outcome"] for r in cases if r["case"].startswith(("summary.", "empty.", "single.", "curated."))
    )
    return dict(
        status=aggregate_status([numeric_status, mapping_cases, plot["status"]]),
        numeric_status=numeric_status,
        summary_status=aggregate_status([summary_status, plot["status"]]),
        zero_missing_status=aggregate_status(
            r["outcome"] for r in cases if not r["case"].startswith(("summary.", "curated."))
        ),
        plot_status=plot["status"],
        missing_marker_rows_in_release=missing_marker_rows,
        cases=len(cases),
        status_counts=counts,
        mapping=dict(
            status=mapping_status,
            case_status=mapping_cases,
            audited_cases=len(mapping),
            link_methods=totals,
            unmapped_by_dataset=unmapped,
            limitation="Exact/crosswalk/curated/paralog cases and integrity are checked; full biological validation of indirect protein/name mappings is not established.",
        ),
    )


def summary_report(report):
    source = report.get("source", {})
    calc = report.get("calculations", {})
    host = report.get("hosted", {})
    rows = [
        ("source_values", source.get("status", "Not run")),
        ("bs_m_direction", source.get("status", "Not run")),
        ("identifiers", calc.get("mapping", {}).get("status", "Not run")),
        ("zeros_missing", calc.get("zero_missing_status", "Not run")),
        ("summaries", calc.get("summary_status", "Not run")),
        ("hosted_release", host.get("status", "Not run")),
    ]
    return dict(
        schema_version=1,
        release_id=report["release_id"],
        manifest_sha256=report["manifest_sha256"],
        checked_at=report["checked_at"],
        audit_code_sha256=report["audit_code_sha256"],
        status=aggregate_status(status for _, status in rows),
        questions=dict(rows),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["source", "calculations", "hosted", "all"])
    p.add_argument("--release", type=Path, default=Path("releases/current"))
    p.add_argument("--source", type=Path, default=Path("HANDOFF_M-vs-BS_expression_2026-10-29"))
    p.add_argument("--output", type=Path)
    p.add_argument(
        "--ftp-config", type=Path, help="Ignored local credential file; only needed for explicit hosted audit"
    )
    p.add_argument("--url", default="https://wimp.plantenergy.com.au")
    args = p.parse_args()
    release = args.release.resolve()
    validate(release)
    manifest = json.loads((release / "manifest.json").read_text())
    out = args.output or Path("docs/evidence/validation") / manifest["release_id"]
    out.mkdir(parents=True, exist_ok=True)
    report = dict(
        schema_version=1,
        release_id=manifest["release_id"],
        manifest_sha256=sha(release / "manifest.json"),
        code_commit=subprocess.check_output([executable("git"), "rev-parse", "HEAD"], text=True).strip(),  # noqa: S603 -- local git and Node qualification commands
        working_tree_dirty=bool(subprocess.check_output([executable("git"), "status", "--porcelain"], text=True).strip()),  # noqa: S603 -- local git and Node qualification commands
        checked_at=datetime.now(timezone.utc).isoformat(),
    )
    report["audit_code_sha256"] = {
        name: sha(Path(name))
        for name in [
            "scripts/validate_evidence.py",
            "src/wimp/validation_sources.py",
            "src/wimp/validation_hosted.py",
            "scripts/validation_hosted.php",
            "scripts/validation_plot.mjs",
            "src/wimp/adapters.py",
            "src/wimp/service.py",
            "src/wimp/summary_rules.py",
            "src/wimp/december-contributors.json",
            "web/src/scripts/plot.ts",
            "hosting/shared/backend.php",
        ]
    }
    if args.mode in {"source", "all"}:
        report["source"] = source_audit(release, args.source, out)
    if args.mode in {"calculations", "all"}:
        report["calculations"] = calculation_audit(release, args.source, out)
    if args.mode in {"hosted", "all"}:
        from wimp.validation_hosted import hosted_audit

        report["hosted"] = (
            hosted_audit(release, args.ftp_config, args.url, out)
            if args.ftp_config
            else dict(status="Not run", reason="Explicit --ftp-config is required for temporary read-only hosted audit")
        )
    status = aggregate_status(v["status"] for v in report.values() if isinstance(v, dict) and "status" in v)
    report["status"] = status
    report["completed_at"] = datetime.now(timezone.utc).isoformat()
    (out / (args.mode + ".json")).write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if args.mode == "all":
        (out / "summary.json").write_text(json.dumps(summary_report(report), indent=2) + "\n")
    print(json.dumps(dict(status=status, report=str(out / (args.mode + ".json"))), indent=2))
    return 0 if status == "Pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
