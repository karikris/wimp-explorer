"""Compare original source rows, the frozen expression parent and its annotation child."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import sqlite3
from collections import Counter, defaultdict
from pathlib import Path

import openpyxl
import pyarrow.parquet as pq
import xlrd

from wimp.service import Store, december_summary


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def observations(root, ds):
    rows = {}
    partition = root / "observations" / ("dataset=" + ds)
    if not partition.is_dir():
        partition = root / "observations" / ds
    for path in sorted(partition.glob("*.parquet")):
        for row in pq.ParquetFile(path).read().to_pylist():
            rows[row["observation_id"]] = row
    if not rows:
        raise ValueError(f"Missing observations for {ds}")
    return rows


def links(root):
    result = defaultdict(set)
    for row in pq.read_table(root / "links.parquet").to_pylist():
        result[row["observation_id"]].add(row["gene_id"])
    return result


def borba(source):
    book = openpyxl.load_workbook(source, read_only=True, data_only=True)
    sheet = book["Supp_Table2"].values
    next(sheet)
    columns = next(sheet)
    idx = [columns.index(f"{ct}10-{i}") for ct in ("M", "BS") for i in range(1, 4)]
    tpm = {r[0]: (i, sum(r[j] for j in idx[:3]), sum(r[j] for j in idx[3:])) for i, r in enumerate(sheet, 3)}
    sheet = book["Supp_Table3"].values
    next(sheet)
    cols = next(sheet)
    models = {}
    concordance = Counter()
    for line, values in enumerate(sheet, 3):
        row = dict(zip(cols, values, strict=True))
        if row["Time-point"] != 10:
            continue
        name = row["Gene identifier"]
        key = name if name in tpm else name[:-1]
        src_row, m, bs = tpm[key]
        effect = row["log2FoldChange"]
        concordance["same" if effect * (m - bs) > 0 else "opposite_or_tied"] += 1
        if key in models:
            raise ValueError(f"Duplicate Borba feature {key}")
        models[key] = (line, src_row, effect, row["p-adj"])
    book.close()
    return models, concordance


def tausta(source):
    with xlrd.open_workbook(str(source), on_demand=True) as book:
        sheet = book.sheet_by_name("Tausta_2014")
        header = sheet.row_values(0)
        cols = [
            header.index(c)
            for c in ("M.Section_14_tpm", "BS.Section_14_tpm", "BS.vs.M.Section14_logFC", "BS.vs.M.Section14_FDR")
        ]
        results = {}
        for i in range(1, sheet.nrows):
            m, bs, value, fdr = [sheet.cell_value(i, j) for j in cols]
            if m in ("", "NA") and bs in ("", "NA") and value == 0:
                results[i + 1] = (sheet.cell_value(i, 0), value, fdr)
        return results


def friso(source):
    with xlrd.open_workbook(str(source), on_demand=True) as book:
        sheet = book.sheet_by_name("Supplemental-table_3")
        cols = [str(v).strip() for v in sheet.row_values(1)]
        feature, members = (cols.index(k) for k in ("best gene model or group id", "group composition"))
        return {
            str(sheet.cell_value(i, feature)): (i + 1, sheet.cell_value(i, members))
            for i in range(2, sheet.nrows)
            if sheet.cell_type(i, feature) == xlrd.XL_CELL_NUMBER
        }


def trace(root, run):
    proof = json.loads((root / "inference/release.json").read_text())
    pair = ("SEVIR.1G000100", "Sobic.003G328100")
    results = run / "input/OrthoFinder/Results_cohort"
    files = {
        "inputs": run / "verified-inputs.json",
        "index": run / "candidate/evolution/evolution.sqlite",
        "native_log": results / "Log.txt",
        "output": results / "Orthologs/Sv.tsv.gz",
        "pair_audit": root / "relationship-audit/ortholog-pairs.csv",
    }
    hashes = {k: sha(v) for k, v in files.items()}
    for key, field in (
        ("inputs", "input_receipt_sha256"),
        ("index", "index_sha256"),
        ("native_log", "native_log_sha256"),
    ):
        if hashes[key] != proof[field]:
            raise ValueError(f"Orthology checksum differs: {key}")
    for row in json.loads(files["inputs"].read_text())["inputs"]:
        species = row["species"]
        seq = run / f"input/{species}.fa"
        hashes[species] = sha(seq)
        if hashes[species] != row["sha256"]:
            raise ValueError(f"Input proteome differs: {species}")
    with gzip.open(files["output"], "rt") as src:
        record = next(
            r
            for r in csv.DictReader(src, delimiter="\t")
            if r["Species"] == "Sb" and pair[0] in r["Sv"].split(", ") and pair[1] in r["Orthologs"].split(", ")
        )
    with files["pair_audit"].open() as f:
        release_edge = next(r for r in csv.DictReader(f) if (r["gene_a"], r["gene_b"]) == pair)
    with sqlite3.connect(f"file:{root}/annotations.sqlite?mode=ro", uri=True) as db:
        if not (db.execute("SELECT 1 FROM ann_edge WHERE a=? AND b=?", pair).fetchone()):
            raise ValueError("Validation failed: db.execute('SELECT 1 FROM ann_edge WHERE a=? AND b=?', pair).fetchone()")
    if not (release_edge["current_type"] == "ortholog" and run.name == proof["run_id"]):
        raise ValueError("Validation failed: release_edge['current_type'] == 'ortholog' and run.name == proof['run_id']")
    return dict(run=run.name, hashes=hashes, native=record, release=release_edge)


def reconcile(source, parent, candidate, run, output):
    output.mkdir(parents=True, exist_ok=False)
    before, after = links(parent), links(candidate)
    manifest = json.loads((candidate / "manifest.json").read_text())
    inputs = {
        k: source / v
        for k, v in dict(
            tausta="Denton 2017.xls",
            borba="Datasets/Borba et al 2023/Borba et al 2023.xlsx",
            majeran="Majeran et al 2008/SupplementalTables1-2-3-4-5-6-7-8-revised.xls",
            friso="Frisio et al 2010/152694supplemental_tables-submit.xls",
            calace="Calace et al 2021.xlsx",
            extraction="scripts/extract_sources.py",
            uncertainty="scripts/extract_core.py",
            forward="scripts/cache/B73v3_to_B73v4.tsv",
            reverse="scripts/cache/B73v4_to_B73v3.tsv",
        ).items()
    }
    hashes = {k: sha(p) for k, p in inputs.items()}
    maps = defaultdict(set)
    for direction in ("forward", "reverse"):
        with inputs[direction].open() as handle:
            for a, many in csv.reader(handle, delimiter="\t"):
                for b in many.split(","):
                    old, new = (a, b) if direction == "forward" else (b, a)
                    if old.startswith(("AF", "AY", "EF")) and new:
                        maps[old].add(new)
    tausta_rows = tausta(inputs["tausta"])
    borba_rows, concordance = borba(inputs["borba"])
    groups = friso(inputs["friso"])
    with xlrd.open_workbook(str(inputs["majeran"]), on_demand=True) as book:
        sheet = book.sheet_by_name("supplemental table 7")
        majeran = {str(sheet.cell_value(i, 0)).strip(): i + 1 for i in range(2, sheet.nrows)}
    with xlrd.open_workbook(str(inputs["tausta"]), on_demand=True) as book:
        sheet = book.sheet_by_name("Denton_2016")
        header = sheet.row_values(0)
        cols = [header.index(f"BS.vs.M.Slice_{i}_FDR") for i in range(1, 6)]
        denton_counts = {}
        for i in range(1, sheet.nrows):
            values = [sheet.cell_value(i, col) for col in cols]
            if not (all(isinstance(v, float) and 0 <= v <= 1 for v in values)):
                raise ValueError('Validation failed: all((isinstance(v, float) and 0 <= v <= 1 for v in values))')
            denton_counts[i + 1] = (sheet.cell_value(i, 0), sum(v < 0.05 for v in values))
    coverage, counts, queries = {}, Counter(), set()
    with gzip.open(output / "rows-v1.csv.gz", "wt", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            (
                "study",
                "observation",
                "source_feature",
                "source_row",
                "classification",
                "parent_loci",
                "candidate_loci",
                "details",
            )
        )
        for ds in manifest["public_datasets"]:
            obs, old = observations(candidate, ds), observations(parent, ds)
            if not (obs.keys() == old.keys()):
                raise ValueError('Validation failed: obs.keys() == old.keys()')
            tally = Counter()
            for oid, row in obs.items():
                feature, line = row["feature_id"], row["source_row"]
                was, now = before[oid], after[oid]

                def record(kind, details, original_line=line, ds=ds, oid=oid, feature=feature, was=was, now=now):
                    writer.writerow(
                        (
                            ds,
                            oid,
                            feature,
                            original_line,
                            kind,
                            "|".join(sorted(was)),
                            "|".join(sorted(now)),
                            json.dumps(details, sort_keys=True),
                        )
                    )
                    counts[kind] += 1

                tally["total"] += 1
                tally["linked" if now else "unlinked"] += 1
                tally["multi_locus_linked"] += len(now) > 1
                if not was and row["species"] == "Zm" and feature in maps:
                    targets = maps[feature]
                    classification = (
                        "accepted"
                        if len(targets) == 1 and targets == now
                        else "ambiguous"
                        if len(targets) > 1
                        else "unrecovered"
                    )
                    record(classification, sorted(targets))
                    tally[classification] += 1
                    queries.update(now)
                if ds == "tausta_p9cm" and line in tausta_rows:
                    key, value, fdr = tausta_rows[line]
                    if ((key, value, fdr) != (feature, 0, 1) or row["q"] != fdr
                            or row["effect"] is not None or row["summary_eligible"] or row["status"] != "unavailable"):
                        raise ValueError(f"Tausta unresolved fit incorrectly represented: {oid}")
                    record(
                        "zero_fit_unresolved",
                        {k: row[k] for k in ("status", "effect_origin", "effect", "q", "m", "bs", "summary_eligible")},
                    )
                    queries.update(now)
                if ds == "borba_10h" and feature in borba_rows:
                    model_line, tpm_line, coeff, q = borba_rows[feature]
                    if not (math.isclose(row["q"], q, rel_tol=1e-12) and math.isclose(
                        -coeff, float(json.loads(row["source_json"])["log2_BS_M_deseq2"]), rel_tol=1e-12
                    )):
                        raise ValueError("Validation failed: math.isclose(row['q'], q, rel_tol=1e-12) and math.isclose(-coeff, float(json.loads(row['source_json'])['log2_BS_M_deseq2']), rel_tol=1e-12)")
                    if not (row["effect"] == old[oid]["effect"] and (
                        row["effect"] is None or math.isclose(row["effect"], -coeff, rel_tol=1e-12)
                    )):
                        raise ValueError("Validation failed: row['effect'] == old[oid]['effect'] and (row['effect'] is None or math.isclose(row['effect'], -coeff, rel_tol=1e-12))")
                    if not (row["sign_flipped"] and q < 0.01 and row["significance"] == "significant"):
                        raise ValueError("Validation failed: row['sign_flipped'] and q < 0.01 and (row['significance'] == 'significant')")
                    record(
                        "source_M_over_BS_negated_once",
                        dict(
                            TPM_row=tpm_line,
                            source=coeff,
                            public=row["effect"],
                            q=q,
                            prior_flipped=old[oid]["sign_flipped"],
                        ),
                        model_line,
                    )
                if ds == "friso" and feature in groups:
                    workbook_row, composition = groups[feature]
                    if not (json.loads(row["source_json"])["group"] == str(composition)):
                        raise ValueError("Validation failed: json.loads(row['source_json'])['group'] == str(composition)")
                    record(
                        "numeric_protein_group",
                        dict(original_number=int(float(feature)), composition=composition),
                        workbook_row,
                    )
                if ds == "majeran08":
                    record("linked_membrane_feature" if now else "no_reviewed_membrane_link", {}, majeran[feature])
                if ds == "denton":
                    if not (denton_counts[line] == (feature, int(json.loads(row["source_json"])["n_sig"]))):
                        raise ValueError("Validation failed: denton_counts[line] == (feature, int(json.loads(row['source_json'])['n_sig']))")
                    counts["denton_call_changed"] += old[oid]["significance"] != row["significance"]
                    counts["denton_count_" + str(json.loads(row["source_json"]).get("n_sig"))] += 1
            coverage[ds] = dict(tally)
    queries.update(["ZemaCp092", "PetC", "PGR5", "SEVIR.4G143500", "SEVIR.1G016600", "SEVIR.3G276100"])
    replay = {}
    for label, root in (("before", parent), ("after", candidate)):
        store = Store(root)
        results = store.evidence(sorted(queries), ["Zm", "Sb", "Sv"], store.manifest["default_datasets"], None)[
            "results"
        ]
        replay[label] = {}
        for r in results:
            summary = r["summary"].copy()
            if label == "after":
                flagged = [
                    p for p in r["points"] if p["dataset_id"] == "tausta_p9cm" and p["source_row"] in tausta_rows
                ]
                if flagged:
                    ids = {p["observation_id"] for p in flagged}
                    summary["unresolved_contributors"] = sorted(ids.intersection(summary["observation_ids"]))
                    summary["sensitivity_if_excluded"] = december_summary(
                        [p for p in r["points"] if p["observation_id"] not in ids]
                    )
            replay[label][r["input"]] = summary
    report = dict(
        schema_version=1,
        inputs=hashes,
        parent_manifest=sha(parent / "manifest.json"),
        candidate_manifest=sha(candidate / "manifest.json"),
        coverage=coverage,
        counts=dict(counts),
        borba_source_sign_vs_M_minus_BS=dict(concordance),
        orthology=trace(candidate, run),
    )
    (output / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
    (output / "queries.json").write_text(json.dumps(replay, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "parent", "candidate", "run", "output"):
        parser.add_argument("--" + arg, required=True, type=Path)
    reconcile(**vars(parser.parse_args()))
