"""Capture a read-only scientific baseline snapshot of a frozen WIMP release prior to build/replay/alias refactors."""

import argparse
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow.parquet as pq

from wimp.identifiers import ALIAS_KEY_SQL, normalized
from wimp.service import Store, december_summary

ROOT = Path(__file__).resolve().parents[1]
SENTINEL_QUERIES = [
    "PEPC1",
    "PEPC",
    "RBCS",
    "PetC",
    "PGR5",
    "PGRL1alpha",
    "PGRL1beta",
    "rbcL",
    "NiR1",
    "DCT2.1",
    "DCT2.2",
]
PINNED_HISTORICAL_MANIFESTS = {
    "2026-12-04-annotation-weissmann-07": "d9a40f412f6ce4152d426a3d9850bf9bf5b8cc18d7161dad1e1d7d0608712df4",
}


def sha256_file(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _load_observations(release: Path) -> list[dict]:
    rows = []
    for part in sorted(release.glob("observations/*/part.parquet")):
        rows.extend(pq.ParquetFile(part).read().to_pylist())
    return rows


def capture_baseline(release: Path) -> dict:
    release = release.resolve()
    manifest_path = release / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest_sha = sha256_file(manifest_path)

    store = Store(release, pooled=True)
    try:
        public_datasets = set(store.public_dataset_ids)
        all_datasets = [r["dataset_id"] for r in store.query("SELECT dataset_id FROM datasets ORDER BY dataset_id")]
        archived_datasets = sorted(set(all_datasets) - public_datasets)

        # Sentinel resolution and contributor summaries via Store.
        sentinels = {}
        for query in SENTINEL_QUERIES:
            ev = store.evidence([query], ["Sb", "Sv", "Zm"], store.default_datasets, None, related=False)
            res = ev["results"][0]
            points = res.get("points", [])
            direct_eligible = [
                p for p in points
                if p.get("effect_semantics") == "direct"
                and p.get("status") == "observed"
                and p.get("effect") is not None
                and math.isfinite(p["effect"])
                and p.get("effect_display_eligible", True) is not False
            ]
            summary = december_summary(direct_eligible)
            contributor_ids = set(summary["observation_ids"])
            by_species = defaultdict(list)
            for p in points:
                if p["observation_id"] not in contributor_ids:
                    continue
                by_species[p["species"]].append({
                    "observation_id": p["observation_id"],
                    "dataset_id": p["dataset_id"],
                    "feature_id": p["feature_id"],
                    "gene_ids": p.get("gene_ids", []),
                    "effect": p.get("effect"),
                    "q": p.get("q"),
                    "status": p.get("status"),
                    "summary_eligible": p.get("summary_eligible"),
                    "effect_display_eligible": p.get("effect_display_eligible"),
                })
            sentinels[query] = {
                "status": res["status"],
                "resolved_gene_ids": sorted(res.get("seed_genes", [])),
                "point_count": len(points),
                "december_summary": {
                    "mean": summary.get("mean"),
                    "n": summary.get("n"),
                    "datasets": sorted({p["dataset_id"] for p in direct_eligible if p["observation_id"] in contributor_ids}),
                    "observation_ids": sorted(summary.get("observation_ids", [])),
                },
                "contributors_by_species": {sp: sorted(items, key=lambda x: (x["dataset_id"], x["feature_id"]))
                                            for sp, items in sorted(by_species.items())},
            }

        # Read links, observations, and aliases directly for exact structural coverage.
        links_rows = pq.ParquetFile(release / "links.parquet").read().to_pylist()
        obs_to_genes: dict[str, set[str]] = defaultdict(set)
        gene_to_obs: dict[str, set[str]] = defaultdict(set)
        for link in links_rows:
            obs_to_genes[link["observation_id"]].add(link["gene_id"])
            gene_to_obs[link["gene_id"]].add(link["observation_id"])

        observations = _load_observations(release)
        obs_by_id = {row["observation_id"]: row for row in observations}
        obs_by_dataset: dict[str, list[dict]] = defaultdict(list)
        for row in observations:
            obs_by_dataset[row["dataset_id"]].append(row)

        # Per-dataset observation & mapping coverage (including exact / multi-locus / unresolved).
        dataset_coverage = {}
        for ds in sorted(obs_by_dataset):
            rows = obs_by_dataset[ds]
            exact_mapped = sum(1 for r in rows if len(obs_to_genes.get(r["observation_id"], ())) == 1)
            multi_mapped = sum(1 for r in rows if len(obs_to_genes.get(r["observation_id"], ())) > 1)
            unresolved = sum(1 for r in rows if len(obs_to_genes.get(r["observation_id"], ())) == 0)
            dataset_coverage[ds] = {
                "public": ds in public_datasets,
                "observations": len(rows),
                "exact_mapped": exact_mapped,
                "multi_locus_mapped": multi_mapped,
                "unresolved": unresolved,
            }

        # Friso numeric *.0 feature audit & representative rows (Group 8 / 8.0 and 182 / 182.0).
        friso_rows = obs_by_dataset.get("friso", [])
        friso_dot_zero = [r for r in friso_rows if re.fullmatch(r"[0-9]+\.0", str(r["feature_id"]))]
        friso_samples = {}
        for target in ("8.0", "8", "182.0", "182"):
            matched = [r for r in friso_rows if str(r["feature_id"]) == target]
            if matched:
                r = matched[0]
                friso_samples[target] = {
                    "observation_id": r["observation_id"],
                    "feature_id": r["feature_id"],
                    "effect": r["effect"],
                    "m": r["m"],
                    "bs": r["bs"],
                    "linked_genes": sorted(obs_to_genes.get(r["observation_id"], ())),
                }

        # Tausta Section 14 (tausta_p9cm rows with missing M/BS, effect==0, q==1) & measured summary deltas.
        tausta_rows = obs_by_dataset.get("tausta_p9cm", [])
        tausta_s14 = [
            r for r in tausta_rows
            if r.get("m") is None and r.get("bs") is None and r.get("effect") == 0 and r.get("q") == 1
        ]
        tausta_affected = []
        for r in sorted(tausta_s14, key=lambda x: (x.get("source_row") or 0, x["feature_id"])):
            genes = sorted(obs_to_genes.get(r["observation_id"], ()))
            locus_impacts = []
            for gid in genes:
                # Compare December cross-dataset summary mean for this locus with vs without this Tausta row.
                locus_obs = [
                    dict(obs_by_id[oid], gene_ids=[gid]) for oid in sorted(gene_to_obs.get(gid, ()))
                    if oid in obs_by_id
                    and obs_by_id[oid]["dataset_id"] in public_datasets
                    and obs_by_id[oid].get("effect_semantics") == "direct"
                    and obs_by_id[oid].get("status") == "observed"
                    and obs_by_id[oid].get("effect") is not None
                    and math.isfinite(obs_by_id[oid]["effect"])
                    and obs_by_id[oid].get("effect_display_eligible", True) is not False
                ]
                with_row = december_summary(locus_obs)
                without_row = december_summary([o for o in locus_obs if o["observation_id"] != r["observation_id"]])
                mean_with = with_row.get("mean")
                mean_without = without_row.get("mean")
                delta = (
                    round(mean_without - mean_with, 12)
                    if mean_with is not None and mean_without is not None
                    else None
                )
                locus_impacts.append({
                    "gene_id": gid,
                    "mean_including_tausta": mean_with,
                    "n_datasets_including": with_row.get("n"),
                    "mean_excluding_tausta": mean_without,
                    "n_datasets_excluding": without_row.get("n"),
                    "mean_delta_excluding_minus_including": delta,
                })
            tausta_affected.append({
                "observation_id": r["observation_id"],
                "source_row": r.get("source_row"),
                "feature_id": r["feature_id"],
                "status": r.get("status"),
                "summary_eligible": r.get("summary_eligible"),
                "linked_genes": genes,
                "locus_impacts": locus_impacts,
            })

        # Nix ML/HL summary including T1 QC-flagged protein groups and descriptive untested rows.
        nix_summary = {}
        for ds in ("nix2026_ribaq_ml", "nix2026_ribaq_hl"):
            rows = obs_by_dataset.get(ds, [])
            t1_groups = sorted({
                json.loads(r["source_json"]).get("protein_group", r["feature_id"])
                for r in rows
                if r.get("qc_tier") == "T1"
            })
            nix_summary[ds] = {
                "observations": len(rows),
                "display_eligible": sum(1 for r in rows if r.get("effect_display_eligible") is True),
                "summary_eligible": sum(1 for r in rows if r.get("summary_eligible") is True),
                "t1_count": sum(1 for r in rows if r.get("qc_tier") == "T1"),
                "t1_protein_groups": t1_groups,
            }

        # Five documented WIMP q-value rescalings in Calace (2, 8, 76, 105, 952 -> /1000).
        calace_rescalings = []
        for r in obs_by_dataset.get("calace", []):
            src = json.loads(r["source_json"]) if r.get("source_json") else {}
            raw_q_val = src.get("q")
            if raw_q_val in (None, ""):
                continue
            try:
                raw_q = float(raw_q_val)
            except (TypeError, ValueError):
                continue
            if raw_q > 1:
                calace_rescalings.append({
                    "observation_id": r["observation_id"],
                    "feature_id": r["feature_id"],
                    "accession": src.get("acc"),
                    "source_row": r.get("source_row"),
                    "raw_q": raw_q,
                    "rescaled_q": r.get("q"),
                    "p": r.get("p"),
                    "effect": r.get("effect"),
                    "significance": r.get("significance"),
                })
        calace_rescalings.sort(key=lambda x: (x["raw_q"], x["feature_id"]))

        # Alias table audit + A-alpha-beta baseline check.
        alias_rows = pq.ParquetFile(release / "aliases.parquet").read().to_pylist()
        alias_by_method = dict(sorted(Counter(r["method"] for r in alias_rows).items()))
        bare_friso_numeric = sum(
            1 for r in alias_rows
            if r["method"] == "source_feature" and re.fullmatch(r"[0-9]+\.0", str(r["alias"]))
        )
        namespaced_friso_numeric = sum(
            1 for r in alias_rows
            if r["method"] == "namespaced_source_feature" and re.fullmatch(r"friso:[0-9]+\.0", str(r["alias"]))
        )
        sql_alpha_beta = store.query(
            f"SELECT {ALIAS_KEY_SQL} AS k FROM (VALUES ('A-alpha-beta')) AS t(alias)"  # noqa: S608 -- fixed SQL constant
        )[0]["k"]

        return {
            "schema_version": 1,
            "captured_for": "Phases B-D scientific regression baseline (Steps 3-6)",
            "release_id": manifest["release_id"],
            "manifest_sha256": manifest_sha,
            "pinned_historical_manifests": PINNED_HISTORICAL_MANIFESTS,
            "counts": {
                "all_datasets": len(all_datasets),
                "public_datasets": len(public_datasets),
                "archived_datasets": len(archived_datasets),
                "observations": len(observations),
                "genes": pq.ParquetFile(release / "genes.parquet").metadata.num_rows,
                "links": len(links_rows),
                "aliases": len(alias_rows),
            },
            "public_datasets": sorted(public_datasets),
            "archived_datasets": archived_datasets,
            "dataset_coverage": dataset_coverage,
            "sentinels": sentinels,
            "friso_numeric_audit": {
                "dot_zero_observation_count": len(friso_dot_zero),
                "bare_source_feature_dot_zero_aliases": bare_friso_numeric,
                "namespaced_friso_dot_zero_aliases": namespaced_friso_numeric,
                "samples": friso_samples,
            },
            "tausta_section14_audit": {
                "affected_row_count": len(tausta_affected),
                "rows": tausta_affected,
            },
            "nix_audit": nix_summary,
            "five_documented_wimp_q_value_rescalings": {
                "count": len(calace_rescalings),
                "rows": calace_rescalings,
            },
            "alias_audit": {
                "by_method": alias_by_method,
                "identifier_key_baseline": {
                    "input": "A-alpha-beta",
                    "python_normalized": normalized("A-alpha-beta"),
                    "duckdb_alias_key_sql": sql_alpha_beta,
                },
            },
        }
    finally:
        store.close()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--release",
        type=Path,
        default=ROOT / "releases/2026-12-02-expression-deed24c3046dd8c8",
        help="Path to the frozen release directory to snapshot",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "docs/evidence/scientific-baseline-2026-12-07.json",
        help="Output JSON path for the read-only baseline snapshot",
    )
    args = parser.parse_args()
    snapshot = capture_baseline(args.release)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(snapshot, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(
        f"Captured scientific baseline for {snapshot['release_id']} "
        f"(manifest={snapshot['manifest_sha256'][:12]}, "
        f"obs={snapshot['counts']['observations']}, "
        f"tausta_s14={snapshot['tausta_section14_audit']['affected_row_count']}, "
        f"friso_dot_zero={snapshot['friso_numeric_audit']['dot_zero_observation_count']}, "
        f"calace_rescalings={snapshot['five_documented_wimp_q_value_rescalings']['count']}) -> {args.output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
