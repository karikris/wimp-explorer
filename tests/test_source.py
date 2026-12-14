"""Optional local scientific regression; raw inputs are never required by public CI."""

import os
import json
from pathlib import Path
import pytest

SOURCE = Path(os.environ.get("WIMP_SOURCE", "HANDOFF_M-vs-BS_expression_2026-10-29"))
STAGING = Path(os.environ.get("WIMP_TEST_RELEASE", ".local/staging"))
pytestmark = pytest.mark.skipif(
    not SOURCE.exists() or not STAGING.exists(), reason="Local scientific inputs unavailable"
)


def test_published_workbook_effects():
    import openpyxl
    from wimp.build import connect
    from wimp.adapters import DATASETS

    con = connect(STAGING)
    labels = {d["label"]: d["dataset_id"] for d in DATASETS}
    labels.update({"Chotewutmontri 2023 RNA-seq":"chote_rna", "Chotewutmontri 2023 Ribo-seq":"chote_ribo"})
    lookup = {}
    for ds, feat, effect in con.execute(
        "SELECT dataset_id,feature_id,effect FROM observations WHERE effect IS NOT NULL"
    ).fetchall():
        lookup.setdefault((ds, feat.lower()), []).append(effect)
    checked = 0
    failures = []
    rows = openpyxl.load_workbook(SOURCE / "Cross-species_M-vs-BS_expression.xlsx", read_only=True, data_only=True)[
        "M vs BS Summary"
    ].values
    for r in list(rows)[4:]:
        ds = labels.get(r[1])
        locus = str(r[3])
        value = r[11]
        if ds is None or ds in ("bez", "friso") or not isinstance(value, (int, float)):
            continue
        values = lookup.get((ds, locus.lower()), [])
        if not values:
            continue
        checked += 1
        if not any(abs(x - value) < 0.0052 for x in values):
            failures.append((ds, locus, value, values))
    assert checked > 900, checked
    assert not failures, failures[:15]


def test_release_integrity_and_marker_grain():
    from wimp.build import connect, validate

    validate(STAGING)
    con = connect(STAGING)
    manifest = json.loads((STAGING / "manifest.json").read_text())
    expected = manifest.get("bezrutczyk_reanalysis", {}).get("gene_count", 5799)
    assert con.execute("SELECT count(*) FROM observations WHERE dataset_id='bez'").fetchone()[0] == expected
    assert con.execute("SELECT count(*) FROM observations WHERE dataset_id LIKE '%aplfq%'").fetchone()[0] == 0
    assert (
        con.execute("SELECT count(*) FROM observations WHERE effect IS NOT NULL AND NOT isfinite(effect)").fetchone()[0]
        == 0
    )


@pytest.mark.skipif(not (STAGING / "evolution_groups.parquet").exists(), reason="Authoritative 10-plant homology release required")
def test_known_paralog_separation():
    from wimp.service import Store

    s = Store(STAGING)
    if not s.manifest.get("relationship_contract"):
        pytest.skip("Release lacks relationship_contract")
    for left, right in [("PGRL1alpha", "PGRL1beta"), ("tAPX", "sAPX")]:
        a = {x["gene_id"] for x in s.resolve(left)["candidates"]}
        b = {x["gene_id"] for x in s.resolve(right)["candidates"]}
        context = s.relationship_context(sorted(a)) if a else None
        related = {r["related_gene_id"] for r in context["relationships"]} if context else set()
        assert not related.intersection(b)


def test_curated_rbcl_and_pepc_names_preserve_protein_identity():
    import json
    from wimp.service import Store

    if not json.loads((STAGING / "manifest.json").read_text()).get("naming_registry_sha256"):
        pytest.skip("Named release required")
    s = Store(STAGING)
    r = s.evidence(["RBCL", "PEPC1"], ["Zm", "Sb", "Sv"], [d["dataset_id"] for d in s.datasets], None)
    rbcl, pepc = r["results"]
    assert rbcl["status"] == "resolved" and rbcl["seed_genes"] == ["ZemaCp032"]
    proteins = [p for p in rbcl["points"] if p["dataset_id"] != "bez"]
    assert {p["dataset_id"] for p in proteins} == {"friso", "majeran05", "majeran08"} - set(s.manifest.get("retired_datasets", []))
    assert all("ATCG00490" in json.dumps(p["source_json"]) for p in proteins)
    for point in rbcl["points"]:
        if point["dataset_id"] == "bez":
            assert point["source_json"]["Gene_ID_B73v4"] == "ZemaCp032"
    assert all(p["gene_ids"] == ["ZemaCp032"] for p in rbcl["points"])
    assert pepc["status"] == "resolved" and pepc["seed_genes"] == ["Zm00001d046170"]
    assert pepc["points"]


def test_calace_two_replicates_in_either_cell_type_report_abundance():
    import pandas as pd
    from wimp.build import connect

    raw = pd.read_excel(SOURCE / "Calace et al 2021.xlsx", sheet_name="Raw data").set_index("Accession")
    with connect(STAGING) as con:
        for accession, feature, cell in [
            ("A0A4U6VYE6", "Sevir.2G314600", "BS"),
            ("A0A4U6W6U7", "Sevir.2G444200", "M"),
        ]:
            means = []
            for tissue, samples in [("M", range(5, 9)), ("BS", range(1, 5))]:
                columns = [f"Abundances (Normalized): PC0{i}" for i in samples]
                values = pd.to_numeric(raw.loc[accession, columns]).dropna()
                assert len(values) == (2 if tissue == cell else 0)
                means.append(pytest.approx(values.mean()) if len(values) else None)
            rows = con.execute(
                "SELECT m, bs, effect, p, q, summary_eligible FROM observations "
                "WHERE dataset_id='calace' AND feature_id=?", [feature]
            ).fetchall()
            assert rows == [(*means, None, None, None, False)]
