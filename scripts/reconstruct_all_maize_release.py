"""Reconstruct the all-maize policy from authenticated local parents under a new identity."""

import argparse
import json
from pathlib import Path
import shutil
import tempfile

import pandas as pd
import pyarrow.parquet as pq

from audit_phase5_replay import audit
from wimp.build import sha, validate
from wimp.plot_label_catalogue import PlotLabelCatalogue
from wimp.reconcile_observations import materialize
from wimp.release_inventory import finalize

PARENT_SHA = "d9a40f412f6ce4152d426a3d9850bf9bf5b8cc18d7161dad1e1d7d0608712df4"
DONOR_SHA = "608e7fde32b48e26bb7fe2c7337be7f0c219ae8ab0a42c3a7cb640349b1810a3"
TARGET_SHA = "0e29d0e3b8bbfdd16b1977aba27c2be8f525e07efec8bd4452c5fd28d8411969"
AUDIT_SHA = "ea6756b78bdb2b8f8fc4ec5a8c57e37812595b352be4310bd06cfebed6da1f98"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reconstruct(parent, donor, source, output, historical_audit, receipt):
    require(not output.exists() and not receipt.exists(), "Choose new output and receipt paths")
    require(output.name != "2026-12-07-all-maize-pub-v1", "Reconstruction requires a distinct release identity")
    for root, expected in ((parent, PARENT_SHA), (donor, DONOR_SHA)):
        require(sha(root / "manifest.json") == expected, f"Unexpected parent: {root}")
        validate(root)
    require(sha(historical_audit) == AUDIT_SHA, "Historical all-maize audit differs")
    original = json.loads(historical_audit.read_text())
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / output.name
        stage.mkdir()
        manifest = json.loads((donor / "manifest.json").read_text())
        rebuilt = {"links.parquet", "aliases.parquet", "release_inventory.parquet"}
        for name in manifest["files"]:
            if name in rebuilt or name.startswith("observations/"):
                continue
            dest = stage / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(donor / name, dest)
        manifest.update(release_id=output.name, homology_assets_release=output.name)
        materialize(parent, stage, source, manifest, policy="publication-2026-12-07")
        # Materialization uses links and observations from the pinned original parent;
        # the donor supplies the canonical projection of the same ten-plant inference.
        manifest["files"] = finalize(stage)
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        validate(stage)
        report = audit(parent, stage, source, policy_id="publication-2026-12-07", expect_archive_counts=True)
        require(report["passed"], "Reconstructed source audit failed")
        fields = ("source_sha256", "addition_counts", "rebuilt_additions", "removed_parent_links",
                  "unsupported_additions", "missing_expected_additions", "tausta", "borba_orientation", "policy")
        equivalence = {field: report.get(field) == original.get(field) for field in fields}
        require(all(equivalence.values()), "Reconstruction differs from the historical scientific audit")
        calace = "observations/dataset=calace/part.parquet"
        calace_rows = pq.ParquetFile(stage / calace).read().to_pylist()
        raw = pd.read_excel(source / "Calace et al 2021.xlsx", sheet_name="Raw data").set_index("Accession")
        columns = [f"Abundances (Normalized): PC0{i}" for i in range(1, 9)]
        incomplete = [r["observation_id"] for r in calace_rows
                      if raw.loc[json.loads(r["source_json"])["acc"], columns].notna().sum() < 8]
        require(len(calace_rows) == 1376 and len(incomplete) == 233, "Expected all Calace incomplete-replicate observations")
        require(sha(stage / calace) == sha(parent / calace), "Calace source records changed")
        bez = "observations/dataset=bez/part.parquet"
        require(sha(stage / bez) == sha(parent / bez), "Authenticated Bezrutczyk records changed")
        # Rebind presentation metadata only; retain every label and packed family byte.
        labels = donor / "plot-labels.pack"
        PlotLabelCatalogue(labels, json.loads((donor / "manifest.json").read_text())["release_id"])
        with labels.open("rb") as stream:
            header, payload = json.loads(stream.readline()), stream.read()
        header["release_id"] = output.name
        (stage / labels.name).write_bytes(json.dumps(header, separators=(",", ":")).encode() + b"\n" + payload)
        shutil.copytree(donor / "homology", stage / "homology")
        report["equivalence"] = {
            "designated_release_id": "2026-12-07-all-maize-pub-v1", "designated_manifest_sha256": TARGET_SHA,
            "exact_original_delivery_recovered": False, "historical_audit_sha256": AUDIT_SHA,
            "historical_audit_fields_equal": equivalence,
            "calace_observations": 1376, "calace_incomplete_replicate_observations": incomplete, "calace_bytes_preserved": True, "bezrutczyk_bytes_preserved": True,
            "projection_donor_manifest_sha256": DONOR_SHA,
            "scope": "Source-policy and row-level scientific equivalence to the historical audit; original full delivery bytes unavailable.",
        }
        stage.rename(output)
    receipt.parent.mkdir(parents=True, exist_ok=True)
    receipt.write_text(json.dumps(report, indent=2) + "\n")
    print(output.name, sha(output / "manifest.json"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "donor", "source", "output", "historical-audit", "receipt"):
        parser.add_argument("--" + name, required=True, type=Path)
    reconstruct(**vars(parser.parse_args()))
