"""Small synthetic contract release so CI exercises API behavior without lab data."""

import json
import pytest
from wimp.adapters import DATASETS, adapt
from wimp.build import write


@pytest.fixture(scope="session")
def synthetic_release(tmp_path_factory):
    path = tmp_path_factory.mktemp("contract-release")
    write(
        path / "genes.parquet",
        [
            dict(
                gene_id="ZmTest", species="Zm", assembly="test", description="Synthetic protein", compartment="nuclear"
            ),
            dict(
                gene_id="SvTest", species="Sv", assembly="test", description="Synthetic protein", compartment="nuclear"
            ),
        ],
    )
    write(
        path / "aliases.parquet", [dict(alias="PGR5", gene_id=g, method="curated_symbol") for g in ["ZmTest", "SvTest"]]
    )
    ds = next(d for d in DATASETS if d["dataset_id"] == "denton")
    o = adapt(ds, dict(id="ZmTest", M_mean="1", BS_mean="4", M_se=".1", BS_se=".2", n_sig="4", min_fdr=".001"), 2)
    write(path / "observations/dataset=denton/part.parquet", [o])
    write(path / "links.parquet", [dict(observation_id=o["observation_id"], gene_id="ZmTest", method="direct")])
    write(path / "datasets.parquet", DATASETS)
    (path / "manifest.json").write_text(json.dumps(dict(schema_version=1, release_id="contract", staging=True)))
    return path


def weissmann_reference(path):
    manifest = json.loads((path / "manifest.json").read_text())
    return (manifest["release_id"] == "2026-12-04-annotation-weissmann-07"
            or manifest.get("parent_manifest_sha256") == "d9a40f412f6ce4152d426a3d9850bf9bf5b8cc18d7161dad1e1d7d0608712df4")
