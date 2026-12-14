import gzip
import json
import os
import shutil
import subprocess

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from wimp.relationships import REFERENCE_RUN, Relationships, classify, annotate


@pytest.fixture
def family():
    return dict(
        group_id=f"{REFERENCE_RUN}:OG1",
        run_id=REFERENCE_RUN,
        genes=[dict(gene_id=g, species=s) for g, s in [("a", "Zm"), ("a2", "Zm"), ("b", "Sv"), ("c", "Sb")]],
        orthologs=[dict(source_genes=["a"], target_genes=["b"], relation="1:1")],
        duplications=[dict(node="n0", support=0.2, kind="Terminal", left=["a", "b"], right=["a2"])],
    )


def test_relationships_preserve_all_genes_and_support(family):
    rows = classify(family, "a")
    assert {r["gene_id"]: r["relationship_type"] for r in rows} == {
        "a": "query",
        "a2": "paralog",
        "b": "ortholog",
        "c": "family_member_unresolved",
    }
    assert rows[1]["duplication_evidence"][0]["support"] == 0.2


def test_compact_sidecars_multi_seed(tmp_path, family):
    pq.write_table(
        pa.Table.from_pylist([dict(gene_id=g["gene_id"], group_id=family["group_id"]) for g in family["genes"]]),
        tmp_path / "evolution_members.parquet",
    )
    pq.write_table(
        pa.Table.from_pylist([dict(group_id=family["group_id"], payload=gzip.compress(json.dumps(family).encode()))]),
        tmp_path / "evolution_groups.parquet",
    )
    result = Relationships(tmp_path).expand(["a", "a2"])
    assert result["gene_ids"] == ["a", "a2", "b"]
    assert "c" in {r["gene_id"] for r in result["typed_relationships"]}
    assert all(r["related_gene_id"] != "a2" for r in result["relationships"])
    genes = [dict(g) for g in family["genes"]]
    annotate(genes, result, ["a", "a2"])
    assert len(genes[2]["relationship_by_seed"]) == 2
    assert genes[1]["relationship"] == "query / curated locus"


def test_php_classifier_matches_python(family):
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("Supply PHP_BIN for runtime parity")
    code = "require 'hosting/shared/relationships.php';$p=json_decode(stream_get_contents(STDIN),true);echo json_encode(\\Wimp\\Shared\\classifyFamily($p,'a'));"
    actual = json.loads(subprocess.check_output([php, "-r", code], input=json.dumps(family).encode()))
    assert actual == classify(family, "a")


def test_unknown_gene_is_not_assigned_a_family(tmp_path, family):
    pq.write_table(
        pa.Table.from_pylist([dict(gene_id="a", group_id=family["group_id"])]), tmp_path / "evolution_members.parquet"
    )
    pq.write_table(
        pa.Table.from_pylist([dict(group_id=family["group_id"], payload=gzip.compress(json.dumps(family).encode()))]),
        tmp_path / "evolution_groups.parquet",
    )
    result = Relationships(tmp_path).expand(["unknown"])
    assert result["gene_ids"] == ["unknown"]
    assert result["typed_relationships"] == []


def test_family_membership_does_not_expand_expression(tmp_path, family):
    pq.write_table(pa.Table.from_pylist([dict(gene_id=g['gene_id'],group_id=family['group_id']) for g in family['genes']]),tmp_path/'evolution_members.parquet')
    pq.write_table(pa.Table.from_pylist([dict(group_id=family['group_id'],payload=gzip.compress(json.dumps(family).encode()))]),tmp_path/'evolution_groups.parquet')
    result=Relationships(tmp_path).expand(['a'])
    assert result['gene_ids']==['a','b']
    assert {r['gene_id'] for r in result['typed_relationships']}=={'a','a2','b','c'}


def test_conflicting_names_require_exact_identifiers():
    from wimp.relationships import curated_name_review
    aliases=[dict(alias='AOX1A',gene_id='a',method='curated_symbol'),dict(alias='aox1a',gene_id='b',method='curated_symbol'),dict(alias='safe',gene_id='a',method='curated_symbol'),dict(alias='a',gene_id='a',method='direct')]
    members=[dict(gene_id='a',group_id='run:OG1'),dict(gene_id='b',group_id='run:OG2')]
    assert curated_name_review(aliases,members)=={'aox1a':{'run:OG1':['a'],'run:OG2':['b']}}
