from pathlib import Path

import pytest

from wimp.plot_labels import Candidate, Label, PRIORITY, code_key, inherit, local_label, short_token, standardise


def candidates(*pairs):
    out = {}
    for source, code in pairs:
        out.setdefault(source, {})[code] = Candidate(code, source, code, source + "/row")
    return out


def reject_issue(*details):
    pytest.fail(str(details))


@pytest.mark.parametrize("higher,lower", list(zip(PRIORITY[:-2], PRIORITY[1:-1], strict=True)))
def test_short_names_use_source_priority_independently_of_import_order(higher, lower):
    pairs = [(higher, "ABC1"), (lower, "ABC2")]
    for ordered in (pairs, reversed(pairs)):
        label = local_label(candidates(*ordered), "OG1", {}, reject_issue)
        assert (label.code, label.assignment.source) == ("ABC1", higher)


def test_short_names_distinguish_explicit_codes_from_descriptions_and_accessions():
    for raw in ("PGRL1beta", "RBCS1A", "DCT2.1", "PHT2;1", "PetC", "NF-YA"):
        assert short_token(raw) == raw
    assert short_token("RBCS |", assembly=True) == "RBCS"
    for raw in (
        "",
        "protein",
        "NF-Y subunit A",
        "RBCS | unnamed protein",
        "ARF family",
        "AT1G67090",
        "A0A4U6VG20",
        "Zm00001d034904",
        "SEVIR.3G276100",
        "IDP123",
        "EC 1.1.1.1",
        "OG0000001",
    ):
        assert short_token(raw) is None
    assert short_token("green", assembly=True) is None
    assert code_key("pgrl1BETA") == code_key("PGRL1β")
    assert len({code_key(code) for code in ("RBCS", "RBCS1A", "PGRL1α", "PGRL1β", "DCT2.1", "DCT21")}) == 6


def test_family_spelling_requires_matching_code_and_preserves_assignment():
    pool = {
        "maize": candidates(("RefGen_5", "pgr5")),
        "setaria": candidates(("Nix", "PGR5")),
        "other": candidates(("RefGen_5", "pgr5")),
        "copy": candidates(("Nix", "PGR5B")),
    }
    groups = dict(maize="OG1", setaria="OG1", other="OG2", copy="OG1")
    labels = {g: local_label(c, groups[g], {}, reject_issue) for g, c in pool.items()}
    standardise(labels, pool, groups, {}, reject_issue)
    assert labels["maize"].code == "PGR5" and labels["maize"].assignment.raw == "pgr5"
    assert "setaria" in labels["maize"].spelling
    assert labels["other"].code == "pgr5" and labels["copy"].code == "PGR5B"


def test_one_hop_consensus_and_reviewed_subtype():
    rule = {"pgrl1beta": {"code": "PGRL1β", "broad_code": "PGRL1", "evidence": "curated β records"}}
    pool = candidates(("Nix", "PGRL1"), ("WIMP curated", "PGRL1beta"))
    native = local_label(pool, "OG", {"OG": rule}, reject_issue)
    assert (native.code, native.assignment.source, native.refinement.source) == ("PGRL1β", "Nix", "WIMP curated")
    broad = local_label(candidates(("Mercator4", "PGRL1")), "OG", {}, reject_issue)
    donors = {"sv": native, "sb": native}
    label = inherit("maize", broad, donors, donors, rule, reject_issue)
    assert (label.code, label.donors, label.refinement.source) == ("PGRL1β", ("sb", "sv"), "Mercator4")
    assert not inherit("other", Label(), ["maize"], {"maize": label}, rule, reject_issue).code
    assert inherit("maize", broad, [], donors, rule, reject_issue) == broad
    specific = local_label(candidates(("MaizeGDB v4", "PGRL1A")), "OG", {}, reject_issue)
    assert inherit("maize", specific, donors, donors, rule, reject_issue) == specific
    warnings = []
    donors["sb"] = specific
    assert not inherit("maize", Label(), donors, donors, rule, lambda *args: warnings.append(args)).code
    assert warnings[0][0] == "direct donors disagree"


def test_conflicting_source_codes_are_reviewed_before_any_lower_source():
    events = []
    label = local_label(
        candidates(("Nix", "ABC1"), ("Nix", "ABC2"), ("Mercator4", "ABC2")), "OG", {}, lambda *args: events.append(args)
    )
    assert not label.code and events == [("conflicting source codes", "Nix", "ABC1 | ABC2")]


def test_release_pack_keeps_verified_copy_and_direct_seed_evidence_separate(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    from build_plot_labels import write_pack
    from wimp.plot_label_catalogue import PlotLabelCatalogue

    path = tmp_path / "plot-labels.pack"
    labels = {key: Label(code=code) for key, code in (("setaria", "PetC"), ("maize1", "ris1"), ("maize2", ""))}
    revision = "a" * 64
    write_pack(path, "release-A", labels, revision, {"maize1": ("v5-one", "ris1")})
    with pytest.raises(ValueError, match="release or index"):
        PlotLabelCatalogue(path, "release-B")
    catalogue = PlotLabelCatalogue(path, "release-A")
    assert catalogue.revision == revision
    genes = [
        {"gene_id": "maize1", "relationship_by_seed": [
            {"relationship_type": "ortholog", "source_gene": "setaria"},
            {"relationship_type": "paralog", "source_gene": "maize2"},
        ]},
        {"gene_id": "maize2", "relationship_by_seed": []},
        {"gene_id": "setaria"},
    ]
    catalogue.attach(genes)
    assert genes[0]["refgen_v5_symbol"] == "ris1"
    assert genes[0]["direct_orthologue_of"] == ["setaria"]
    assert genes[1] == {"gene_id": "maize2", "relationship_by_seed": [], "plot_code": None, "direct_orthologue_of": []}
    assert genes[2] == {"gene_id": "setaria", "plot_code": "PetC"}
    with pytest.raises(KeyError):
        catalogue.attach([{"gene_id": "unknown"}])


def test_pack_reader_parity(tmp_path, monkeypatch):
    import json
    import os
    import shutil
    import subprocess
    from wimp.plot_label_catalogue import PlotLabelCatalogue

    root = Path(__file__).resolve().parents[1]
    monkeypatch.syspath_prepend(str(root / "scripts"))
    from build_plot_labels import write_pack

    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP CLI required for cross-reader comparison")
    path = tmp_path / "plot-labels.pack"
    write_pack(path, "release", {"maize": Label(code="α"), "empty": Label()}, "a" * 64, {"maize": ("v5", "α")})
    code = r"""require $argv[1]; try {
        $reader = new \Wimp\Shared\PlotLabels($argv[2], $argv[3]);
        echo json_encode($reader->attach(json_decode($argv[4], true)));
    } catch (Throwable $e) {exit(2);}"""

    def read(rows, release="release"):
        result = subprocess.run([php, "-r", code, str(root / "hosting/shared/plot-labels.php"), str(path),
                                 release, json.dumps(rows)], capture_output=True, check=False)
        return json.loads(result.stdout) if result.returncode == 0 else result.returncode

    rows = [{"gene_id": "maize", "relationship_by_seed": None}, {"gene_id": "empty"}]
    expected = [dict(rows[0], refgen_v5_symbol="α", plot_code="α"), dict(rows[1], plot_code=None)]
    assert read(rows) == expected
    reader = PlotLabelCatalogue(path, "release")
    reader.attach(rows)
    assert rows == expected
    assert read([{"gene_id": "absent"}]) == 2
    with pytest.raises(KeyError):
        reader.attach([{"gene_id": "absent"}])
    assert read([], "wrong-release") == 2
    with pytest.raises(ValueError):
        PlotLabelCatalogue(path, "wrong-release")
    header, payload = path.read_bytes().split(b"\n", 1)
    header = dict(json.loads(header), format=True)
    path.write_bytes(json.dumps(header).encode() + b"\n" + payload)
    assert read([]) == 2
    with pytest.raises(ValueError):
        PlotLabelCatalogue(path, "release")


def test_partial_label_pack_fails_availability(synthetic_release, tmp_path, monkeypatch):
    from fastapi.testclient import TestClient
    from wimp.api import app

    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    from build_plot_labels import write_pack
    pack = tmp_path / "partial.pack"
    write_pack(pack, "contract", {"SvTest": Label()}, "b" * 64, {})
    monkeypatch.setenv("WIMP_RELEASE", str(synthetic_release))
    monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
    monkeypatch.setenv("WIMP_PLOT_LABELS_FILE", str(pack))
    with TestClient(app) as client:
        assert client.get("/api/v2/release").json()["plot_label_revision"] == "b" * 64
        response = client.post("/api/v2/availability", json={"identifiers": ["PGR5"]})
        assert response.status_code == 503
        assert "views" not in response.json()


def test_locus_spelling_precedes_family_without_changing_sibling():
    sources = {g: candidates(("RefGen_5", "petc")) for g in ("A", "B", "C")}
    groups = {"A": "OG1", "B": "OG1"}
    register = {scope: {"petc": {"code": code, "evidence": scope}}
                for scope, code in (("A", "PetC"), ("OG1", "PETC"), ("C", "petC"))}
    labels = {g: local_label(s, groups.get(g), register, reject_issue, g) for g, s in sources.items()}
    standardise(labels, sources, groups, register, reject_issue)
    assert [(label.code, label.spelling) for label in labels.values()] == [("PetC", "A"), ("PETC", "OG1"), ("petC", "C")]
