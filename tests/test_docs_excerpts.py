"""Validation and parity tests for repository scientific documentation source excerpts."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load_validator():
    path = ROOT / "scripts/check_docs_excerpts.py"
    spec = importlib.util.spec_from_file_location("_wimp_check_docs_excerpts", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_all_documentation_excerpts_resolve_and_match_ast():
    mod = _load_validator()
    rendered, errors, total = mod.validate_excerpts(ROOT)
    assert errors == [], "\n".join(errors)
    assert total >= 30
    assert set(rendered) == {"dataset-transformations", "statistical-analysis", "gene-identification"}

    dt = rendered["dataset-transformations"]
    for snippet in (
        "def ratio(m, b):",
        "def tausta_tip(",
        "def threshold_significance(",
        "def adapt_chote(",
        "def adapt_denton(",
        "def adapt_borba(",
        "def adapt_tausta(",
        "def adapt_majeran08(",
        "def adapt_friso(",
        "def adapt_john(",
        "def adapt_doring(",
        "def observation_status(",
        "def effective_value(",
        "CALACE_CORRECTIONS =",
        "def adapt_calace(",
        "q = q / 1000",
        "def mean_se(",
    ):
        assert snippet in dt, f"Missing expected transformation snippet: {snippet}"

    # Verify ratio() excerpt stays exact (2 lines, no silent helper bloat) and retired helpers stay out.
    first_block = dt.split("\n\n", 1)[0].splitlines()
    assert len(first_block) == 3, f"Expected header + 2 lines for ratio(), got {len(first_block)} lines"
    for retired in ("def adapt_chang(", "def adapt_majeran05(", "def adapt_manandhar("):
        assert retired not in dt

    sa = rendered["statistical-analysis"]
    for snippet in (
        "function decemberSummary(",
        "const lanczos =",
        "p=tProbability(t,df)",
        "export function decemberDatasetMeans(",
        "export function datasetTests(",
        "def observation(",
    ):
        assert snippet in sa, f"Missing expected statistical snippet: {snippet}"

    gi = rendered["gene-identification"]
    for snippet in (
        "NATIVE_PRIORITY =",
        "DISPLAY_PRIORITY =",
        "def select_label(",
        "approved = p_strict and m_strict and ps == ms",
        "def classify(",
        "WITH reference_hits AS (",
    ):
        assert snippet in gi, f"Missing expected gene-identification snippet: {snippet}"


def test_validator_aggregates_all_broken_excerpts_in_one_pass():
    mod = _load_validator()
    bad_config = {
        "dataset-transformations": [
            {"file": "src/wimp/adapters.py", "symbol": "does_not_exist"},
            {"file": "src/wimp/adapters.py", "first": "not_present_anchor"},
            {"file": "src/wimp/missing_file.py", "symbol": "anything"},
        ],
    }
    _, errors, total = mod.validate_excerpts(ROOT, bad_config, check_outputs=False)
    assert total == 3
    assert len(errors) == 3
    joined = "\n".join(errors)
    assert "does_not_exist" in joined
    assert "not_present_anchor" in joined
    assert "missing_file.py" in joined


def test_committed_excerpts_and_glossary_match_shared_sources():
    mod = _load_validator()
    rendered, errors, _ = mod.validate_excerpts(ROOT)
    assert errors == []
    for topic, text in rendered.items():
        assert (ROOT / mod.OUTPUT_DIR / (topic + ".txt")).read_text() == text
    assert mod.glossary_errors(ROOT) == []


def test_built_docs_retirement_is_verified_over_http_and_detects_stale_files(tmp_path):
    mod = _load_validator()
    rendered, errors, _ = mod.validate_excerpts(ROOT)
    assert errors == []
    assert mod.verify_built_dist(tmp_path, rendered, http_check=True) == []
    evidence = tmp_path / "docs/evidence"
    evidence.mkdir(parents=True)
    (evidence / "dataset-transformations.txt").write_text("stale article")
    failures = mod.verify_built_dist(tmp_path, rendered, http_check=True)
    assert len(failures) == 1 and "Retired documentation" in failures[0]
