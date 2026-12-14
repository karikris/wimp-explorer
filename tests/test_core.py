
from wimp.adapters import DATASETS, adapt
from wimp.build import canonical
from wimp.service import summary


def point(id, ds, effect, m=1, bs=2, eligible=True):
    return dict(observation_id=id, dataset_id=ds, effect=effect, m=m, bs=bs, summary_eligible=eligible, feature_id=id)


def test_visible_observations_each_count_once():
    rows = [point("a", "one", 1), point("b", "one", 3, eligible=False), point("c", "two", 5)]
    result = summary(rows + [rows[0], dict(rows[0], observation_id="hidden", effect_display_eligible=False)])
    assert result["observation_ids"] == ["a", "b", "c"]
    assert result["n"] == 3 and result["mean"] == 3
    assert abs(result["se"] - 2 / 3**0.5) < 1e-12
    assert summary([]) == dict(mean=None, se=None, n=0, observation_ids=[])
    assert summary(rows[:1])["se"] is None


def test_published_allowlist_and_canonical_ids():
    from wimp.expression_contract import DECEMBER_2_DEFAULT_DATASETS, DEFAULT_DATASETS, PUBLIC_DATASETS
    assert {d["dataset_id"] for d in DATASETS} & PUBLIC_DATASETS == PUBLIC_DATASETS - {"nix2026_ribaq_ml", "nix2026_ribaq_hl"}
    assert len(PUBLIC_DATASETS) == 14 and DEFAULT_DATASETS == PUBLIC_DATASETS
    assert DECEMBER_2_DEFAULT_DATASETS == PUBLIC_DATASETS - {"nix2026_ribaq_hl"}
    assert all(d["publication_status"] == "published" and "aplfq" not in str(d) for d in DATASETS)
    assert canonical("SEVIR_5G400800v2") == "SEVIR.5G400800"
    assert canonical("GRMZM2G077333_P01") == "GRMZM2G077333"


def test_sign_orientation_and_zeros():
    ds = next(d for d in DATASETS if d["dataset_id"] == "doring")
    o = adapt(ds, dict(id="Sobic.1", M_mean="8", BS_mean="2", log2="2", q=".001"), 2)
    assert o["effect"] == -2 and o["sign_flipped"] and o["significance"] == "significant"
    o = adapt(ds, dict(id="Sobic.1", M_mean="0", BS_mean="2", log2="inf", q=""), 3)
    assert o["effect"] is None and o["status"] == "BS_only"


def test_single_cell_workbook_units_and_source_identity():
    ds = next(d for d in DATASETS if d["dataset_id"] == "bez")
    base = dict(Gene_ID_B73v4="Zm00001d1", Status="Tested", log2_BS_over_M=-2.123456789,
                M_mean_SCT_UMI=4.0, BS_mean_SCT_UMI=0.0, FDR_BH_cell_level=0.9)
    point = adapt(ds, base, 2)
    assert point["effect"] == -2.123456789
    assert point["summary_eligible"] and point["effect_semantics"] == "direct"
    assert point["observation_id"] == "bez:Zm00001d1"
    assert point["p"] is None and point["q"] is None and point["significance"] == "not_tested"


def test_text_ratio_without_counts_is_retained():
    ds = next(d for d in DATASETS if d["dataset_id"] == "majeran08")
    o = adapt(ds, dict(TC="TC229361", ratio="M", M_sc="", BS_sc=""), 2)
    assert o["effect"] is None and o["status"] == "unavailable"
    assert "M" in o["source_json"]


def test_zero_expression_model_effect_is_not_a_plotted_measurement():
    ds = next(d for d in DATASETS if d["dataset_id"] == "chang_d")
    o = adapt(ds, dict(id="x", M_mean="0", BS_mean="0", log2_BS_M="1.5", FDR=".01"), 2)
    assert o["effect"] is None and o["status"] == "zero_both" and not o["summary_eligible"]


def test_friso_source_values_are_not_assumed_clipped():
    ds = next(d for d in DATASETS if d["dataset_id"] == "friso")
    o = adapt(ds, dict(id="x", M_nsaf=".1", BS_nsaf="3", log2="4.53"), 2)
    assert o["effect"] == 4.53 and not o["clipped"] and o["summary_eligible"]
