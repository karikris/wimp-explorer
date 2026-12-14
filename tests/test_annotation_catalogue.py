import pytest

from wimp.annotation_catalogue import (
    DISPLAY_PRIORITY,
    SOURCES,
    agreement,
    arabidopsis_defline,
    family_name,
    select_label,
    source_label,
    suggestion_names,
    weissmann_symbol,
)
from wimp.assembly_lookup import coalesce, export_routes


@pytest.mark.parametrize("hi,lo", list(zip(DISPLAY_PRIORITY, DISPLAY_PRIORITY[1:], strict=False)))
def test_each_neighbouring_source_wins_in_both_orders(hi, lo):
    source_value = source_label([], ["High priority full name"])
    items = [(hi, source_value), (lo, "LOWER1")]
    for order in (items, items[::-1]):
        cols = dict(order)
        winner, label_source = select_label(cols)
        assert source_value in winner
        assert label_source == SOURCES[hi]
        assert cols == dict(items)


def test_weissmann_wins_before_nix_in_labels_and_suggestions():
    assert [SOURCES[c] for c in DISPLAY_PRIORITY] == [
        "Weissmann 2021", "Nix", "RefGen_5", "MaizeGDB v4", "A. thaliana best hit",
        "Swiss-Prot", "Mercator4", "OrthoFinder",
    ]
    assignments = {"nix_annotation": ("DCT2", "Nix name"), "weissmann_annotation": ("DCT2.1", "Literature name")}
    assert suggestion_names(assignments, []) == ["DCT2.1", "Weissmann 2021", "Literature name", "Weissmann 2021"]
    assert select_label({k: v[0] for k, v in assignments.items()}) == ("DCT2.1", "Weissmann 2021")
    assert select_label({"weissmann_annotation": None, "nix_annotation": "DCT2"}) == ("DCT2", "Nix")


@pytest.mark.parametrize("raw,plant,expected", [
    ("ZmOMT1", "Zm", "OMT1"), ("SbDCT2.1", "Sb", "DCT2.1"), ("SbDCT2.2", "Sb", "DCT2.2"),
    ("SvDCT2", "Sv", "DCT2"), ("DCT2", "Sv", "DCT2"), ("SbDCT4", "Sv", "SbDCT4"),
    ("SEVIR.6G194000", "Sv", "SEVIR.6G194000"), ("Zm00001d031253", "Zm", "Zm00001d031253"),
])
def test_literature_species_prefixes(raw, plant, expected):
    assert weissmann_symbol(raw, plant) == expected


def test_nulls_and_source_local_fallback():
    fields = dict.fromkeys(SOURCES)
    assert select_label(fields) == (None, None)
    fields.update(
        maizegdb_v4_annotation="v4symbol", refgen_5_annotation=source_label(["IDP123"], ["starch synthase"], True)
    )
    assert select_label(fields) == ("starch synthase", "RefGen_5")
    fields["refgen_5_annotation"] = source_label(["cl123_1", "Zm00001eb000010"], ["LOC103644366"], True)
    assert select_label(fields) == ("v4symbol", "MaizeGDB v4")
    assert source_label(["abc1", "abc2"], ["hypothetical protein"]) is None
    assert family_name("not assigned", "", "99.1") is None
    assert family_name("oxidoreductase", "", "1") is None
    assert select_label({"mercator_family": "PHT2 family"}) == ("PHT2 family", "Mercator4")
    assert select_label({"arabidopsis_best_hit": "PGR5"})[0] == "A. thaliana best hit: PGR5"
    assert select_label({"swiss_prot_name": "Protein X"})[0] == "Similar to Protein X"


@pytest.mark.parametrize(
    "marker",
    [
        "cl14_35",
        "IDP112",
        "pco12",
        "umc21",
        "TIDP992",
        "GRMZM2G123456",
        "Zm00001d005512",
        "AY123456",
        "csu12",
        "gpm233",
        "PZA123",
        "mmp42",
        "LOC1234567",
    ],
)
def test_maize_rejected_identifiers(marker):
    assert source_label([marker], [marker], True) is None


def test_name_comparison_respects_curated_synonyms():
    assert agreement(["PEPC1"], ["pep1"], ["pep1", "PEPC1"])
    assert agreement(["PGRL1β"], ["PGRL1-beta"])
    assert not agreement(["abc1"], ["abc2"])


def test_two_explicit_choices_have_separate_provenance():
    rows = [
        dict(
            input="v5@" + g,
            status="resolved",
            mapping_status="explicit_selection",
            resolved_wimp_ids=[g],
            v5_gene_ids=["v5"],
            candidates=[{"gene_id": g}],
        )
        for g in ("one", "two")
    ]
    assert len(coalesce(rows)) == 2
    both = export_routes([r["lookup_provenance"][0] for r in coalesce(rows)])
    assert both["requested_identifiers"] == ["v5"]
    assert both["resolved_wimp_ids"] == ["one", "two"]
    assert [r["selection_id"] for r in both["lookup_provenance"]] == ["v5@one", "v5@two"]


def test_coalesced_inputs_preserve_which_search_matched_a_gene_symbol():
    locus = "Zm00001d046170"
    rows = []
    for term, match in [
        ("PEPC1", {"method": "curated_symbol"}),
        ("pep1", {"match_field": "symbol"}),
        ("PPC2", {"match_field": "arabidopsis_symbol"}),
        ("phosphoenolpyruvate carboxylase1", {"match_field": "gene_name"}),
        ("GRMZM2G083841", {"match_field": "alias"}),
        (locus, {"method": "exact"}),
    ]:
        candidate = dict(gene_id=locus, match_type="exact symbol", match_term=term, **match)
        rows.append(dict(input=term, status="resolved", candidates=[candidate]))
    result, = coalesce(rows)
    assert [r["matched_symbol"] for r in result["lookup_provenance"]] == ["PEPC1", "pep1", "PPC2", None, None, None]


def test_phytozome_description_specificity():
    assert arabidopsis_defline("(1 of 1) PF04398 - Protein of unknown function, DUF538 (DUF538)") is None
    assert arabidopsis_defline("(1 of 2) KOG2922 - Uncharacterized conserved protein") is None
    assert (
        arabidopsis_defline("(1 of 2) IPR000001//IPR000002 - Zinc finger // Domain of unknown function")
        == "Zinc finger"
    )
