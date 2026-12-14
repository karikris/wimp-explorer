import math
import pytest
from wimp.summary_rules import summary_eligible
from wimp.service import summary


@pytest.mark.parametrize("effect", [0, 1.3930718735097074, -2.0])
def test_archived_nix_effects_are_eligible(effect):
    row = dict(
        dataset_id="nix2026_cl",
        effect=effect,
        effect_semantics="direct",
        status="observed",
        clipped=False,
        summary_eligible=False,
    )
    assert summary_eligible(row)


@pytest.mark.parametrize(
    "change",
    [
        dict(effect=None),
        dict(effect=math.nan),
        dict(effect=math.inf),
        dict(effect=True),
        dict(status="missing"),
        dict(status="censored"),
        dict(status="not_detected"),
        dict(clipped=True),
        dict(effect_semantics="marker"),
    ],
)
def test_invalid_nix_records_do_not_enter_average(change):
    row = dict(
        dataset_id="nix2026_cl",
        effect=1.0,
        effect_semantics="direct",
        status="observed",
        clipped=False,
        summary_eligible=True,
    )
    assert not summary_eligible(dict(row, **change))


def test_summary_counts_visible_effects_across_datasets():
    rows = [
        dict(
            dataset_id="nix2026_cl",
            effect=e,
            effect_semantics="direct",
            status="observed",
            clipped=False,
            summary_eligible=False,
            observation_id=str(i),
            feature_id=str(i),
            m=1,
            bs=2,
        )
        for i, e in enumerate([1, 3])
    ]
    rows += [
        dict(dataset_id="old", effect=6, summary_eligible=True, observation_id="old", feature_id="old", m=1, bs=2),
        dict(
            dataset_id="marker",
            effect=99,
            summary_eligible=False,
            observation_id="marker",
            feature_id="marker",
            m=None,
            bs=None,
        ),
    ]
    result = summary(rows)
    assert result["n"] == 4 and result["mean"] == 109/4
    assert set(result["observation_ids"]) == {"0", "1", "old", "marker"}
