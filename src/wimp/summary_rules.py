"""Effective display-average eligibility, including archived Nix records."""

import math


def summary_eligible(row):
    if row.get("dataset_id") != "nix2026_cl":
        return bool(row.get("summary_eligible"))
    effect = row.get("effect")
    return (
        row.get("effect_semantics") == "direct"
        and row.get("status") == "observed"
        and not row.get("clipped")
        and isinstance(effect, (int, float))
        and not isinstance(effect, bool)
        and math.isfinite(effect)
    )
