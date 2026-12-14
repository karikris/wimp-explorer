"""Selectable expression evidence in the ten-plant release preparation."""

PUBLIC_DATASETS = frozenset({
    "bez", "borba_10h", "calace", "chote_ribo", "chote_rna", "denton", "doring",
    "emms", "friso", "john", "majeran08", "nix2026_ribaq_hl", "nix2026_ribaq_ml", "tausta_p9cm",
})
ARCHIVED_DATASETS = frozenset({
    "borba_6h", "chang_d", "chang_j", "li", "majeran05", "manandhar",
    "nix2026_cl", "tausta_m1cm", "tausta_p4cm",
})
DEFAULT_DATASETS = PUBLIC_DATASETS
# Frozen in the 2 December expression archive independently of later UI defaults.
DECEMBER_2_DEFAULT_DATASETS = PUBLIC_DATASETS - {"nix2026_ribaq_hl"}
ANNOTATION_SELECTION_REVISION = "2026-12-05-all-public"
CHOTE_SOURCE = "Chotewutmontri and Barkan 2021, Supplemental Dataset S1.xlsx"


# Both 3 December policies were served on this annotation release before all-public.
NIX_OPT_IN = "2026-12-03-nix-600-opt-in"
NIX_DEFAULT = "2026-12-03-nix-600"
DECEMBER_SELECTION_REVISIONS = {NIX_OPT_IN, NIX_DEFAULT, ANNOTATION_SELECTION_REVISION}


def _replay_selection(release, replay, datasets, revision):
    if datasets is not None or revision is not None:
        raise ValueError("Use either replay or a new dataset selection")
    if replay.get("release_id") != release:
        raise ValueError("Replay requires the original release")
    replayed = replay.get("datasets")
    replayed_rev = replay.get("selection_revision")
    mode = replay.get("selection_mode", "explicit" if replayed is not None else "default")
    if mode not in ("default", "explicit") or (replayed is None and (mode == "explicit" or replayed_rev is None)):
        raise ValueError("Original dataset selection is unknown")
    return replayed, replayed_rev, mode


def _policy_datasets(active, revision, available, defaults):
    if revision == active:
        return defaults
    if active in DECEMBER_SELECTION_REVISIONS and revision in DECEMBER_SELECTION_REVISIONS:
        return [k for k in available if revision != NIX_OPT_IN or k != "nix2026_ribaq_hl"]
    raise ValueError("Unknown default dataset selection revision")


def dataset_selection(manifest, available, defaults, datasets=None, revision=None, replay=None):
    """Resolve once, before reading observations. A saved list survives a change of defaults."""
    release = manifest["release_id"]
    active = manifest.get("selection_revision")
    mode = "explicit" if datasets is not None else "default"
    if replay is not None:
        datasets, revision, mode = _replay_selection(release, replay, datasets, revision)
    elif revision is None:
        revision = active

    if datasets is None or (replay is None and revision != active):
        policy = _policy_datasets(active, revision, available, defaults)
        if datasets is None:
            datasets = policy
    if not isinstance(datasets, list) or not all(isinstance(d, str) and d in available for d in datasets):
        raise ValueError("Unknown dataset")
    return dict(release_id=release, selection_revision=revision, selection_mode=mode, datasets=sorted(set(datasets)))
