"""Versioned scientific build policies and frozen historical manifest bindings."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from .resources import packaged_text


def _registry() -> dict:
    return json.loads(packaged_text("science-policies.json", "config/science-policies.json"))


def _historical_registry() -> dict:
    return json.loads(packaged_text("historical-policies.json", "config/historical-policies.json"))


DEFAULT_POLICY_ID: str = _registry()["default_policy_id"]


def available_policies() -> list[str]:
    return sorted(_registry()["policies"])


def policy_sha256(policy: dict) -> str:
    canonical_copy = {k: v for k, v in policy.items() if k != "policy_sha256"}
    payload = json.dumps(canonical_copy, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def load_policy(policy_id: str | None = None) -> dict:
    reg = _registry()
    pid = policy_id or reg["default_policy_id"]
    if pid not in reg["policies"]:
        raise ValueError(f"Unknown scientific policy {pid!r}; expected one of {sorted(reg['policies'])}")
    pol = dict(reg["policies"][pid])
    pol["policy_sha256"] = policy_sha256(pol)
    return pol


def historical_binding_for_manifest(manifest_path: Path) -> dict | None:
    """Resolve a frozen historical release's policy by exact raw manifest.json SHA-256."""
    raw_sha = hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    reg = _historical_registry()["releases"]
    for release_id, entry in reg.items():
        if entry["manifest_sha256"] == raw_sha:
            return {"release_id": release_id, **entry}
    return None


def policy_for_release(release_path: Path) -> dict:
    """Resolve the governing scientific policy for either a new child release or a frozen historical release."""
    manifest_path = release_path / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    stamped_id = manifest.get("science_policy_id")
    if stamped_id:
        pol = load_policy(stamped_id)
        stamped_sha = manifest.get("science_policy_sha256")
        if stamped_sha and stamped_sha != pol["policy_sha256"]:
            raise ValueError(
                f"Manifest science_policy_sha256 mismatch for {stamped_id!r}: "
                f"manifest={stamped_sha}, registry={pol['policy_sha256']}"
            )
        return pol
    binding = historical_binding_for_manifest(manifest_path)
    if binding is not None:
        return load_policy(binding["policy_id"])
    raise ValueError(
        f"Release {manifest.get('release_id')!r} has neither a stamped science_policy_id "
        "nor a matching frozen manifest SHA-256 in config/historical-policies.json"
    )
