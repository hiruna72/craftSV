"""
craftSV config validator — pre-genome checks.

Runs after schema validation (CraftSVConfig) and config expansion
(expand_config). Checks things that Pydantic can't check without loading
mechanism YAML files:

  - Each SV entry's params contain only keys declared in the mechanism YAML.
  - Required mechanism params (no default, not a distribution) are present.
  - Enum params have values within the declared set.

Does NOT check genome-level feasibility (candidate site counts, chromosome
availability) — that belongs to the placement feasibility stage (Cycle 5).

Returns a ValidationResult so callers decide how to handle errors/warnings.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

from craftsv.config.schema import ExplicitEntry, MechanismType
from craftsv.mechanisms.primitives.stochastic import DistributionSpec
from craftsv.validation.types import Severity, ValidationResult


# ---------------------------------------------------------------------------
# Mechanism definition directory
# ---------------------------------------------------------------------------

_DEFINITIONS_DIR = Path(__file__).parent.parent / "mechanisms" / "definitions"


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def validate_config(entries: list[ExplicitEntry]) -> ValidationResult:
    """Validate a list of expanded ExplicitEntry objects.

    Checks each entry's params against the mechanism YAML definition.
    Returns a ValidationResult — does not raise.
    """
    result = ValidationResult()
    cache: dict[MechanismType, dict] = {}

    for entry in entries:
        mech = _load_mechanism_yaml(entry.type, cache)
        if mech is None:
            result.add(
                Severity.WARNING,
                "mechanism_yaml_missing",
                f"No YAML definition found for mechanism '{entry.type.value}'. "
                f"Parameter validation skipped for {entry.id}."
            )
            continue
        _check_entry_params(entry, mech, result)

    return result


# ---------------------------------------------------------------------------
# Per-entry checks
# ---------------------------------------------------------------------------

def _check_entry_params(
    entry:  ExplicitEntry,
    mech:   dict,
    result: ValidationResult,
) -> None:
    param_specs: dict[str, Any] = mech.get("parameters", {})

    # Unknown params
    for key in entry.params:
        if key not in param_specs:
            result.add(
                Severity.WARNING,
                "param_unknown",
                f"{entry.id}: parameter '{key}' is not declared in "
                f"'{entry.type.value}' mechanism YAML and will be ignored."
            )

    # Required params and enum validation
    for name, spec in param_specs.items():
        if not isinstance(spec, dict):
            continue

        param_type = spec.get("type")

        # Distribution specs are internal to the mechanism unless the YAML
        # marks them user_overridable; then a user value is validated here.
        if param_type == "distribution":
            if name in entry.params:
                if spec.get("user_overridable"):
                    try:
                        DistributionSpec.from_user(entry.params[name], spec)
                    except ValueError as exc:
                        result.add(
                            Severity.ERROR,
                            "param_distribution_invalid",
                            f"{entry.id}: parameter '{name}': {exc}."
                        )
                else:
                    result.add(
                        Severity.WARNING,
                        "param_not_overridable",
                        f"{entry.id}: parameter '{name}' is a fixed distribution "
                        f"of mechanism '{entry.type.value}' and cannot be "
                        f"overridden; the value will be ignored."
                    )
            continue

        if name not in entry.params:
            if "default" not in spec:
                result.add(
                    Severity.ERROR,
                    "param_required",
                    f"{entry.id}: required parameter '{name}' is missing for "
                    f"mechanism '{entry.type.value}'. "
                    f"Add '{name}: <value>' to the SV entry."
                )
            continue

        value = entry.params[name]

        if param_type == "enum":
            allowed = spec.get("values", [])
            if value not in allowed:
                result.add(
                    Severity.ERROR,
                    "param_enum_invalid",
                    f"{entry.id}: parameter '{name}' has value {value!r} which is "
                    f"not in the allowed set {allowed} for mechanism "
                    f"'{entry.type.value}'."
                )


# ---------------------------------------------------------------------------
# YAML loader (cached)
# ---------------------------------------------------------------------------

def _load_mechanism_yaml(
    mtype: MechanismType,
    cache: dict[MechanismType, dict],
) -> dict | None:
    if mtype in cache:
        return cache[mtype]

    path = _DEFINITIONS_DIR / f"{mtype.value}.yaml"
    if not path.exists():
        cache[mtype] = None
        return None

    content = yaml.safe_load(path.read_text(encoding="utf-8"))
    # Empty stub files (only one line / None after parse)
    if not isinstance(content, dict):
        cache[mtype] = None
        return None

    # Resolve inheritance so that parameters declared in a base mechanism
    # are visible when validating a child.  Only the parameters block needs
    # merging here — the validator doesn't interpret steps or output.
    if "inherits" in content:
        base_path = path.parent / f"{content['inherits']}.yaml"
        if base_path.exists():
            base = yaml.safe_load(base_path.read_text(encoding="utf-8"))
            if isinstance(base, dict):
                merged_params = dict(base.get("parameters", {}))
                merged_params.update(content.get("parameters", {}))
                content = dict(content)
                content["parameters"] = merged_params

    cache[mtype] = content
    return content
