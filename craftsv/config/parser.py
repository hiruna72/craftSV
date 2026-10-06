"""
craftSV config parser.

Responsibilities:
  1. Load a YAML config file and validate it against CraftSVConfig schema.
  2. Expand SimpleEntry objects into lists of ExplicitEntry objects, assigning
     stable IDs and resolving haplotype: random.
  3. Return a fully-expanded list of ExplicitEntry objects ready for the
     feasibility + placement stages.

ID scheme
---------
  craftSV.<MECHANISM_TAG>.<SVTYPE_TAG>.<NUMBER>

  MECHANISM_TAG and SVTYPE_TAG are derived from MechanismType:

    retrotransposition_alu  → TPRT.INS
    retrotransposition_l1   → TPRT.INS
    retrotransposition_sva  → TPRT.INS
    nahr_deletion           → NAHR.DEL
    nahr_inversion          → NAHR.INV
    nahr_duplication        → NAHR.DUP
    nahr_translocation      → NAHR.BND
    tandem_repeat_expansion → TREXP.INS

  Numbers are zero-padded to 3 digits and are globally unique within a run
  (not per-mechanism). Pre-assigned explicit IDs from the input are preserved
  and their numbers are skipped so new IDs never collide.
"""

from __future__ import annotations

import random
from pathlib import Path
from typing import Iterator

import yaml
from pydantic import ValidationError

from craftsv.config.schema import (
    CraftSVConfig,
    ExplicitEntry,
    HaplotypeSpec,
    MechanismType,
    SimpleEntry,
)


# ---------------------------------------------------------------------------
# Mechanism → (MECHANISM_TAG, SVTYPE_TAG)
# ---------------------------------------------------------------------------

_ID_TAGS: dict[MechanismType, tuple[str, str]] = {
    MechanismType.RETROTRANSPOSITION_ALU:  ("TPRT",  "INS"),
    MechanismType.RETROTRANSPOSITION_L1:   ("TPRT",  "INS"),
    MechanismType.RETROTRANSPOSITION_SVA:  ("TPRT",  "INS"),
    MechanismType.NAHR_DELETION:           ("NAHR",  "DEL"),
    MechanismType.NAHR_INVERSION:          ("NAHR",  "INV"),
    MechanismType.NAHR_DUPLICATION:        ("NAHR",  "DUP"),
    MechanismType.NAHR_TRANSLOCATION:      ("NAHR",  "BND"),
    MechanismType.TANDEM_REPEAT_EXPANSION:   ("TREXP", "INS"),
    MechanismType.TANDEM_REPEAT_CONTRACTION: ("TRCON", "DEL"),
    MechanismType.RANDOM_INSERTION:          ("RNDINS", "INS"),
    MechanismType.RANDOM_DELETION:           ("RNDDEL", "DEL"),
}


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

class ConfigParseError(Exception):
    """Raised when YAML is malformed or fails schema validation."""


def load_config(path: str | Path) -> CraftSVConfig:
    """Load and schema-validate a craftSV config YAML file.

    Returns a CraftSVConfig with mixed SimpleEntry / ExplicitEntry objects.
    Call expand_config() to get fully-expanded ExplicitEntry objects.

    Raises
    ------
    FileNotFoundError
        If the path does not exist.
    ConfigParseError
        If the YAML is malformed or schema validation fails.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")

    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except yaml.YAMLError as exc:
        raise ConfigParseError(f"YAML parse error in {path}: {exc}") from exc

    if not isinstance(raw, dict):
        raise ConfigParseError(f"Config must be a YAML mapping, got {type(raw).__name__}")

    try:
        return CraftSVConfig(**raw)
    except ValidationError as exc:
        raise ConfigParseError(
            f"Config validation failed in {path}:\n{exc}"
        ) from exc


def expand_config(
    config: CraftSVConfig,
    rng:    random.Random | None = None,
) -> list[ExplicitEntry]:
    """Expand all SimpleEntry objects into ExplicitEntry objects.

    Existing ExplicitEntry objects are returned unchanged.
    SimpleEntry objects are expanded to `count` ExplicitEntry objects each,
    with stable IDs assigned and `haplotype: random` resolved per-SV.

    Parameters
    ----------
    config:
        Validated CraftSVConfig from load_config().
    rng:
        Random state for haplotype resolution. If None, uses seed from config.

    Returns
    -------
    list[ExplicitEntry]
        One entry per planned SV, in input order, all with stable IDs.
    """
    if rng is None:
        rng = random.Random(config.seed)

    # Collect pre-assigned IDs so the counter skips them.
    reserved_numbers = _reserved_numbers(config)

    counter = _id_counter(reserved_numbers)
    result: list[ExplicitEntry] = []

    for entry in config.svs:
        if isinstance(entry, ExplicitEntry):
            result.append(entry)
        else:
            for explicit in _expand_simple(entry, counter, rng):
                result.append(explicit)

    return result


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _expand_simple(
    entry:   SimpleEntry,
    counter: "_IdCounter",
    rng:     random.Random,
) -> Iterator[ExplicitEntry]:
    """Yield `entry.count` ExplicitEntry objects from one SimpleEntry."""
    mech_tag, sv_tag = _ID_TAGS[entry.type]

    for _ in range(entry.count):
        number  = counter.next()
        sv_id   = f"craftSV.{mech_tag}.{sv_tag}.{number:03d}"
        haplotype = _resolve_haplotype(entry.haplotype, rng)

        yield ExplicitEntry(
            id=sv_id,
            type=entry.type,
            haplotype=haplotype,
            params=dict(entry.params),
        )


def _resolve_haplotype(spec: HaplotypeSpec, rng: random.Random) -> int:
    if spec == HaplotypeSpec.RANDOM:
        return rng.choice([1, 2])
    return int(spec.value)


def _reserved_numbers(config: CraftSVConfig) -> set[int]:
    """Extract the numeric suffixes of all pre-assigned ExplicitEntry IDs."""
    numbers: set[int] = set()
    for entry in config.svs:
        if isinstance(entry, ExplicitEntry):
            try:
                numbers.add(int(entry.id.split(".")[-1]))
            except ValueError:
                pass
    return numbers


class _IdCounter:
    """Incrementing counter that skips reserved numbers."""

    def __init__(self, reserved: set[int]) -> None:
        self._reserved = reserved
        self._current  = 0

    def next(self) -> int:
        self._current += 1
        while self._current in self._reserved:
            self._current += 1
        return self._current


def _id_counter(reserved: set[int]) -> _IdCounter:
    return _IdCounter(reserved)
