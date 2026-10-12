"""
Pre-placement feasibility assessment.

Reads the genome index (en_sites.npz and future element_pairs/repeat_loci
TSVs) and compares available candidate site counts against requested SV
counts per mechanism class.  Returns a FeasibilityReport and, depending on
the on_capacity_exceeded policy, either adjusts counts or raises.

Site budget pooling
-------------------
All TPRT mechanisms (retrotransposition_alu, retrotransposition_l1,
retrotransposition_sva) share one EN site pool — they compete for the same
EN cleavage sites in biology and must do so here too.

Policies
--------
reduce  — silently cap the count at available sites; log the reduction.
relax   — not yet implemented; falls back to reduce with a warning.
degrade — not yet implemented; falls back to reduce with a warning.
fail    — raise FeasibilityError immediately if any class is over capacity.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from craftsv.config.schema import (
    ExplicitEntry,
    MechanismType,
    OnCapacityExceeded,
)
from craftsv.genome.indexer import RepeatLocusArray, FilteredRepeatLocusArray, load_en_sites
from craftsv.validation.types import Severity, ValidationResult

_log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# TPRT pool — mechanisms that share the EN site budget
# ---------------------------------------------------------------------------

_TPRT_TYPES = frozenset({
    MechanismType.RETROTRANSPOSITION_ALU,
    MechanismType.RETROTRANSPOSITION_L1,
    MechanismType.RETROTRANSPOSITION_SVA,
})

# Tandem repeat mechanisms — each draws from its own directional pool
_TR_EXPANSION_TYPE   = MechanismType.TANDEM_REPEAT_EXPANSION
_TR_CONTRACTION_TYPE = MechanismType.TANDEM_REPEAT_CONTRACTION
_TR_TYPES = frozenset({_TR_EXPANSION_TYPE, _TR_CONTRACTION_TYPE})

# Random control mechanisms — positions are sampled at run time from regions,
# so there is no candidate list to count.  No feasibility check is made.
_RANDOM_TYPES = frozenset({
    MechanismType.RANDOM_INSERTION,
    MechanismType.RANDOM_DELETION,
})


# ---------------------------------------------------------------------------
# Result types
# ---------------------------------------------------------------------------

@dataclass
class ClassCapacity:
    """Capacity summary for one mechanism class (or the pooled TPRT group)."""
    label:      str        # human-readable group name
    requested:  int        # total SVs requested
    available:  int        # candidate sites in the index
    adjusted:   int        # count after policy applied (≤ requested)
    # False when no capacity check is made for this class (random_* mechanisms):
    # `available` is meaningless, the class is never over capacity, and the
    # coordinator treats it as unscarce (placed after the checked pools).
    checked:    bool = True

    @property
    def is_over_capacity(self) -> bool:
        return self.checked and self.requested > self.available

    @property
    def reduction(self) -> int:
        return max(0, self.requested - self.available) if self.checked else 0


@dataclass
class FeasibilityReport:
    """Aggregate result of the feasibility check."""
    classes:      list[ClassCapacity] = field(default_factory=list)
    issues:       ValidationResult    = field(default_factory=ValidationResult)

    @property
    def has_errors(self) -> bool:
        return self.issues.has_errors

    def adjusted_count(self, mtype: MechanismType) -> int:
        """Return the adjusted (post-policy) count for a mechanism type.

        For TPRT types the shared pool reduction is distributed
        proportionally across the constituent types.
        """
        for cap in self.classes:
            if cap.label == mtype.value:
                return cap.adjusted
        # TPRT types are stored under the pool label; look up proportionally.
        if mtype in _TPRT_TYPES:
            return self._tprt_adjusted(mtype)
        return 0

    def _tprt_adjusted(self, mtype: MechanismType) -> int:
        pool = next((c for c in self.classes if c.label == "tprt_pool"), None)
        if pool is None:
            return 0
        # Retrieve per-type requested counts stored during assessment.
        per_type = getattr(pool, "_per_type_requested", {})
        total_requested = pool.requested
        if total_requested == 0:
            return 0
        type_requested = per_type.get(mtype, 0)
        # Scale proportionally to the adjustment.
        ratio = pool.adjusted / total_requested if total_requested else 1.0
        return round(type_requested * ratio)


class FeasibilityError(Exception):
    """Raised when policy=fail and requested > available."""


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def assess_feasibility(
    entries:              list[ExplicitEntry],
    index_dir:            str | Path,
    on_capacity_exceeded: OnCapacityExceeded = OnCapacityExceeded.REDUCE,
    *,
    en_sites:             list[Any] | None = None,
    tr_loci:              "RepeatLocusArray | FilteredRepeatLocusArray | None" = None,
    allowed_chroms:       list[str] | None = None,
    allowed_regions:      list[tuple[str, int, int]] | None = None,
) -> FeasibilityReport:
    """Check candidate site availability against requested SV counts.

    Parameters
    ----------
    entries:
        Fully-expanded list of ExplicitEntry objects from expand_config().
    index_dir:
        Path to a built genome index directory (from build_index()).
    on_capacity_exceeded:
        Policy to apply when requested > available.
    en_sites:
        Pre-loaded EN sites list (optional).  If provided, the index TSV is
        not re-read — use this to avoid loading the file twice when the CLI
        has already loaded it.  If None, the index is loaded from disk.
    tr_loci:
        Pre-loaded RepeatLocusArray (optional).  When provided, TR pool
        sizes are read from its expansion_indices / contraction_indices
        properties.  When None and TR mechanisms are requested, a stub
        warning is emitted (catalog not loaded yet).
    allowed_chroms:
        If provided, only sites on these chromosomes count toward capacity.
        Must be consistent with the filtering applied when loading en_sites.

    Returns
    -------
    FeasibilityReport
        Contains per-class capacity info and any validation issues.
        Call .has_errors to check whether placement should proceed.

    Raises
    ------
    FeasibilityError
        If policy is FAIL and any class is over capacity.
    """
    index_dir = Path(index_dir)
    report    = FeasibilityReport()

    # Count requested SVs per mechanism type.
    requested_by_type: dict[MechanismType, int] = {}
    for entry in entries:
        requested_by_type[entry.type] = requested_by_type.get(entry.type, 0) + 1

    # --- TPRT pool ---
    tprt_requested = sum(
        requested_by_type.get(t, 0) for t in _TPRT_TYPES
    )
    if tprt_requested > 0:
        # Lazy: only load EN sites when there are TPRT SVs to assess.
        en_available = _count_en_sites(
            index_dir, en_sites=en_sites,
            allowed_chroms=allowed_chroms, allowed_regions=allowed_regions,
        )
        cap = _apply_policy(
            label="tprt_pool",
            requested=tprt_requested,
            available=en_available,
            policy=on_capacity_exceeded,
            report=report,
        )
        # Stash per-type breakdown for proportional adjustment lookups.
        cap._per_type_requested = {
            t: requested_by_type.get(t, 0) for t in _TPRT_TYPES
        }
        report.classes.append(cap)

    # --- TR expansion pool ---
    tr_exp_requested = requested_by_type.get(_TR_EXPANSION_TYPE, 0)
    if tr_exp_requested > 0:
        if tr_loci is not None:
            exp_available = len(tr_loci.expansion_indices)
            cap = _apply_policy(
                label=_TR_EXPANSION_TYPE.value,
                requested=tr_exp_requested,
                available=exp_available,
                policy=on_capacity_exceeded,
                report=report,
            )
            report.classes.append(cap)
        else:
            _tr_catalog_stub(
                mtype=_TR_EXPANSION_TYPE,
                n=tr_exp_requested,
                report=report,
            )

    # --- TR contraction pool ---
    tr_con_requested = requested_by_type.get(_TR_CONTRACTION_TYPE, 0)
    if tr_con_requested > 0:
        if tr_loci is not None:
            con_available = len(tr_loci.contraction_indices)
            cap = _apply_policy(
                label=_TR_CONTRACTION_TYPE.value,
                requested=tr_con_requested,
                available=con_available,
                policy=on_capacity_exceeded,
                report=report,
            )
            report.classes.append(cap)
        else:
            _tr_catalog_stub(
                mtype=_TR_CONTRACTION_TYPE,
                n=tr_con_requested,
                report=report,
            )

    # --- Random control mechanisms: no feasibility check ---
    for mtype in (t for t in requested_by_type if t in _RANDOM_TYPES):
        n = requested_by_type[mtype]
        report.issues.add(
            Severity.WARNING,
            "random_not_checked",
            f"No feasibility check is made for '{mtype.value}': positions are "
            f"sampled at run time. Each SV needs about 2 x min_sv_distance free "
            f"bases on its haplotype, so a small random_regions_bed (or many SVs) "
            f"can leave some of the {n} SV(s) unplaced; each failure is recorded "
            f"with its reason."
        )
        report.classes.append(ClassCapacity(
            label=mtype.value,
            requested=n,
            available=0,
            adjusted=n,
            checked=False,
        ))

    # --- Other mechanism types (stubs — index not yet built) ---
    other_types = [
        t for t in requested_by_type
        if t not in _TPRT_TYPES and t not in _TR_TYPES and t not in _RANDOM_TYPES
    ]
    for mtype in other_types:
        n = requested_by_type[mtype]
        # Index stubs produce 0 available sites — always warn, never block.
        report.issues.add(
            Severity.WARNING,
            "index_stub",
            f"No index available for '{mtype.value}' (stub). "
            f"Feasibility check skipped — {n} SV(s) will attempt placement "
            f"but may all fail if no candidate sites are found at runtime."
        )
        report.classes.append(ClassCapacity(
            label=mtype.value,
            requested=n,
            available=0,
            adjusted=n,   # optimistic — let placement decide
        ))

    return report


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _count_en_sites(
    index_dir: Path,
    *,
    en_sites:        list | None                        = None,
    allowed_chroms:  list[str] | None                  = None,
    allowed_regions: list[tuple[str, int, int]] | None = None,
) -> int:
    """Return the number of EN candidate sites in the index.

    If *en_sites* is provided it is used directly (no disk read).
    *allowed_chroms* and *allowed_regions* are forwarded to load_en_sites()
    only when loading from disk; pre-loaded en_sites are assumed to already
    be filtered.
    """
    if en_sites is not None:
        return len(en_sites)
    try:
        return len(load_en_sites(
            index_dir,
            allowed_chroms=allowed_chroms,
            allowed_regions=allowed_regions,
        ))
    except FileNotFoundError:
        return 0


def _tr_catalog_stub(
    mtype:  MechanismType,
    n:      int,
    report: FeasibilityReport,
) -> None:
    """Emit a stub warning for a TR mechanism when no catalog is loaded."""
    report.issues.add(
        Severity.WARNING,
        "tr_catalog_not_loaded",
        f"No repeat_loci_catalog loaded for '{mtype.value}'. "
        f"Feasibility check skipped — {n} SV(s) will attempt placement. "
        f"Pass tr_loci= to assess_feasibility() for a real capacity check."
    )
    report.classes.append(ClassCapacity(
        label=mtype.value,
        requested=n,
        available=0,
        adjusted=n,   # optimistic — let placement decide
    ))


def _apply_policy(
    label:     str,
    requested: int,
    available: int,
    policy:    OnCapacityExceeded,
    report:    FeasibilityReport,
) -> ClassCapacity:
    """Apply the on_capacity_exceeded policy to one group."""
    if requested <= available:
        return ClassCapacity(label=label, requested=requested,
                             available=available, adjusted=requested)

    excess = requested - available

    if policy == OnCapacityExceeded.FAIL:
        raise FeasibilityError(
            f"Capacity exceeded for '{label}': requested {requested}, "
            f"available {available}. Set on_capacity_exceeded: reduce to "
            f"automatically cap the count."
        )

    if policy in (OnCapacityExceeded.RELAX, OnCapacityExceeded.DEGRADE):
        report.issues.add(
            Severity.WARNING,
            "policy_not_implemented",
            f"on_capacity_exceeded='{policy.value}' is not yet implemented "
            f"for '{label}'. Falling back to 'reduce'."
        )

    # reduce (and fallback from relax/degrade)
    report.issues.add(
        Severity.WARNING,
        "capacity_reduced",
        f"'{label}': requested {requested} SVs but only {available} candidate "
        f"sites available. Count reduced by {excess} to {available}."
    )
    return ClassCapacity(label=label, requested=requested,
                         available=available, adjusted=available)
