"""
Placement coordinator — the core simulation loop.

Algorithm
---------
1.  Build a CandidateSelector per mechanism group from the genome index.
2.  Compute scarcity weight for each SV entry:
        weight = adjusted_count / available_sites
    Higher weight → scarcer → placed earlier.
3.  Sort the SV queue by descending scarcity weight (ties broken randomly).
4.  For each SV in queue order:
      a. Draw a candidate site via selector.next() (random, no replacement).
      b. Compute the effective reservation window:
           single-locus:  [position - gap, position + gap)
           translocation: two windows, one per breakpoint
      c. Check the IntervalReservation for conflicts.
      d. If conflict: draw next candidate; repeat until exhausted → mark FAILED.
      e. If clear: call executor.execute(candidate=site) to build the sequence.
      f. Reserve the interval(s).
      g. Record the ResolvedSV and add a PlacedRecord to the output.
5.  Return a PlacementResult.

Swappability
------------
CandidateSelector is a simple protocol: __init__(candidates, rng) + next().
RandomSelector is the only implementation here.  Replacing it with a
score-weighted or region-aware selector requires only a new class — the
coordinator loop is unchanged.

Failure recording
-----------------
Every SV that exhausts its candidate list is recorded as a FailedPlacement
with the reason "candidates_exhausted".  Nothing is silently dropped.
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from craftsv.config.schema import ExplicitEntry, MechanismType
from craftsv.genome.indexer import load_en_sites
from craftsv.genome.loader import FastaGenome
from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.models.genomic import MotifSite
from craftsv.models.resolved_sv import ResolvedSV, ResolvedTranslocation
from craftsv.placement.feasibility import FeasibilityReport, _TPRT_TYPES
from craftsv.placement.interval_tree import IntervalReservation


# ---------------------------------------------------------------------------
# Candidate selector
# ---------------------------------------------------------------------------

class RandomSelector:
    """Shuffles candidates once and pops from the front.

    next() returns None when the list is exhausted — this signals the
    coordinator to mark the SV as failed.

    Replacing this class with a score-weighted implementation requires only
    overriding __init__ and next(); the coordinator loop is unchanged.
    """

    def __init__(self, candidates: list, rng: random.Random) -> None:
        self._pool = list(candidates)
        rng.shuffle(self._pool)
        self._idx = 0

    def next(self) -> Any | None:
        if self._idx >= len(self._pool):
            return None
        site = self._pool[self._idx]
        self._idx += 1
        return site


# ---------------------------------------------------------------------------
# Result types
# ---------------------------------------------------------------------------

@dataclass
class PlacedRecord:
    """A successfully placed SV."""
    entry:      ExplicitEntry
    resolved:   ResolvedSV
    candidates_tried: int


@dataclass
class FailedPlacement:
    """An SV that could not be placed."""
    entry:      ExplicitEntry
    reason:     str            # e.g. "candidates_exhausted"
    candidates_tried: int


@dataclass
class PlacementResult:
    """Aggregate output of the coordinate placement walk."""
    placed:  list[PlacedRecord]   = field(default_factory=list)
    failed:  list[FailedPlacement] = field(default_factory=list)

    @property
    def n_placed(self) -> int:
        return len(self.placed)

    @property
    def n_failed(self) -> int:
        return len(self.failed)

    @property
    def success_rate(self) -> float:
        total = self.n_placed + self.n_failed
        return self.n_placed / total if total else 0.0


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def place_svs(
    entries:          list[ExplicitEntry],
    feasibility:      FeasibilityReport,
    genome:           FastaGenome,
    executor:         MechanismExecutor,
    mechanisms:       dict[MechanismType, dict],
    index_dir:        str | Path,
    rng:              random.Random,
    min_sv_distance:  int = 10_000,
) -> PlacementResult:
    """Run the scarcity-weighted placement walk.

    Parameters
    ----------
    entries:
        Fully-expanded SV entries (from expand_config).
    feasibility:
        FeasibilityReport from assess_feasibility — used for scarcity weights.
    genome:
        Loaded reference genome.
    executor:
        Initialised MechanismExecutor (with registry and optional dfam_db).
    mechanisms:
        Dict mapping MechanismType → loaded mechanism dict
        (from executor.load_mechanism()). Must cover all types in entries.
    index_dir:
        Path to a built genome index directory.
    rng:
        Seeded random.Random for reproducibility.
    min_sv_distance:
        Minimum base-pair gap enforced between any two SVs on the same
        haplotype. Default 10 000 bp.

    Returns
    -------
    PlacementResult
    """
    index_dir = Path(index_dir)
    result    = PlacementResult()
    reserved  = IntervalReservation()

    # Build one candidate selector per site pool.
    selectors = _build_selectors(entries, feasibility, index_dir, rng)

    # Sort entries by descending scarcity weight.
    queue = _build_queue(entries, feasibility, rng)

    for entry in queue:
        selector = selectors.get(_pool_key(entry.type))
        if selector is None:
            result.failed.append(FailedPlacement(
                entry=entry,
                reason="no_index_for_mechanism",
                candidates_tried=0,
            ))
            continue

        _place_one(
            entry=entry,
            selector=selector,
            reserved=reserved,
            genome=genome,
            executor=executor,
            mechanism=mechanisms[entry.type],
            rng=rng,
            min_sv_distance=min_sv_distance,
            result=result,
        )

    return result


# ---------------------------------------------------------------------------
# Internal: queue building
# ---------------------------------------------------------------------------

def _build_queue(
    entries:     list[ExplicitEntry],
    feasibility: FeasibilityReport,
    rng:         random.Random,
) -> list[ExplicitEntry]:
    """Sort entries by descending scarcity (requested/available).

    Ties are broken by a random shuffle applied before the stable sort,
    so ties are resolved randomly but reproducibly.
    """
    shuffled = list(entries)
    rng.shuffle(shuffled)

    def _scarcity(entry: ExplicitEntry) -> float:
        cap = next(
            (c for c in feasibility.classes
             if c.label == _pool_key(entry.type) or c.label == entry.type.value),
            None,
        )
        if cap is None or cap.available == 0:
            return float("inf")
        return cap.requested / cap.available

    return sorted(shuffled, key=_scarcity, reverse=True)


# ---------------------------------------------------------------------------
# Internal: selector building
# ---------------------------------------------------------------------------

def _build_selectors(
    entries:     list[ExplicitEntry],
    feasibility: FeasibilityReport,
    index_dir:   Path,
    rng:         random.Random,
) -> dict[str, RandomSelector]:
    """Build one RandomSelector per distinct site pool used by entries."""
    pools_needed = {_pool_key(e.type) for e in entries}
    selectors: dict[str, RandomSelector] = {}

    if "tprt_pool" in pools_needed:
        try:
            sites = load_en_sites(index_dir)
        except FileNotFoundError:
            sites = []
        selectors["tprt_pool"] = RandomSelector(sites, rng)

    # Future pools (element_pairs, repeat_loci) added here.

    return selectors


def _pool_key(mtype: MechanismType) -> str:
    """Return the site-pool key for a mechanism type."""
    if mtype in _TPRT_TYPES:
        return "tprt_pool"
    return mtype.value   # each non-TPRT type has its own pool (future)


# ---------------------------------------------------------------------------
# Internal: single SV placement
# ---------------------------------------------------------------------------

def _place_one(
    entry:           ExplicitEntry,
    selector:        RandomSelector,
    reserved:        IntervalReservation,
    genome:          FastaGenome,
    executor:        MechanismExecutor,
    mechanism:       dict,
    rng:             random.Random,
    min_sv_distance: int,
    result:          PlacementResult,
) -> None:
    tried = 0

    while True:
        candidate = selector.next()
        if candidate is None:
            result.failed.append(FailedPlacement(
                entry=entry,
                reason="candidates_exhausted",
                candidates_tried=tried,
            ))
            return

        tried += 1

        if isinstance(candidate, MotifSite):
            # Single-locus placement: check a window around the candidate position.
            start = max(0, candidate.position - min_sv_distance)
            end   = candidate.position + min_sv_distance
            if reserved.overlaps(candidate.chrom, entry.haplotype, start, end):
                continue
        else:
            # Future: element pair (two-locus) or repeat locus.
            # For now treat as non-conflicting (stubs).
            pass

        # Build the SV sequence via the mechanism executor.
        try:
            resolved = executor.execute(
                mechanism=mechanism,
                params=dict(entry.params),
                genome=genome,
                rng=rng,
                sv_id=entry.id,
                haplotype=entry.haplotype,
                candidate=candidate,
            )
        except Exception as exc:
            result.failed.append(FailedPlacement(
                entry=entry,
                reason=f"execution_error: {exc}",
                candidates_tried=tried,
            ))
            return

        # Commit the reservation.
        if isinstance(resolved, ResolvedTranslocation):
            bp_a = resolved.breakpoint_a
            bp_b = resolved.breakpoint_b
            conflicts = reserved.reserve_atomic(
                (bp_a.chrom, entry.haplotype,
                 max(0, bp_a.position - min_sv_distance),
                 bp_a.position + min_sv_distance),
                (bp_b.chrom, entry.haplotype,
                 max(0, bp_b.position - min_sv_distance),
                 bp_b.position + min_sv_distance),
                entry.id,
            )
            if conflicts:
                continue   # race between two breakpoints — retry
        else:
            if isinstance(candidate, MotifSite):
                reserved.reserve(
                    candidate.chrom, entry.haplotype,
                    max(0, candidate.position - min_sv_distance),
                    candidate.position + min_sv_distance,
                    entry.id,
                )

        result.placed.append(PlacedRecord(
            entry=entry,
            resolved=resolved,
            candidates_tried=tried,
        ))
        return
