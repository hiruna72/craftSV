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

import logging
import random
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

_log = logging.getLogger(__name__)

from craftsv.config.schema import ExplicitEntry, MechanismType
from craftsv.genome.indexer import EnSiteArray, load_en_sites
from craftsv.genome.loader import FastaGenome
from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.models.genomic import MotifSite
from craftsv.models.resolved_sv import ResolvedSV, ResolvedTranslocation
from craftsv.placement.feasibility import FeasibilityReport, _TPRT_TYPES
from craftsv.placement.interval_tree import IntervalReservation


# ---------------------------------------------------------------------------
# Candidate selector
# ---------------------------------------------------------------------------

class _LazyShuffledRange:
    """On-demand Fisher-Yates shuffle over range(n).

    Each draw() returns one random index from the not-yet-drawn pool using
    O(k) memory for k draws — not O(n).  Statistically equivalent to drawing
    from a fully pre-shuffled list.

    Used by RandomSelector when the candidate pool is an EnSiteArray, so
    that indices are shuffled lazily rather than materialising all 34M+ sites
    upfront.
    """

    def __init__(self, n: int, rng: random.Random) -> None:
        self._n    = n
        self._rng  = rng
        self._seen: dict[int, int] = {}   # tracks virtual swaps
        self._i    = 0

    def draw(self) -> int | None:
        if self._i >= self._n:
            return None
        # Pick a random position j in [i, n-1] and swap with position i.
        j  = self._rng.randint(self._i, self._n - 1)
        vi = self._seen.get(self._i, self._i)
        vj = self._seen.get(j, j)
        self._seen[j] = vi   # store the swap; position i is consumed
        self._i += 1
        return vj


class RandomSelector:
    """Draws candidates randomly without replacement.

    For EnSiteArray inputs (large numpy-backed pools): uses lazy Fisher-Yates
    via _LazyShuffledRange — only creates MotifSite objects for actually
    selected indices, never the full pool.

    For list inputs (tests and future non-array pools): shuffles the list
    once upfront and pops sequentially.

    next() returns None when the pool is exhausted, signalling the
    coordinator to mark the SV as failed.
    """

    def __init__(self, candidates: Any, rng: random.Random) -> None:
        if isinstance(candidates, EnSiteArray):
            self._array    = candidates
            self._shuffler = _LazyShuffledRange(len(candidates), rng)
            self._lazy     = True
        else:
            self._pool: list = list(candidates)
            rng.shuffle(self._pool)
            self._idx  = 0
            self._lazy = False

    def next(self) -> Any | None:
        if self._lazy:
            idx = self._shuffler.draw()
            if idx is None:
                return None
            return self._array[idx]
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
    *,
    en_sites:         list | None                        = None,
    allowed_chroms:   list[str] | None                  = None,
    allowed_regions:  list[tuple[str, int, int]] | None = None,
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
    en_sites:
        Pre-loaded EN sites list (optional).  If provided, the index TSV is
        not re-read.  If None, sites are loaded from disk.
    allowed_chroms:
        If provided, only sites on these chromosomes are used for placement.
        Forwarded to load_en_sites() when en_sites is not pre-loaded.
    allowed_regions:
        If provided, only EN sites within these BED intervals are used.
        Forwarded to load_en_sites() when en_sites is not pre-loaded.

    Returns
    -------
    PlacementResult
    """
    index_dir = Path(index_dir)
    result    = PlacementResult()
    reserved  = IntervalReservation()

    # Build one candidate selector per site pool.
    selectors = _build_selectors(
        entries, feasibility, index_dir, rng,
        en_sites=en_sites, allowed_chroms=allowed_chroms,
        allowed_regions=allowed_regions,
    )

    # Sort entries by descending scarcity weight.
    queue = _build_queue(entries, feasibility, rng)

    total = len(queue)
    for i, entry in enumerate(queue, 1):
        selector = selectors.get(_pool_key(entry.type))
        if selector is None:
            result.failed.append(FailedPlacement(
                entry=entry,
                reason="no_index_for_mechanism",
                candidates_tried=0,
            ))
            _log.debug(
                "  [%*d/%d] %-32s  FAILED  no_index_for_mechanism  (tried: 0)",
                len(str(total)), i, total, entry.id,
            )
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
            queue_pos=i,
            queue_total=total,
        )

    # INFO: per-mechanism breakdown
    if _log.isEnabledFor(logging.INFO):
        _log_placement_breakdown(result)

    return result


# ---------------------------------------------------------------------------
# Internal: logging helpers
# ---------------------------------------------------------------------------

def _sv_location(resolved: ResolvedSV) -> str:
    """One-line location string for a placed SV."""
    if isinstance(resolved, ResolvedTranslocation):
        a, b = resolved.breakpoint_a, resolved.breakpoint_b
        return f"{a.chrom}:{a.position}↔{b.chrom}:{b.position}"
    return f"{resolved.chrom}:{resolved.position}"  # type: ignore[attr-defined]


def _log_placement_breakdown(result: PlacementResult) -> None:
    placed_by_type: dict[str, int] = {}
    total_by_type:  dict[str, int] = {}
    for r in result.placed:
        k = r.entry.type.value
        placed_by_type[k] = placed_by_type.get(k, 0) + 1
        total_by_type[k]  = total_by_type.get(k, 0) + 1
    for f in result.failed:
        k = f.entry.type.value
        total_by_type[k]  = total_by_type.get(k, 0) + 1
    for mtype, tot in sorted(total_by_type.items()):
        placed = placed_by_type.get(mtype, 0)
        _log.info("  %-32s  %d/%d placed", mtype, placed, tot)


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
    *,
    en_sites:        list | None                        = None,
    allowed_chroms:  list[str] | None                  = None,
    allowed_regions: list[tuple[str, int, int]] | None = None,
) -> dict[str, RandomSelector]:
    """Build one RandomSelector per distinct site pool used by entries.

    *en_sites* — if provided, used directly for the TPRT pool instead of
    reading the index from disk.  *allowed_chroms* and *allowed_regions* are
    forwarded to load_en_sites() only when loading from disk; pre-loaded
    en_sites are assumed to already be filtered.
    """
    pools_needed = {_pool_key(e.type) for e in entries}
    selectors: dict[str, RandomSelector] = {}

    if "tprt_pool" in pools_needed:
        if en_sites is not None:
            sites = en_sites
        else:
            try:
                sites = load_en_sites(
                    index_dir,
                    allowed_chroms=allowed_chroms,
                    allowed_regions=allowed_regions,
                )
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
    queue_pos:       int = 0,
    queue_total:     int = 0,
) -> None:
    _w = len(str(queue_total))   # width for zero-padded position counter
    tried = 0

    while True:
        candidate = selector.next()
        if candidate is None:
            result.failed.append(FailedPlacement(
                entry=entry,
                reason="candidates_exhausted",
                candidates_tried=tried,
            ))
            _log.debug(
                "  [%*d/%d] %-32s  FAILED  candidates_exhausted  (tried: %d)",
                _w, queue_pos, queue_total, entry.id, tried,
            )
            return

        tried += 1

        if isinstance(candidate, MotifSite):
            # Single-locus placement: check a window around the candidate position.
            start = max(0, candidate.position - min_sv_distance)
            end   = candidate.position + min_sv_distance
            if reserved.overlaps(candidate.chrom, entry.haplotype, start, end):
                if _log.isEnabledFor(logging.DEBUG):
                    blockers = reserved.conflicts(
                        candidate.chrom, entry.haplotype, start, end
                    )
                    _log.debug(
                        "  [%*d/%d] %-32s  skip  %s:%d  blocked_by: %s",
                        _w, queue_pos, queue_total, entry.id,
                        candidate.chrom, candidate.position,
                        ",".join(blockers) if blockers else "unknown",
                    )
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
            reason = f"execution_error: {exc}"
            result.failed.append(FailedPlacement(
                entry=entry,
                reason=reason,
                candidates_tried=tried,
            ))
            _log.debug(
                "  [%*d/%d] %-32s  FAILED  %s  (tried: %d)",
                _w, queue_pos, queue_total, entry.id, reason, tried,
            )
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
        _log.debug(
            "  [%*d/%d] %-32s  %-24s  hap=%d  placed  (tried: %d)",
            _w, queue_pos, queue_total, entry.id,
            _sv_location(resolved), entry.haplotype, tried,
        )
        return
