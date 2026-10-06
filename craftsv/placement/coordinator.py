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
from craftsv.genome.indexer import (
    EnSiteArray,
    FilteredRepeatLocusArray,
    RepeatLocusArray,
    load_en_sites,
)
from craftsv.genome.loader import FastaGenome
from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.primitives.stochastic import DistributionSpec
from craftsv.models.genomic import MotifSite, RandomRegion, RepeatLocus
from craftsv.models.resolved_sv import ResolvedSV, ResolvedTranslocation
from craftsv.placement.feasibility import FeasibilityReport, _RANDOM_TYPES, _TPRT_TYPES
from craftsv.placement.interval_tree import IntervalReservation
from craftsv.placement.random_regions import (
    RandomRegionPool,
    RandomRegionSelector,
    build_random_region_pool,
)

# Pool key constants for tandem repeat mechanisms.
_TR_EXPANSION_KEY   = MechanismType.TANDEM_REPEAT_EXPANSION.value    # "tandem_repeat_expansion"
_TR_CONTRACTION_KEY = MechanismType.TANDEM_REPEAT_CONTRACTION.value  # "tandem_repeat_contraction"

# random_insertion and random_deletion share one region pool.
_RANDOM_KEY = "random_pool"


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


class _TRPool:
    """Thin lazy view over a RepeatLocusArray restricted to one directional pool.

    Wraps the base RepeatLocusArray and a pre-computed numpy index array
    (expansion_indices or contraction_indices) so that RandomSelector can use
    its lazy Fisher-Yates path without materialising all RepeatLocus objects.

    Both expansion and contraction pools are backed by the same underlying
    RepeatLocusArray; they differ only in which subset of indices they expose.
    RandomSelector draws from this view using the same O(k) lazy shuffle it
    uses for EnSiteArray — only the selected RepeatLocus objects are created.
    """

    def __init__(self, base: "RepeatLocusArray | FilteredRepeatLocusArray",
                 pool_indices: "np.ndarray") -> None:
        self._base = base
        self._idx  = pool_indices   # pre-filtered directional indices
        self._n    = len(pool_indices)

    def __len__(self) -> int:
        return self._n

    def __getitem__(self, i: int) -> RepeatLocus:
        return self._base[int(self._idx[i])]


class RandomSelector:
    """Draws candidates randomly without replacement.

    For EnSiteArray and _TRPool inputs (large numpy-backed pools): uses lazy
    Fisher-Yates via _LazyShuffledRange — only creates candidate objects for
    actually selected indices, never the full pool.

    For list inputs (tests and future non-array pools): shuffles the list
    once upfront and pops sequentially.

    next() returns None when the pool is exhausted, signalling the
    coordinator to mark the SV as failed.
    """

    def __init__(self, candidates: Any, rng: random.Random) -> None:
        if isinstance(candidates, (EnSiteArray, _TRPool)):
            # Large numpy-backed pool: lazy shuffle to avoid materialising all entries.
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
    tr_loci:          "RepeatLocusArray | FilteredRepeatLocusArray | None" = None,
    allowed_chroms:   list[str] | None                  = None,
    allowed_regions:  list[tuple[str, int, int]] | None = None,
    random_pool:      RandomRegionPool | None            = None,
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
    tr_loci:
        Pre-loaded RepeatLocusArray (optional).  When provided, expansion and
        contraction pools are built from its directional index arrays.
        When None, TR mechanisms will fail at the no_index_for_mechanism step.
    allowed_chroms:
        If provided, only sites on these chromosomes are used for placement.
        Forwarded to load_en_sites() when en_sites is not pre-loaded.
    allowed_regions:
        If provided, only EN sites within these BED intervals are used.
        Forwarded to load_en_sites() when en_sites is not pre-loaded.
    random_pool:
        Sampling regions for random_insertion / random_deletion (from
        build_random_region_pool).  When None and random SVs are requested, a
        whole-genome pool is built from *genome* (restricted by
        *allowed_chroms*).

    Returns
    -------
    PlacementResult
    """
    index_dir = Path(index_dir)
    result    = PlacementResult()
    reserved  = IntervalReservation()

    if random_pool is None and any(e.type in _RANDOM_TYPES for e in entries):
        random_pool = build_random_region_pool(
            {c: genome.chromosome_length(c) for c in genome.chromosomes},
            allowed_chroms=allowed_chroms,
        )

    # Build one candidate selector per site pool.
    selectors = _build_selectors(
        entries, feasibility, index_dir, rng,
        en_sites=en_sites, tr_loci=tr_loci,
        allowed_chroms=allowed_chroms, allowed_regions=allowed_regions,
        random_pool=random_pool,
    )

    # Sort entries by descending scarcity weight.
    queue = _build_queue(entries, feasibility, rng)

    total = len(queue)
    for i, entry in enumerate(queue, 1):
        selector = selectors.get(_pool_key(entry.type))
        if selector is None:
            reason = (
                "no_regions_for_random_sampling"
                if _pool_key(entry.type) == _RANDOM_KEY
                else "no_index_for_mechanism"
            )
            result.failed.append(FailedPlacement(
                entry=entry,
                reason=reason,
                candidates_tried=0,
            ))
            _log.debug(
                "  [%*d/%d] %-32s  FAILED  %s  (tried: 0)",
                len(str(total)), i, total, entry.id, reason,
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
        if cap is not None and not cap.checked:
            return 0.0   # unbounded pool (random_*): never scarce, placed last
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
    tr_loci:         "RepeatLocusArray | FilteredRepeatLocusArray | None" = None,
    allowed_chroms:  list[str] | None                  = None,
    allowed_regions: list[tuple[str, int, int]] | None = None,
    random_pool:     RandomRegionPool | None            = None,
) -> dict[str, "RandomSelector | RandomRegionSelector"]:
    """Build one RandomSelector per distinct site pool used by entries.

    *en_sites* — if provided, used directly for the TPRT pool instead of
    reading the index from disk.  *allowed_chroms* and *allowed_regions* are
    forwarded to load_en_sites() only when loading from disk; pre-loaded
    en_sites are assumed to already be filtered.

    *tr_loci* — pre-loaded RepeatLocusArray.  When provided, two _TRPool
    views are built (expansion and contraction), each backed by the
    corresponding pre-computed directional index array inside tr_loci.  The
    same underlying array is shared between both pools — no data is copied.
    """
    pools_needed = {_pool_key(e.type) for e in entries}
    selectors: dict[str, "RandomSelector | RandomRegionSelector"] = {}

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

    # Tandem repeat expansion pool.
    # The expansion_indices property on tr_loci pre-filters loci where
    # pop_max > ref_copies — guaranteed headroom to add copies.
    if _TR_EXPANSION_KEY in pools_needed and tr_loci is not None:
        pool = _TRPool(tr_loci, tr_loci.expansion_indices)
        selectors[_TR_EXPANSION_KEY] = RandomSelector(pool, rng)

    # Tandem repeat contraction pool.
    # The contraction_indices property pre-filters loci where
    # pop_min < ref_copies — guaranteed headroom to remove copies.
    #
    # A locus can appear in both the expansion and contraction pools.  The
    # interval reservation (min_sv_distance window around the locus) ensures
    # the same locus cannot be selected for both in one run: once locus X is
    # placed and reserved, any subsequent draw of X from the other pool hits
    # the overlap check and triggers a retry with a different candidate.
    if _TR_CONTRACTION_KEY in pools_needed and tr_loci is not None:
        pool = _TRPool(tr_loci, tr_loci.contraction_indices)
        selectors[_TR_CONTRACTION_KEY] = RandomSelector(pool, rng)

    # Random control pool: shared by random_insertion and random_deletion.
    # Not created when there are no usable regions; place_svs then records each
    # random SV as failed with "no_regions_for_random_sampling".
    if _RANDOM_KEY in pools_needed and random_pool is not None and random_pool.total_bases > 0:
        selectors[_RANDOM_KEY] = RandomRegionSelector(random_pool, rng)

    return selectors


def _pool_key(mtype: MechanismType) -> str:
    """Return the site-pool key for a mechanism type."""
    if mtype in _TPRT_TYPES:
        return "tprt_pool"
    if mtype in _RANDOM_TYPES:
        return _RANDOM_KEY
    return mtype.value   # each non-TPRT type has its own pool (future)


# ---------------------------------------------------------------------------
# Internal: single SV placement
# ---------------------------------------------------------------------------

def _min_size(entry: ExplicitEntry, mechanism: dict) -> float:
    """Smallest size the entry's `size` distribution can produce (1 if unbounded).

    Uses the entry's override when present, else the mechanism default.  A bad
    override is reported by the config validator and the executor, so it is
    treated as unbounded here.
    """
    spec = mechanism.get("parameters", {}).get("size")
    if not isinstance(spec, dict):
        return 1
    try:
        user = entry.params.get("size")
        dist = (DistributionSpec.from_user(user, spec) if user is not None
                else DistributionSpec.from_dict(spec))
    except ValueError:
        return 1
    return dist.min if dist.min is not None else 1


def _place_one(
    entry:           ExplicitEntry,
    selector:        "RandomSelector | RandomRegionSelector",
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
    n_too_small = 0   # random_*: regions too short for the minimum size / any position
    n_blocked   = 0   # random_*: placements rejected by reserved intervals

    while True:
        # Pools drawn with replacement (random_*) never run out of candidates,
        # so they are bounded by a per-SV draw cap instead.
        max_attempts = getattr(selector, "max_attempts", None)
        if max_attempts is not None and tried >= max_attempts:
            reason = (
                f"max_attempts_exceeded: {tried} draws "
                f"({n_too_small} regions too small for the minimum size, "
                f"{n_blocked} blocked by reserved intervals)"
            )
            result.failed.append(FailedPlacement(
                entry=entry, reason=reason, candidates_tried=tried,
            ))
            _log.debug(
                "  [%*d/%d] %-32s  FAILED  %s",
                _w, queue_pos, queue_total, entry.id, reason,
            )
            return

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
            chrom  = candidate.chrom
            win_s  = max(0, candidate.position - min_sv_distance)
            win_e  = candidate.position + min_sv_distance
            if reserved.overlaps(chrom, entry.haplotype, win_s, win_e):
                if _log.isEnabledFor(logging.DEBUG):
                    blockers = reserved.conflicts(chrom, entry.haplotype, win_s, win_e)
                    _log.debug(
                        "  [%*d/%d] %-32s  skip  %s:%d  blocked_by: %s",
                        _w, queue_pos, queue_total, entry.id,
                        chrom, candidate.position,
                        ",".join(blockers) if blockers else "unknown",
                    )
                continue
        elif isinstance(candidate, RepeatLocus):
            # Tandem repeat locus: check window around the full locus interval.
            # The window extends min_sv_distance beyond each end of the locus,
            # matching the reservation placed after a successful draw (below).
            # This means that if locus X is selected for an expansion and
            # reserved, any draw of X from the contraction pool (or vice versa)
            # will hit this check and trigger a retry — preventing the same
            # genomic region from being used for both directions in one run.
            chrom  = candidate.chrom
            win_s  = max(0, candidate.start - min_sv_distance)
            win_e  = candidate.end + min_sv_distance
            if reserved.overlaps(chrom, entry.haplotype, win_s, win_e):
                if _log.isEnabledFor(logging.DEBUG):
                    blockers = reserved.conflicts(chrom, entry.haplotype, win_s, win_e)
                    _log.debug(
                        "  [%*d/%d] %-32s  skip  %s:%d-%d  blocked_by: %s",
                        _w, queue_pos, queue_total, entry.id,
                        chrom, candidate.start, candidate.end,
                        ",".join(blockers) if blockers else "unknown",
                    )
                continue

            # Reject loci that cannot produce an SV of the requested minimum
            # size.  This must happen before executor.execute() to prevent
            # sample_uniform receiving min > max (copies_bound > pop_max/min).
            min_svlen = int(entry.params.get("min_svlen", 1))
            if min_svlen > 1:
                motif_len = len(candidate.motif)
                if entry.type == MechanismType.TANDEM_REPEAT_EXPANSION:
                    max_bp = (candidate.pop_max - candidate.ref_copies) * motif_len
                else:
                    max_bp = (candidate.ref_copies - candidate.pop_min) * motif_len
                if max_bp < min_svlen:
                    continue
        elif isinstance(candidate, RandomRegion):
            # The position is chosen inside the mechanism, so the reservation
            # window is checked after execution (see below).  Only the size
            # can be pre-checked: a deletion must fit inside the region, and an
            # insertion needs one valid position (e.g. not BED "chr1 0 1",
            # where position 0 is excluded).
            usable = candidate.end - max(candidate.start, 1)
            needed = (_min_size(entry, mechanism)
                      if entry.type == MechanismType.RANDOM_DELETION else 1)
            if usable < needed:
                n_too_small += 1
                continue
        else:
            # Future: element pair (two-locus). Treat as non-conflicting for now.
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
        elif isinstance(candidate, MotifSite):
            reserved.reserve(
                candidate.chrom, entry.haplotype,
                max(0, candidate.position - min_sv_distance),
                candidate.position + min_sv_distance,
                entry.id,
            )
        elif isinstance(candidate, RepeatLocus):
            reserved.reserve(
                candidate.chrom, entry.haplotype,
                max(0, candidate.start - min_sv_distance),
                candidate.end + min_sv_distance,
                entry.id,
            )
        elif isinstance(candidate, RandomRegion):
            # Post-execute check: the SV's position is known only now.  On a
            # conflict the result is discarded (nothing was reserved) and a new
            # region is drawn.
            win_s = max(0, resolved.position - min_sv_distance)
            win_e = resolved.position + resolved.ref_span + min_sv_distance
            if reserved.overlaps(resolved.chrom, entry.haplotype, win_s, win_e):
                n_blocked += 1
                if _log.isEnabledFor(logging.DEBUG):
                    blockers = reserved.conflicts(
                        resolved.chrom, entry.haplotype, win_s, win_e)
                    _log.debug(
                        "  [%*d/%d] %-32s  skip  %s:%d  blocked_by: %s",
                        _w, queue_pos, queue_total, entry.id,
                        resolved.chrom, resolved.position,
                        ",".join(blockers) if blockers else "unknown",
                    )
                continue
            reserved.reserve(
                resolved.chrom, entry.haplotype, win_s, win_e, entry.id,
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
