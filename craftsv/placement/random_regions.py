"""
Sampling regions for the random_insertion / random_deletion control mechanisms.

A RandomRegionPool is the set of genomic intervals those mechanisms sample
positions from: whole chromosomes by default, or the intervals of the global
``random_regions_bed`` config option.  The pool is built once (like the EN-site
and TR-locus pools) and shared by every random_* entry in a run.

Sampling is length-weighted: a region is drawn with probability proportional to
its length, so that — combined with a uniform position inside the region, which
the mechanism YAML draws — every allowed base is equally likely.  Draws are
with replacement; a region is not consumed by use.  The coordinator bounds the
number of draws per SV (RANDOM_MAX_ATTEMPTS) instead of relying on exhaustion.

No N-awareness: regions are taken as given, so a sampled span may overlap N
bases in assemblies that contain them (e.g. GRCh38).  T2T-CHM13 is recommended.
"""

from __future__ import annotations

import bisect
import random
from dataclasses import dataclass
from typing import Mapping, Sequence

from craftsv.models.genomic import RandomRegion

# Maximum draws the coordinator makes for one random SV before giving up.
RANDOM_MAX_ATTEMPTS = 1000


@dataclass(frozen=True)
class RandomRegionPool:
    """Length-weighted set of non-overlapping regions (0-based half-open)."""
    regions:    tuple[tuple[str, int, int], ...]
    cumulative: tuple[int, ...]            # running total of region lengths
    notes:      tuple[str, ...] = ()       # build-time warnings for the CLI

    @property
    def total_bases(self) -> int:
        return self.cumulative[-1] if self.cumulative else 0

    def __len__(self) -> int:
        return len(self.regions)

    def draw(self, rng: random.Random) -> RandomRegion:
        """Return a region drawn with probability proportional to its length."""
        if not self.regions:
            raise ValueError("cannot draw from an empty RandomRegionPool")
        r = rng.randrange(self.total_bases)
        chrom, start, end = self.regions[bisect.bisect_right(self.cumulative, r)]
        return RandomRegion(chrom=chrom, start=start, end=end)


class RandomRegionSelector:
    """Selector over a RandomRegionPool: next() draws a region with replacement.

    Never returns None.  ``max_attempts`` tells the coordinator how many draws
    one SV may use before it is recorded as failed.
    """

    def __init__(
        self,
        pool: RandomRegionPool,
        rng:  random.Random,
        max_attempts: int = RANDOM_MAX_ATTEMPTS,
    ) -> None:
        self._pool = pool
        self._rng  = rng
        self.max_attempts = max_attempts

    def next(self) -> RandomRegion:
        return self._pool.draw(self._rng)


def build_random_region_pool(
    chrom_lengths: Mapping[str, int],
    *,
    allowed_chroms: Sequence[str] | None = None,
    bed_regions:    Sequence[tuple[str, int, int]] | None = None,
) -> RandomRegionPool:
    """Build the sampling pool.

    chrom_lengths:
        chromosome name → length, in genome order (the order makes the pool
        deterministic regardless of BED line order).
    allowed_chroms:
        If given, only these chromosomes contribute regions.
    bed_regions:
        Parsed ``random_regions_bed`` intervals.  When None, the pool is the
        whole of every allowed chromosome.  Intervals are clipped to the
        chromosome; overlapping or touching intervals are merged so no base is
        double-weighted.  Intervals on chromosomes absent from the genome are
        ignored and reported in ``notes``.
    """
    allowed = set(allowed_chroms) if allowed_chroms else None
    order   = {c: i for i, c in enumerate(chrom_lengths)}
    notes: list[str] = []

    raw: list[tuple[str, int, int]] = []
    if bed_regions is None:
        for chrom, length in chrom_lengths.items():
            if (allowed is None or chrom in allowed) and length > 0:
                raw.append((chrom, 0, length))
    else:
        unknown: dict[str, int] = {}
        for chrom, start, end in bed_regions:
            if chrom not in chrom_lengths:
                unknown[chrom] = unknown.get(chrom, 0) + 1
                continue
            if allowed is not None and chrom not in allowed:
                continue
            start = max(start, 0)
            end   = min(end, chrom_lengths[chrom])
            if end > start:
                raw.append((chrom, start, end))
        if unknown:
            names = ", ".join(sorted(unknown)[:5]) + (", ..." if len(unknown) > 5 else "")
            notes.append(
                f"random_regions_bed: {sum(unknown.values())} interval(s) on "
                f"{len(unknown)} chromosome(s) not in the genome were ignored ({names})."
            )

    merged = _merge(sorted(raw, key=lambda r: (order[r[0]], r[1], r[2])))

    cumulative: list[int] = []
    total = 0
    for _, start, end in merged:
        total += end - start
        cumulative.append(total)

    return RandomRegionPool(
        regions=tuple(merged), cumulative=tuple(cumulative), notes=tuple(notes),
    )


def _merge(sorted_regions: list[tuple[str, int, int]]) -> list[tuple[str, int, int]]:
    """Merge overlapping or touching intervals (input sorted by chrom, start)."""
    merged: list[tuple[str, int, int]] = []
    for chrom, start, end in sorted_regions:
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            prev = merged[-1]
            merged[-1] = (chrom, prev[1], max(prev[2], end))
        else:
            merged.append((chrom, start, end))
    return merged
