"""
Genomic interval reservation tracker.

Tracks which regions of each haplotype's genome are already occupied by
placed SVs.  Used by the coordinator to detect conflicts before committing
a placement.

Implementation
--------------
Per (chromosome, haplotype) pair, a sorted list of (start, end, sv_id)
tuples is maintained.  Conflict detection uses bisect to find candidate
overlapping intervals in O(log n); insertion keeps the list sorted in O(n)
worst case, which is acceptable for the SV counts craftSV targets (≤10 k).

Minimum distance
----------------
The coordinator enforces a minimum gap between SVs (default 10 kb).  This
is implemented by expanding query windows: when checking whether a region
[start, end) is free, the effective query is [start - gap, end + gap).
The gap is applied by the caller (coordinator), not here, so this class
remains a pure overlap checker.

Atomicity for translocations
-----------------------------
reserve_atomic() accepts two (chrom, haplotype, start, end) tuples and
only commits both if neither conflicts.  If either conflicts the state is
left unchanged.
"""

from __future__ import annotations

import bisect
from dataclasses import dataclass
from typing import NamedTuple


# ---------------------------------------------------------------------------
# Internal record
# ---------------------------------------------------------------------------

class _Interval(NamedTuple):
    start: int
    end:   int
    sv_id: str


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

@dataclass
class ReservationConflict:
    """Returned when a reservation attempt fails."""
    chrom:     str
    haplotype: int
    start:     int
    end:       int
    blocking:  list[str]   # IDs of SVs that conflict


class IntervalReservation:
    """Tracks occupied genomic intervals per (chromosome, haplotype)."""

    def __init__(self) -> None:
        # Key: (chrom, haplotype)  →  sorted list of _Interval
        self._store: dict[tuple[str, int], list[_Interval]] = {}

    # ------------------------------------------------------------------
    # Queries
    # ------------------------------------------------------------------

    def overlaps(self, chrom: str, haplotype: int, start: int, end: int) -> bool:
        """Return True if [start, end) overlaps any reserved interval."""
        return bool(self._find_overlapping(chrom, haplotype, start, end))

    def conflicts(
        self, chrom: str, haplotype: int, start: int, end: int
    ) -> list[str]:
        """Return IDs of reserved SVs that overlap [start, end)."""
        return [iv.sv_id for iv in self._find_overlapping(chrom, haplotype, start, end)]

    # ------------------------------------------------------------------
    # Mutations
    # ------------------------------------------------------------------

    def reserve(
        self, chrom: str, haplotype: int, start: int, end: int, sv_id: str
    ) -> None:
        """Reserve [start, end) on (chrom, haplotype). No conflict check."""
        key = (chrom, haplotype)
        lst = self._store.setdefault(key, [])
        bisect.insort(lst, _Interval(start, end, sv_id))

    def reserve_atomic(
        self,
        a: tuple[str, int, int, int],   # (chrom, haplotype, start, end)
        b: tuple[str, int, int, int],
        sv_id: str,
    ) -> list[ReservationConflict]:
        """Atomically reserve two intervals (for translocations).

        Returns an empty list on success (both reserved).
        Returns a non-empty list of ReservationConflict if either interval
        conflicts — in that case neither interval is reserved.
        """
        ca, ha, sa, ea = a
        cb, hb, sb, eb = b

        conflicts: list[ReservationConflict] = []

        blocking_a = self.conflicts(ca, ha, sa, ea)
        if blocking_a:
            conflicts.append(ReservationConflict(ca, ha, sa, ea, blocking_a))

        blocking_b = self.conflicts(cb, hb, sb, eb)
        if blocking_b:
            conflicts.append(ReservationConflict(cb, hb, sb, eb, blocking_b))

        if conflicts:
            return conflicts

        self.reserve(ca, ha, sa, ea, sv_id)
        self.reserve(cb, hb, sb, eb, sv_id)
        return []

    # ------------------------------------------------------------------
    # Internal
    # ------------------------------------------------------------------

    def _find_overlapping(
        self, chrom: str, haplotype: int, start: int, end: int
    ) -> list[_Interval]:
        """Return all reserved intervals that overlap [start, end).

        Two intervals [a, b) and [c, d) overlap iff a < d and c < b.
        """
        key = (chrom, haplotype)
        lst = self._store.get(key)
        if not lst:
            return []

        # Use bisect to find the first interval whose start < end (query end).
        # All intervals with start >= end cannot overlap.
        # We scan backwards from that position as long as intervals might overlap.
        idx = bisect.bisect_left(lst, _Interval(end, 0, ""))
        result: list[_Interval] = []
        for i in range(idx - 1, -1, -1):
            iv = lst[i]
            if iv.end <= start:
                break   # all earlier intervals end before our start
            result.append(iv)
        return result
