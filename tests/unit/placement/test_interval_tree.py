"""Tests for craftsv.placement.interval_tree."""

from __future__ import annotations

import pytest

from craftsv.placement.interval_tree import IntervalReservation, ReservationConflict


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _tree() -> IntervalReservation:
    return IntervalReservation()


# ---------------------------------------------------------------------------
# overlaps / conflicts — empty tree
# ---------------------------------------------------------------------------

class TestEmptyTree:
    def test_no_overlap_on_empty(self):
        assert not _tree().overlaps("chr1", 1, 0, 100)

    def test_no_conflicts_on_empty(self):
        assert _tree().conflicts("chr1", 1, 0, 100) == []


# ---------------------------------------------------------------------------
# Basic overlap detection
# ---------------------------------------------------------------------------

class TestOverlapDetection:
    def test_exact_match_overlaps(self):
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        assert t.overlaps("chr1", 1, 100, 200)

    def test_query_inside_reserved_overlaps(self):
        t = _tree()
        t.reserve("chr1", 1, 0, 1000, "SV1")
        assert t.overlaps("chr1", 1, 300, 400)

    def test_reserved_inside_query_overlaps(self):
        t = _tree()
        t.reserve("chr1", 1, 400, 500, "SV1")
        assert t.overlaps("chr1", 1, 0, 1000)

    def test_partial_overlap_left(self):
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        assert t.overlaps("chr1", 1, 50, 150)

    def test_partial_overlap_right(self):
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        assert t.overlaps("chr1", 1, 150, 250)

    def test_adjacent_left_no_overlap(self):
        # [0, 100) and [100, 200) — half-open intervals share no bases
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        assert not t.overlaps("chr1", 1, 0, 100)

    def test_adjacent_right_no_overlap(self):
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        assert not t.overlaps("chr1", 1, 200, 300)

    def test_far_left_no_overlap(self):
        t = _tree()
        t.reserve("chr1", 1, 1000, 2000, "SV1")
        assert not t.overlaps("chr1", 1, 0, 100)

    def test_far_right_no_overlap(self):
        t = _tree()
        t.reserve("chr1", 1, 0, 100, "SV1")
        assert not t.overlaps("chr1", 1, 1000, 2000)


# ---------------------------------------------------------------------------
# Chromosome and haplotype isolation
# ---------------------------------------------------------------------------

class TestIsolation:
    def test_different_chrom_no_overlap(self):
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        assert not t.overlaps("chr2", 1, 100, 200)

    def test_different_haplotype_no_overlap(self):
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        assert not t.overlaps("chr1", 2, 100, 200)

    def test_same_chrom_different_haplotype_independent(self):
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        t.reserve("chr1", 2, 100, 200, "SV2")
        assert t.overlaps("chr1", 1, 150, 250)
        assert t.overlaps("chr1", 2, 150, 250)


# ---------------------------------------------------------------------------
# conflicts() returns blocking IDs
# ---------------------------------------------------------------------------

class TestConflicts:
    def test_returns_blocking_id(self):
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        assert t.conflicts("chr1", 1, 150, 250) == ["SV1"]

    def test_returns_multiple_blocking_ids(self):
        # [100,200) and [150,250) both overlap [120,220)
        t = _tree()
        t.reserve("chr1", 1, 100, 200, "SV1")
        t.reserve("chr1", 1, 150, 250, "SV2")
        blocking = set(t.conflicts("chr1", 1, 120, 220))
        assert blocking == {"SV1", "SV2"}

    def test_no_conflict_returns_empty(self):
        t = _tree()
        t.reserve("chr1", 1, 0, 100, "SV1")
        assert t.conflicts("chr1", 1, 200, 300) == []


# ---------------------------------------------------------------------------
# Multiple reservations
# ---------------------------------------------------------------------------

class TestMultipleReservations:
    def test_many_non_overlapping(self):
        # Reserves [0,100), [1000,1100), ..., [9000,9100)
        # [200,300) is in the gap [100,1000) → no overlap
        # [50,150) overlaps [0,100) → overlap
        t = _tree()
        for i in range(10):
            t.reserve("chr1", 1, i * 1000, i * 1000 + 100, f"SV{i}")
        assert not t.overlaps("chr1", 1, 200, 300)
        assert t.overlaps("chr1", 1, 50, 150)

    def test_order_independent(self):
        t = _tree()
        t.reserve("chr1", 1, 5000, 6000, "SV2")
        t.reserve("chr1", 1, 0, 1000, "SV1")
        t.reserve("chr1", 1, 9000, 10000, "SV3")
        assert t.overlaps("chr1", 1, 500, 1500)
        assert not t.overlaps("chr1", 1, 1000, 4999)


# ---------------------------------------------------------------------------
# reserve_atomic — translocations
# ---------------------------------------------------------------------------

class TestReserveAtomic:
    def test_both_free_succeeds(self):
        t = _tree()
        conflicts = t.reserve_atomic(
            ("chr1", 1, 0, 100),
            ("chr2", 1, 0, 100),
            "SV1",
        )
        assert conflicts == []
        assert t.overlaps("chr1", 1, 0, 100)
        assert t.overlaps("chr2", 1, 0, 100)

    def test_first_blocked_no_commit(self):
        t = _tree()
        t.reserve("chr1", 1, 50, 150, "SV_blocker")
        conflicts = t.reserve_atomic(
            ("chr1", 1, 0, 100),
            ("chr2", 1, 0, 100),
            "SV1",
        )
        assert conflicts
        # chr2 must NOT have been reserved (atomicity)
        assert not t.overlaps("chr2", 1, 0, 100)

    def test_second_blocked_no_commit(self):
        t = _tree()
        t.reserve("chr2", 1, 50, 150, "SV_blocker")
        conflicts = t.reserve_atomic(
            ("chr1", 1, 0, 100),
            ("chr2", 1, 0, 100),
            "SV1",
        )
        assert conflicts
        # chr1 must NOT have been reserved
        assert not t.overlaps("chr1", 1, 0, 100)

    def test_both_blocked_returns_two_conflicts(self):
        t = _tree()
        t.reserve("chr1", 1, 0, 100, "SV_a")
        t.reserve("chr2", 1, 0, 100, "SV_b")
        conflicts = t.reserve_atomic(
            ("chr1", 1, 0, 100),
            ("chr2", 1, 0, 100),
            "SV1",
        )
        assert len(conflicts) == 2

    def test_conflict_carries_blocking_ids(self):
        t = _tree()
        t.reserve("chr1", 1, 0, 100, "SV_blocker")
        conflicts = t.reserve_atomic(
            ("chr1", 1, 0, 100),
            ("chr2", 1, 0, 100),
            "SV1",
        )
        assert isinstance(conflicts[0], ReservationConflict)
        assert "SV_blocker" in conflicts[0].blocking
