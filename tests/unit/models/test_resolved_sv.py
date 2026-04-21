"""
Unit tests for ResolvedSingleLocusSV invariants.

The __post_init__ guard enforces that every placed SV has svlen >= 1.
These tests verify the guard fires correctly and that the svlen property
returns the right value for each SV type.
"""

from __future__ import annotations

import pytest

from craftsv.models.resolved_sv import ResolvedSingleLocusSV, SVType


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _ins(sequence: str = "ACGT") -> ResolvedSingleLocusSV:
    return ResolvedSingleLocusSV(
        id="craftSV.TEST.INS.001", haplotype=1,
        sv_type=SVType.INSERTION,
        chrom="chr1", position=1000,
        ref_span=0, sequence=sequence,
    )


def _del(ref_span: int = 10) -> ResolvedSingleLocusSV:
    return ResolvedSingleLocusSV(
        id="craftSV.TEST.DEL.001", haplotype=1,
        sv_type=SVType.DELETION,
        chrom="chr1", position=1000,
        ref_span=ref_span, sequence="",
    )


def _inv(ref_span: int = 10) -> ResolvedSingleLocusSV:
    return ResolvedSingleLocusSV(
        id="craftSV.TEST.INV.001", haplotype=1,
        sv_type=SVType.INVERSION,
        chrom="chr1", position=1000,
        ref_span=ref_span, sequence="",
    )


def _dup(ref_span: int = 10) -> ResolvedSingleLocusSV:
    return ResolvedSingleLocusSV(
        id="craftSV.TEST.DUP.001", haplotype=1,
        sv_type=SVType.DUPLICATION,
        chrom="chr1", position=1000,
        ref_span=ref_span, sequence="",
    )


# ---------------------------------------------------------------------------
# Guard fires for zero-svlen SVs
# ---------------------------------------------------------------------------

class TestSVLenGuardRaisesOnZero:
    def test_insertion_empty_sequence_raises(self):
        with pytest.raises(ValueError, match="svlen=0"):
            _ins(sequence="")

    def test_deletion_zero_ref_span_raises(self):
        with pytest.raises(ValueError, match="svlen=0"):
            _del(ref_span=0)

    def test_inversion_zero_ref_span_raises(self):
        with pytest.raises(ValueError, match="svlen=0"):
            _inv(ref_span=0)

    def test_duplication_zero_ref_span_raises(self):
        with pytest.raises(ValueError, match="svlen=0"):
            _dup(ref_span=0)

    def test_error_message_includes_sv_id(self):
        with pytest.raises(ValueError, match="craftSV.TEST.INS.001"):
            _ins(sequence="")

    def test_error_message_includes_sv_type(self):
        with pytest.raises(ValueError, match="insertion"):
            _ins(sequence="")


# ---------------------------------------------------------------------------
# Guard does not fire for valid SVs
# ---------------------------------------------------------------------------

class TestSVLenGuardAcceptsValid:
    def test_insertion_with_sequence_ok(self):
        sv = _ins(sequence="ACGT")
        assert sv.svlen == 4

    def test_deletion_with_ref_span_ok(self):
        sv = _del(ref_span=10)
        assert sv.svlen == 10

    def test_inversion_with_ref_span_ok(self):
        sv = _inv(ref_span=5)
        assert sv.svlen == 5

    def test_duplication_with_ref_span_ok(self):
        sv = _dup(ref_span=20)
        assert sv.svlen == 20

    def test_single_base_insertion_ok(self):
        sv = _ins(sequence="A")
        assert sv.svlen == 1

    def test_single_base_deletion_ok(self):
        sv = _del(ref_span=1)
        assert sv.svlen == 1


# ---------------------------------------------------------------------------
# svlen property semantics
# ---------------------------------------------------------------------------

class TestSVLenProperty:
    def test_insertion_svlen_is_sequence_length(self):
        sv = _ins(sequence="ACGTACGT")
        assert sv.svlen == 8

    def test_deletion_svlen_is_ref_span(self):
        sv = _del(ref_span=42)
        assert sv.svlen == 42

    def test_inversion_svlen_is_ref_span(self):
        sv = _inv(ref_span=100)
        assert sv.svlen == 100

    def test_duplication_svlen_is_ref_span(self):
        sv = _dup(ref_span=50)
        assert sv.svlen == 50

    def test_insertion_ref_span_not_counted(self):
        """For insertions ref_span is always 0; svlen comes from sequence only."""
        sv = _ins(sequence="ACGT")
        assert sv.ref_span == 0
        assert sv.svlen == len(sv.sequence)
