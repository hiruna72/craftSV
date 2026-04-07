"""
Tests for craftsv.placement.feasibility.

assess_feasibility() reads the genome index to count EN sites.  Tests
build a real index in tmp_path using the simple_test.fa fixture.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from craftsv.config.schema import ExplicitEntry, MechanismType, OnCapacityExceeded
from craftsv.genome.indexer import build_index
from craftsv.genome.loader import FastaGenome
from craftsv.placement.feasibility import (
    FeasibilityError,
    assess_feasibility,
    ClassCapacity,
)

FIXTURES  = Path(__file__).parent.parent.parent / "fixtures"
SIMPLE    = FIXTURES / "simple_test.fa"
TWO_CHROM = FIXTURES / "two_chrom_test.fa"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _alu(sv_id: str, haplotype: int = 1) -> ExplicitEntry:
    return ExplicitEntry(id=sv_id, type=MechanismType.RETROTRANSPOSITION_ALU,
                         haplotype=haplotype, subfamily="AluYa5")


def _nahr_del(sv_id: str, haplotype: int = 1) -> ExplicitEntry:
    return ExplicitEntry(id=sv_id, type=MechanismType.NAHR_DELETION,
                         haplotype=haplotype)


def _build(tmp_path: Path, max_deg: int = 0) -> Path:
    idx = tmp_path / "idx"
    build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=max_deg)
    return idx


def _build_two(tmp_path: Path) -> Path:
    idx = tmp_path / "idx"
    build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
    return idx


# ---------------------------------------------------------------------------
# Basic structure
# ---------------------------------------------------------------------------

class TestFeasibilityBasic:
    def test_returns_feasibility_report(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([_alu("craftSV.TPRT.INS.001")], idx)
        assert report is not None

    def test_tprt_pool_in_classes(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([_alu("craftSV.TPRT.INS.001")], idx)
        labels = {c.label for c in report.classes}
        assert "tprt_pool" in labels

    def test_class_capacity_fields(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([_alu("craftSV.TPRT.INS.001")], idx)
        cap = next(c for c in report.classes if c.label == "tprt_pool")
        assert isinstance(cap, ClassCapacity)
        assert cap.requested == 1
        assert cap.available >= 1


# ---------------------------------------------------------------------------
# Under capacity — no issues
# ---------------------------------------------------------------------------

class TestUnderCapacity:
    def test_no_errors_when_under_capacity(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([_alu("craftSV.TPRT.INS.001")], idx)
        assert not report.has_errors

    def test_adjusted_equals_requested_when_under(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([_alu("craftSV.TPRT.INS.001")], idx)
        cap = next(c for c in report.classes if c.label == "tprt_pool")
        assert cap.adjusted == cap.requested

    def test_is_over_capacity_false(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([_alu("craftSV.TPRT.INS.001")], idx)
        cap = next(c for c in report.classes if c.label == "tprt_pool")
        assert not cap.is_over_capacity


# ---------------------------------------------------------------------------
# Over capacity — reduce policy
# ---------------------------------------------------------------------------

class TestOverCapacityReduce:
    def _overcrowded(self, tmp_path):
        # exact matches only → 3 sites in simple_test.fa
        idx = _build(tmp_path, max_deg=0)
        entries = [_alu(f"craftSV.TPRT.INS.{i:03d}") for i in range(1, 1001)]
        return assess_feasibility(entries, idx,
                                  on_capacity_exceeded=OnCapacityExceeded.REDUCE)

    def test_adjusted_capped_at_available(self, tmp_path):
        report = self._overcrowded(tmp_path)
        cap = next(c for c in report.classes if c.label == "tprt_pool")
        assert cap.adjusted == cap.available

    def test_warning_issued(self, tmp_path):
        report = self._overcrowded(tmp_path)
        checks = {w.check for w in report.issues.warnings}
        assert "capacity_reduced" in checks

    def test_no_error_on_reduce(self, tmp_path):
        report = self._overcrowded(tmp_path)
        assert not report.has_errors

    def test_reduction_amount_correct(self, tmp_path):
        report = self._overcrowded(tmp_path)
        cap = next(c for c in report.classes if c.label == "tprt_pool")
        assert cap.reduction == cap.requested - cap.available


# ---------------------------------------------------------------------------
# Over capacity — fail policy
# ---------------------------------------------------------------------------

class TestOverCapacityFail:
    def test_raises_feasibility_error(self, tmp_path):
        idx = _build(tmp_path, max_deg=0)
        entries = [_alu(f"craftSV.TPRT.INS.{i:03d}") for i in range(1, 1001)]
        with pytest.raises(FeasibilityError, match="Capacity exceeded"):
            assess_feasibility(entries, idx,
                               on_capacity_exceeded=OnCapacityExceeded.FAIL)


# ---------------------------------------------------------------------------
# TPRT pool — multiple mechanism types share the budget
# ---------------------------------------------------------------------------

class TestTprtPooling:
    def test_alu_l1_share_pool(self, tmp_path):
        idx = _build(tmp_path)
        entries = [
            ExplicitEntry(id="craftSV.TPRT.INS.001",
                          type=MechanismType.RETROTRANSPOSITION_ALU,
                          haplotype=1, subfamily="AluYa5"),
            ExplicitEntry(id="craftSV.TPRT.INS.002",
                          type=MechanismType.RETROTRANSPOSITION_L1,
                          haplotype=1),
        ]
        report = assess_feasibility(entries, idx)
        # Only one pool entry, not two separate ones
        tprt_caps = [c for c in report.classes if c.label == "tprt_pool"]
        assert len(tprt_caps) == 1
        assert tprt_caps[0].requested == 2

    def test_adjusted_count_per_type(self, tmp_path):
        idx = _build(tmp_path)
        entries = [
            ExplicitEntry(id="craftSV.TPRT.INS.001",
                          type=MechanismType.RETROTRANSPOSITION_ALU,
                          haplotype=1, subfamily="AluYa5"),
        ]
        report = assess_feasibility(entries, idx)
        adj = report.adjusted_count(MechanismType.RETROTRANSPOSITION_ALU)
        assert adj == 1


# ---------------------------------------------------------------------------
# Stub mechanism types
# ---------------------------------------------------------------------------

class TestStubMechanism:
    def test_nahr_produces_warning(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([_nahr_del("craftSV.NAHR.DEL.001")], idx)
        checks = {w.check for w in report.issues.warnings}
        assert "index_stub" in checks

    def test_nahr_not_an_error(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([_nahr_del("craftSV.NAHR.DEL.001")], idx)
        assert not report.has_errors

    def test_nahr_adjusted_equals_requested(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([_nahr_del("craftSV.NAHR.DEL.001")], idx)
        cap = next(c for c in report.classes if c.label == "nahr_deletion")
        assert cap.adjusted == cap.requested


# ---------------------------------------------------------------------------
# Empty entries list
# ---------------------------------------------------------------------------

class TestEmptyEntries:
    def test_empty_no_errors(self, tmp_path):
        idx = _build(tmp_path)
        report = assess_feasibility([], idx)
        assert not report.has_errors
        assert report.classes == []


# ---------------------------------------------------------------------------
# allowed_chroms filtering
# ---------------------------------------------------------------------------

class TestAllowedChroms:
    def test_no_filter_uses_all_sites(self, tmp_path):
        idx     = _build_two(tmp_path)
        report  = assess_feasibility([_alu("craftSV.TPRT.INS.001")], idx)
        cap     = next(c for c in report.classes if c.label == "tprt_pool")
        unfiltered_available = cap.available
        assert unfiltered_available > 0

    def test_single_chrom_reduces_available_count(self, tmp_path):
        from craftsv.genome.indexer import load_en_sites
        idx      = _build_two(tmp_path)
        all_n    = len(load_en_sites(idx))
        chr1_n   = len(load_en_sites(idx, allowed_chroms=["chr1"]))
        report   = assess_feasibility(
            [_alu("craftSV.TPRT.INS.001")], idx,
            allowed_chroms=["chr1"],
        )
        cap = next(c for c in report.classes if c.label == "tprt_pool")
        assert cap.available == chr1_n
        assert cap.available < all_n

    def test_unknown_chrom_gives_zero_available(self, tmp_path):
        idx    = _build_two(tmp_path)
        report = assess_feasibility(
            [_alu("craftSV.TPRT.INS.001")], idx,
            allowed_chroms=["chrZ"],
        )
        cap = next(c for c in report.classes if c.label == "tprt_pool")
        assert cap.available == 0

    def test_pre_loaded_sites_used_directly(self, tmp_path):
        """When en_sites is pre-loaded (already filtered), allowed_chroms
        does not re-filter — the pre-loaded count is used as-is."""
        from craftsv.genome.indexer import load_en_sites
        idx      = _build_two(tmp_path)
        chr1_sites = load_en_sites(idx, allowed_chroms=["chr1"])
        report   = assess_feasibility(
            [_alu("craftSV.TPRT.INS.001")], idx,
            en_sites=chr1_sites,
        )
        cap = next(c for c in report.classes if c.label == "tprt_pool")
        assert cap.available == len(chr1_sites)
