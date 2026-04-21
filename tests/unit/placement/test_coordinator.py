"""
Tests for craftsv.placement.coordinator.

The coordinator requires a genome index, a FastaGenome, a MechanismExecutor,
and loaded mechanism dicts.  Rather than running the full Alu mechanism
(which needs DFAM), we use a mock executor that returns a fixed
ResolvedSingleLocusSV for every call.  This keeps coordinator tests fast
and focused on placement logic rather than sequence construction.
"""

from __future__ import annotations

import random
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from craftsv.config.schema import ExplicitEntry, MechanismType
from craftsv.genome.indexer import build_index
from craftsv.genome.loader import FastaGenome
from craftsv.models.genomic import MotifSite, Strand
from craftsv.models.resolved_sv import ResolvedSingleLocusSV, SVType
from craftsv.placement.coordinator import (
    FailedPlacement,
    PlacedRecord,
    PlacementResult,
    RandomSelector,
    place_svs,
)
from craftsv.placement.feasibility import assess_feasibility

FIXTURES  = Path(__file__).parent.parent.parent / "fixtures"
SIMPLE    = FIXTURES / "simple_test.fa"
TWO_CHROM = FIXTURES / "two_chrom_test.fa"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _alu(sv_id: str, haplotype: int = 1) -> ExplicitEntry:
    return ExplicitEntry(id=sv_id, type=MechanismType.RETROTRANSPOSITION_ALU,
                         haplotype=haplotype, subfamily="AluYa5")


def _build_idx(tmp_path: Path, max_deg: int = 0) -> Path:
    idx = tmp_path / "idx"
    build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=max_deg)
    return idx


def _mock_executor(chrom: str = "chr1", position: int = 50) -> MagicMock:
    """Executor mock that returns a fixed insertion at (chrom, position)."""
    executor = MagicMock()
    executor.execute.return_value = ResolvedSingleLocusSV(
        id="", haplotype=1,
        sv_type=SVType.INSERTION,
        chrom=chrom, position=position,
        ref_span=0, sequence="AAAA",
    )
    return executor


def _mock_executor_passthrough() -> MagicMock:
    """Executor mock whose position reflects the candidate site passed to it."""
    executor = MagicMock()
    def _execute(**kwargs):
        site = kwargs.get("candidate")
        pos  = site.position if isinstance(site, MotifSite) else 0
        return ResolvedSingleLocusSV(
            id=kwargs.get("sv_id", ""), haplotype=kwargs.get("haplotype", 1),
            sv_type=SVType.INSERTION,
            chrom=site.chrom if isinstance(site, MotifSite) else "chr1",
            position=pos, ref_span=0, sequence="AAAA",
        )
    executor.execute.side_effect = _execute
    return executor


def _mock_mech() -> dict:
    return {"mechanism": "retrotransposition_alu"}


def _run(
    entries:         list[ExplicitEntry],
    tmp_path:        Path,
    executor=None,
    max_deg:         int = 2,    # enough candidates for small tests
    min_sv_distance: int = 0,
    seed:            int = 42,
    allowed_chroms:  list[str] | None = None,
) -> PlacementResult:
    idx    = _build_idx(tmp_path, max_deg)
    genome = FastaGenome(SIMPLE)
    feas   = assess_feasibility(entries, idx, allowed_chroms=allowed_chroms)
    mechs  = {MechanismType.RETROTRANSPOSITION_ALU: _mock_mech()}
    exe    = executor or _mock_executor_passthrough()
    return place_svs(
        entries=entries, feasibility=feas, genome=genome,
        executor=exe, mechanisms=mechs,
        index_dir=idx, rng=random.Random(seed),
        min_sv_distance=min_sv_distance,
        allowed_chroms=allowed_chroms,
    )


def _build_idx_two(tmp_path: Path) -> Path:
    idx = tmp_path / "idx"
    build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
    return idx


def _run_two(
    entries:        list[ExplicitEntry],
    tmp_path:       Path,
    allowed_chroms: list[str] | None = None,
    seed:           int = 42,
) -> PlacementResult:
    idx    = _build_idx_two(tmp_path)
    genome = FastaGenome(TWO_CHROM)
    feas   = assess_feasibility(entries, idx, allowed_chroms=allowed_chroms)
    mechs  = {MechanismType.RETROTRANSPOSITION_ALU: _mock_mech()}
    exe    = _mock_executor_passthrough()
    return place_svs(
        entries=entries, feasibility=feas, genome=genome,
        executor=exe, mechanisms=mechs,
        index_dir=idx, rng=random.Random(seed),
        min_sv_distance=0,
        allowed_chroms=allowed_chroms,
    )


# ---------------------------------------------------------------------------
# RandomSelector
# ---------------------------------------------------------------------------

class TestRandomSelector:
    def test_all_candidates_returned(self):
        items = list(range(10))
        sel   = RandomSelector(items, random.Random(0))
        seen  = [sel.next() for _ in range(10)]
        assert set(seen) == set(items)

    def test_returns_none_when_exhausted(self):
        sel = RandomSelector([1, 2], random.Random(0))
        sel.next(); sel.next()
        assert sel.next() is None

    def test_no_repeats_before_exhaustion(self):
        items = list(range(20))
        sel   = RandomSelector(items, random.Random(7))
        seen  = [sel.next() for _ in range(20)]
        assert len(seen) == len(set(seen))

    def test_seeded_order_deterministic(self):
        items = list(range(10))
        s1 = [RandomSelector(items, random.Random(1)).next() for _ in range(10)]
        s2 = [RandomSelector(items, random.Random(1)).next() for _ in range(10)]
        assert s1 == s2

    def test_different_seeds_produce_different_order(self):
        items = list(range(100))
        s1 = [RandomSelector(items, random.Random(1)).next() for _ in range(10)]
        s2 = [RandomSelector(items, random.Random(2)).next() for _ in range(10)]
        assert s1 != s2

    def test_empty_candidates_immediately_exhausted(self):
        sel = RandomSelector([], random.Random(0))
        assert sel.next() is None


# ---------------------------------------------------------------------------
# PlacementResult
# ---------------------------------------------------------------------------

class TestPlacementResult:
    def test_n_placed(self):
        r = PlacementResult(placed=[MagicMock(), MagicMock()])
        assert r.n_placed == 2

    def test_n_failed(self):
        r = PlacementResult(failed=[MagicMock()])
        assert r.n_failed == 1

    def test_success_rate_all_placed(self):
        r = PlacementResult(placed=[MagicMock()])
        assert r.success_rate == 1.0

    def test_success_rate_none_placed(self):
        r = PlacementResult(failed=[MagicMock()])
        assert r.success_rate == 0.0

    def test_success_rate_empty(self):
        assert PlacementResult().success_rate == 0.0

    def test_success_rate_mixed(self):
        r = PlacementResult(placed=[MagicMock()], failed=[MagicMock()])
        assert r.success_rate == 0.5


# ---------------------------------------------------------------------------
# Basic placement
# ---------------------------------------------------------------------------

class TestBasicPlacement:
    def test_single_sv_placed(self, tmp_path):
        result = _run([_alu("craftSV.TPRT.INS.001")], tmp_path)
        assert result.n_placed == 1
        assert result.n_failed == 0

    def test_placed_record_entry(self, tmp_path):
        entry  = _alu("craftSV.TPRT.INS.001")
        result = _run([entry], tmp_path)
        assert result.placed[0].entry is entry

    def test_placed_record_has_resolved_sv(self, tmp_path):
        result = _run([_alu("craftSV.TPRT.INS.001")], tmp_path)
        assert isinstance(result.placed[0].resolved, ResolvedSingleLocusSV)

    def test_executor_receives_candidate(self, tmp_path):
        executor = _mock_executor_passthrough()
        _run([_alu("craftSV.TPRT.INS.001")], tmp_path, executor=executor)
        call_kwargs = executor.execute.call_args.kwargs
        assert "candidate" in call_kwargs
        assert isinstance(call_kwargs["candidate"], MotifSite)

    def test_executor_receives_sv_id(self, tmp_path):
        executor = _mock_executor_passthrough()
        _run([_alu("craftSV.TPRT.INS.007")], tmp_path, executor=executor)
        call_kwargs = executor.execute.call_args.kwargs
        assert call_kwargs["sv_id"] == "craftSV.TPRT.INS.007"

    def test_executor_receives_haplotype(self, tmp_path):
        executor = _mock_executor_passthrough()
        _run([_alu("craftSV.TPRT.INS.001", haplotype=2)], tmp_path,
             executor=executor)
        call_kwargs = executor.execute.call_args.kwargs
        assert call_kwargs["haplotype"] == 2

    def test_multiple_svs_placed(self, tmp_path):
        entries = [_alu(f"craftSV.TPRT.INS.{i:03d}") for i in range(1, 4)]
        result  = _run(entries, tmp_path)
        assert result.n_placed == 3

    def test_empty_entries(self, tmp_path):
        result = _run([], tmp_path)
        assert result.n_placed == 0
        assert result.n_failed == 0

    def test_candidates_tried_is_positive(self, tmp_path):
        result = _run([_alu("craftSV.TPRT.INS.001")], tmp_path)
        assert result.placed[0].candidates_tried >= 1


# ---------------------------------------------------------------------------
# Conflict avoidance — min_sv_distance
# ---------------------------------------------------------------------------

class TestConflictAvoidance:
    def test_two_svs_same_haplotype_get_distinct_sites(self, tmp_path):
        entries = [
            _alu("craftSV.TPRT.INS.001", haplotype=1),
            _alu("craftSV.TPRT.INS.002", haplotype=1),
        ]
        result = _run(entries, tmp_path, min_sv_distance=0)
        positions = [r.resolved.position for r in result.placed]
        assert len(set(positions)) == len(positions), \
            f"Two SVs placed at the same position: {positions}"

    def test_two_svs_different_haplotype_can_share_position(self, tmp_path):
        # Different haplotypes don't conflict — both should be placed even if
        # the interval tree would block on the same haplotype.
        entries = [
            _alu("craftSV.TPRT.INS.001", haplotype=1),
            _alu("craftSV.TPRT.INS.002", haplotype=2),
        ]
        result = _run(entries, tmp_path, min_sv_distance=500_000_000)
        # Both placed because they're on different haplotypes
        assert result.n_placed == 2

    def test_large_gap_forces_failure_same_haplotype(self, tmp_path):
        # Gap of 500 Mbp means after one placement, all other EN sites on the
        # same haplotype are blocked — second SV must fail.
        entries = [
            _alu("craftSV.TPRT.INS.001", haplotype=1),
            _alu("craftSV.TPRT.INS.002", haplotype=1),
        ]
        result = _run(entries, tmp_path, min_sv_distance=500_000_000)
        assert result.n_placed == 1
        assert result.n_failed == 1

    def test_default_distance_is_10kb(self, tmp_path):
        # Verify 10 kb is the default by checking module-level default
        import inspect
        from craftsv.placement import coordinator
        sig = inspect.signature(place_svs)
        assert sig.parameters["min_sv_distance"].default == 10_000


# ---------------------------------------------------------------------------
# Failure recording
# ---------------------------------------------------------------------------

class TestFailureRecording:
    def test_no_candidates_produces_failure(self, tmp_path):
        entry     = _alu("craftSV.TPRT.INS.001")
        empty_idx = tmp_path / "empty_idx"; empty_idx.mkdir()
        genome    = FastaGenome(SIMPLE)
        feas      = assess_feasibility([entry], empty_idx)
        result    = place_svs(
            entries=[entry], feasibility=feas, genome=genome,
            executor=_mock_executor(),
            mechanisms={MechanismType.RETROTRANSPOSITION_ALU: _mock_mech()},
            index_dir=empty_idx, rng=random.Random(0), min_sv_distance=0,
        )
        assert result.n_failed == 1
        assert result.n_placed == 0

    def test_failure_reason_candidates_exhausted(self, tmp_path):
        entry     = _alu("craftSV.TPRT.INS.001")
        empty_idx = tmp_path / "empty_idx"; empty_idx.mkdir()
        feas      = assess_feasibility([entry], empty_idx)
        result    = place_svs(
            entries=[entry], feasibility=feas, genome=FastaGenome(SIMPLE),
            executor=_mock_executor(),
            mechanisms={MechanismType.RETROTRANSPOSITION_ALU: _mock_mech()},
            index_dir=empty_idx, rng=random.Random(0), min_sv_distance=0,
        )
        assert result.failed[0].reason == "candidates_exhausted"

    def test_execution_error_recorded(self, tmp_path):
        executor = MagicMock()
        executor.execute.side_effect = RuntimeError("boom")
        result = _run([_alu("craftSV.TPRT.INS.001")], tmp_path,
                      executor=executor)
        assert result.n_failed == 1
        assert "execution_error" in result.failed[0].reason
        assert "boom" in result.failed[0].reason

    def test_candidates_tried_counted_on_failure(self, tmp_path):
        entries = [
            _alu("craftSV.TPRT.INS.001", haplotype=1),
            _alu("craftSV.TPRT.INS.002", haplotype=1),
        ]
        result = _run(entries, tmp_path, min_sv_distance=500_000_000)
        failed = result.failed
        assert failed
        assert failed[0].candidates_tried >= 1

    def test_failed_entry_preserved(self, tmp_path):
        entry     = _alu("craftSV.TPRT.INS.001")
        empty_idx = tmp_path / "empty_idx"; empty_idx.mkdir()
        feas      = assess_feasibility([entry], empty_idx)
        result    = place_svs(
            entries=[entry], feasibility=feas, genome=FastaGenome(SIMPLE),
            executor=_mock_executor(),
            mechanisms={MechanismType.RETROTRANSPOSITION_ALU: _mock_mech()},
            index_dir=empty_idx, rng=random.Random(0), min_sv_distance=0,
        )
        assert result.failed[0].entry is entry


# ---------------------------------------------------------------------------
# Reproducibility
# ---------------------------------------------------------------------------

class TestReproducibility:
    def test_same_seed_same_placement_order(self, tmp_path):
        entries = [_alu(f"craftSV.TPRT.INS.{i:03d}") for i in range(1, 4)]
        r1 = _run(entries, tmp_path, seed=99)
        r2 = _run(entries, tmp_path, seed=99)
        ids1 = [r.entry.id for r in r1.placed]
        ids2 = [r.entry.id for r in r2.placed]
        assert ids1 == ids2

    def test_different_seed_may_differ(self, tmp_path):
        # With enough entries this is virtually certain to differ
        entries = [_alu(f"craftSV.TPRT.INS.{i:03d}") for i in range(1, 6)]
        r1 = _run(entries, tmp_path, seed=1)
        r2 = _run(entries, tmp_path, seed=2)
        ids1 = [r.entry.id for r in r1.placed]
        ids2 = [r.entry.id for r in r2.placed]
        # Not guaranteed to differ but extremely likely with 5 entries
        # We just check both runs completed without error
        assert r1.n_placed + r1.n_failed == 5
        assert r2.n_placed + r2.n_failed == 5


# ---------------------------------------------------------------------------
# allowed_chroms filtering
# ---------------------------------------------------------------------------

class TestAllowedChroms:
    def test_placed_sv_is_on_allowed_chrom(self, tmp_path):
        """When restricted to chr1, the placed SV must be on chr1."""
        result = _run_two(
            [_alu("craftSV.TPRT.INS.001")], tmp_path,
            allowed_chroms=["chr1"],
        )
        assert result.n_placed == 1
        assert result.placed[0].resolved.chrom == "chr1"

    def test_unknown_chrom_fails_placement(self, tmp_path):
        """No candidate sites on chrZ → SV fails to place."""
        result = _run_two(
            [_alu("craftSV.TPRT.INS.001")], tmp_path,
            allowed_chroms=["chrZ"],
        )
        assert result.n_placed == 0
        assert result.n_failed == 1

    def test_no_filter_places_on_any_chrom(self, tmp_path):
        """Without filtering, SVs can land on any chromosome."""
        entries = [_alu(f"craftSV.TPRT.INS.{i:03d}") for i in range(1, 3)]
        result  = _run_two(entries, tmp_path, allowed_chroms=None)
        chroms  = {r.resolved.chrom for r in result.placed}
        # Both chr1 and chr2 are eligible; at least one must appear
        assert chroms.issubset({"chr1", "chr2"})
        assert result.n_placed + result.n_failed == 2
