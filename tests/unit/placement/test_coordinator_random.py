"""Placement of random_insertion / random_deletion through the coordinator.

Uses the REAL executor and default registry (no mock): the position is chosen
inside the mechanism, so the coordinator's post-execute reservation check can
only be exercised against the real thing.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from craftsv.config.schema import ExplicitEntry, MechanismType
from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.registry import OperationRegistry
from craftsv.placement.coordinator import _build_queue, place_svs
from craftsv.placement.feasibility import (
    ClassCapacity,
    FeasibilityReport,
    assess_feasibility,
)
from craftsv.placement.random_regions import build_random_region_pool

DEFS = Path(__file__).parent.parent.parent.parent / "craftsv" / "mechanisms" / "definitions"

RI = MechanismType.RANDOM_INSERTION
RD = MechanismType.RANDOM_DELETION


class FakeGenome:
    """Only what place_svs needs for random SVs: chromosome names and lengths."""
    def __init__(self, lengths):
        self._lengths = dict(lengths)
    @property
    def chromosomes(self):
        return list(self._lengths)
    def chromosome_length(self, chrom):
        return self._lengths[chrom]


GENOME = FakeGenome({"chr1": 1_000_000, "chr2": 500_000})


def _entry(mtype, n, haplotype=1, **params):
    tag = "RNDINS.INS" if mtype == RI else "RNDDEL.DEL"
    return ExplicitEntry(id=f"craftSV.{tag}.{n:03d}", type=mtype,
                         haplotype=haplotype, **params)


def _run(entries, *, seed=1, gap=1000, pool=None, genome=GENOME,
         allowed_chroms=None, tmp_path=Path("/nonexistent_idx")):
    executor = MechanismExecutor(OperationRegistry.build_default())
    mechanisms = {
        t: executor.load_mechanism(DEFS / f"{t.value}.yaml")
        for t in {e.type for e in entries}
    }
    feasibility = assess_feasibility(entries, tmp_path)
    return place_svs(
        entries=entries, feasibility=feasibility, genome=genome,
        executor=executor, mechanisms=mechanisms, index_dir=tmp_path,
        rng=random.Random(seed), min_sv_distance=gap,
        allowed_chroms=allowed_chroms, random_pool=pool,
    )


def _window(rec, gap):
    sv = rec.resolved
    return (sv.chrom, rec.entry.haplotype,
            max(0, sv.position - gap), sv.position + sv.ref_span + gap)


def _assert_windows_disjoint(result, gap):
    by_key = {}
    for rec in result.placed:
        c, h, s, e = _window(rec, gap)
        by_key.setdefault((c, h), []).append((s, e, rec.entry.id))
    for wins in by_key.values():
        wins.sort()
        for (s1, e1, id1), (s2, e2, id2) in zip(wins, wins[1:]):
            assert e1 <= s2, f"{id1} window overlaps {id2}"


# ---------------------------------------------------------------------------

class TestBasicPlacement:
    def test_all_placed_on_whole_genome(self):
        entries = [_entry(RI, i) for i in range(1, 11)] + [_entry(RD, i) for i in range(1, 11)]
        result = _run(entries)
        assert result.n_placed == 20 and result.n_failed == 0

    def test_types_preserved(self):
        result = _run([_entry(RI, 1), _entry(RD, 1)])
        kinds = {r.entry.type: r.resolved.sv_type.value for r in result.placed}
        assert kinds == {RI: "insertion", RD: "deletion"}

    def test_chroms_come_from_genome(self):
        result = _run([_entry(RI, i) for i in range(1, 31)])
        assert {r.resolved.chrom for r in result.placed} <= {"chr1", "chr2"}

    def test_both_chromosomes_used(self):
        result = _run([_entry(RI, i) for i in range(1, 41)])
        assert {r.resolved.chrom for r in result.placed} == {"chr1", "chr2"}

    def test_positions_inside_chromosome(self):
        result = _run([_entry(RD, i) for i in range(1, 31)])
        for r in result.placed:
            sv = r.resolved
            assert 1 <= sv.position and sv.position + sv.ref_span <= GENOME.chromosome_length(sv.chrom)

    def test_whole_genome_pool_built_when_none_given(self):
        # random_pool=None must not leave random SVs unplaceable.
        assert _run([_entry(RI, 1)], pool=None).n_placed == 1

    def test_ids_and_haplotypes_carried_through(self):
        result = _run([_entry(RI, 1, haplotype=2)])
        rec = result.placed[0]
        assert rec.resolved.id == "craftSV.RNDINS.INS.001" and rec.resolved.haplotype == 2


class TestAllowedChromosomes:
    def test_restricts_whole_genome_pool(self):
        result = _run([_entry(RI, i) for i in range(1, 21)], allowed_chroms=["chr2"])
        assert {r.resolved.chrom for r in result.placed} == {"chr2"}

    def test_restricts_bed_pool(self):
        pool = build_random_region_pool(
            {"chr1": 1_000_000, "chr2": 500_000}, allowed_chroms=["chr1"],
            bed_regions=[("chr1", 0, 50_000), ("chr2", 0, 50_000)])
        result = _run([_entry(RI, i) for i in range(1, 11)], pool=pool)
        assert {r.resolved.chrom for r in result.placed} == {"chr1"}


class TestBedRegions:
    BED = [("chr1", 100_000, 200_000), ("chr2", 0, 80_000)]

    def _pool(self):
        return build_random_region_pool({"chr1": 1_000_000, "chr2": 500_000}, bed_regions=self.BED)

    def _inside(self, sv):
        return any(c == sv.chrom and s <= sv.position and sv.position + sv.ref_span <= e
                   for c, s, e in self.BED)

    def test_insertions_inside_bed(self):
        result = _run([_entry(RI, i) for i in range(1, 21)], pool=self._pool())
        assert result.n_placed == 20
        assert all(self._inside(r.resolved) for r in result.placed)

    def test_deletions_entirely_inside_bed(self):
        result = _run([_entry(RD, i) for i in range(1, 21)], pool=self._pool())
        assert result.n_placed == 20
        assert all(self._inside(r.resolved) for r in result.placed)

    def test_deletion_fits_region_shorter_than_size_max(self):
        # 300 bp region, default size [50, 10000]: size must be truncated to fit.
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 5000, 5300)])
        result = _run([_entry(RD, 1)], pool=pool, gap=0)
        sv = result.placed[0].resolved
        assert 5000 <= sv.position and sv.position + sv.ref_span <= 5300
        assert 50 <= sv.ref_span <= 300


class TestReservation:
    def test_windows_disjoint_on_same_haplotype(self):
        entries = [_entry(RI, i) for i in range(1, 31)] + [_entry(RD, i) for i in range(1, 31)]
        for seed in range(5):
            _assert_windows_disjoint(_run(entries, seed=seed, gap=5000), 5000)

    def test_different_haplotypes_do_not_block_each_other(self):
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 0, 1500)])
        entries = [_entry(RI, 1, haplotype=1), _entry(RI, 2, haplotype=2)]
        assert _run(entries, pool=pool, gap=1000).n_placed == 2

    def test_same_haplotype_second_sv_blocked_in_tiny_region(self):
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 0, 1500)])
        entries = [_entry(RI, 1), _entry(RI, 2)]
        result = _run(entries, pool=pool, gap=1000)
        assert result.n_placed == 1 and result.n_failed == 1

    def test_discarded_draws_leave_no_reservation(self):
        # Saturate a small region; whatever was placed must still be mutually
        # disjoint, i.e. rejected draws did not reserve anything.
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 0, 60_000)])
        entries = [_entry(RI, i) for i in range(1, 41)]
        result = _run(entries, pool=pool, gap=2000)
        assert 0 < result.n_placed < 40
        _assert_windows_disjoint(result, 2000)

    def test_gap_zero_allows_adjacent_placement(self):
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 0, 400)])
        entries = [_entry(RI, i) for i in range(1, 6)]
        assert _run(entries, pool=pool, gap=0).n_placed >= 2


class TestFailures:
    def test_max_attempts_reason_counts_blocked(self):
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 0, 1500)])
        result = _run([_entry(RI, 1), _entry(RI, 2)], pool=pool, gap=1000)
        reason = result.failed[0].reason
        assert reason.startswith("max_attempts_exceeded: 1000 draws")
        assert "1000 blocked by reserved intervals" in reason
        assert "0 regions too small" in reason
        assert result.failed[0].candidates_tried == 1000

    def test_deletion_region_too_small_for_default_min_size(self):
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 5000, 5040)])
        result = _run([_entry(RD, 1)], pool=pool)
        assert result.n_failed == 1
        assert "1000 regions too small for the minimum size" in result.failed[0].reason

    def test_too_small_uses_entry_size_override(self):
        # 150 bp region: fine for the default minimum (50), too small for [200, 300].
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 5000, 5150)])
        assert _run([_entry(RD, 1)], pool=pool, gap=0).n_placed == 1
        assert _run([_entry(RD, 1, size=[200, 300])], pool=pool, gap=0).n_failed == 1

    def test_insertion_unaffected_by_size_minimum(self):
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 5000, 5040)])
        assert _run([_entry(RI, 1)], pool=pool).n_placed == 1

    def test_insertion_skips_region_with_no_valid_position(self):
        # [0, 1) has no position >= 1: it must be redrawn, not an execution_error.
        pool = build_random_region_pool(
            {"chr1": 1_000_000}, bed_regions=[("chr1", 0, 1), ("chr1", 5000, 5001)])
        for seed in range(20):
            result = _run([_entry(RI, 1)], pool=pool, seed=seed, gap=0)
            assert result.n_placed == 1
            assert result.placed[0].resolved.position == 5000

    def test_insertion_only_unusable_region_fails_too_small(self):
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 0, 1)])
        result = _run([_entry(RI, 1)], pool=pool)
        assert result.n_failed == 1
        reason = result.failed[0].reason
        assert reason.startswith("max_attempts_exceeded") and "1000 regions too small" in reason

    def test_empty_pool_reports_dedicated_reason(self):
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chrZ", 0, 10)])
        result = _run([_entry(RI, 1)], pool=pool)
        assert result.failed[0].reason == "no_regions_for_random_sampling"
        assert result.failed[0].candidates_tried == 0

    def test_failed_sv_does_not_stop_others(self):
        pool = build_random_region_pool({"chr1": 1_000_000}, bed_regions=[("chr1", 0, 1500)])
        entries = [_entry(RI, 1, haplotype=1), _entry(RI, 2, haplotype=1), _entry(RI, 3, haplotype=2)]
        result = _run(entries, pool=pool, gap=1000)
        assert result.n_placed == 2 and result.n_failed == 1


class TestSizeOverride:
    def test_insertion_size_override_respected(self):
        result = _run([_entry(RI, i, size=[100, 150]) for i in range(1, 21)])
        assert all(100 <= len(r.resolved.sequence) <= 150 for r in result.placed)

    def test_deletion_size_override_respected(self):
        result = _run([_entry(RD, i, size=[100, 150]) for i in range(1, 21)])
        assert all(100 <= r.resolved.ref_span <= 150 for r in result.placed)

    def test_gc_parameter_reaches_mechanism(self):
        result = _run([_entry(RI, 1, gc=0.8, size=[5000, 5000])])
        assert result.placed[0].resolved.metadata["gc_requested"] == 0.8


class TestReproducibility:
    ENTRIES = staticmethod(lambda: [_entry(RI, i) for i in range(1, 11)]
                           + [_entry(RD, i) for i in range(1, 11)])

    @staticmethod
    def _sig(result):
        return [(r.resolved.id, r.resolved.chrom, r.resolved.position,
                 r.resolved.ref_span, r.resolved.sequence) for r in result.placed]

    def test_same_seed_same_result(self):
        assert self._sig(_run(self.ENTRIES(), seed=9)) == self._sig(_run(self.ENTRIES(), seed=9))

    def test_different_seed_differs(self):
        assert self._sig(_run(self.ENTRIES(), seed=9)) != self._sig(_run(self.ENTRIES(), seed=10))


class TestQueueOrder:
    def test_random_entries_placed_after_scarcer_pools(self):
        alu = ExplicitEntry(id="craftSV.TPRT.INS.001",
                            type=MechanismType.RETROTRANSPOSITION_ALU, haplotype=1,
                            subfamily="AluYa5")
        rnd = [_entry(RI, 1), _entry(RD, 1)]
        report = FeasibilityReport(classes=[
            ClassCapacity("tprt_pool", requested=1, available=10, adjusted=1),
            ClassCapacity(RI.value, requested=1, available=0, adjusted=1, checked=False),
            ClassCapacity(RD.value, requested=1, available=0, adjusted=1, checked=False),
        ])
        for seed in range(10):
            queue = _build_queue(rnd + [alu], report, random.Random(seed))
            assert queue[0].id == alu.id
