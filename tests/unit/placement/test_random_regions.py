"""Tests for craftsv.placement.random_regions (pool, selector, builder)."""

import random

import pytest

from craftsv.models.genomic import RandomRegion
from craftsv.placement.random_regions import (
    RANDOM_MAX_ATTEMPTS,
    RandomRegionPool,
    RandomRegionSelector,
    build_random_region_pool,
)

LENGTHS = {"chr1": 1000, "chr2": 500, "chr3": 250}


class TestWholeGenomePool:
    def test_one_region_per_chromosome(self):
        pool = build_random_region_pool(LENGTHS)
        assert pool.regions == (("chr1", 0, 1000), ("chr2", 0, 500), ("chr3", 0, 250))

    def test_total_bases(self):
        assert build_random_region_pool(LENGTHS).total_bases == 1750

    def test_len_is_region_count(self):
        assert len(build_random_region_pool(LENGTHS)) == 3

    def test_allowed_chroms_restrict(self):
        pool = build_random_region_pool(LENGTHS, allowed_chroms=["chr2"])
        assert pool.regions == (("chr2", 0, 500),)

    def test_allowed_chroms_absent_from_genome_give_empty_pool(self):
        pool = build_random_region_pool(LENGTHS, allowed_chroms=["chrZ"])
        assert len(pool) == 0 and pool.total_bases == 0

    def test_no_notes(self):
        assert build_random_region_pool(LENGTHS).notes == ()


class TestBedPool:
    def test_intervals_used_as_regions(self):
        pool = build_random_region_pool(LENGTHS, bed_regions=[("chr1", 100, 200), ("chr2", 0, 50)])
        assert pool.regions == (("chr1", 100, 200), ("chr2", 0, 50))
        assert pool.total_bases == 150

    def test_clipped_to_chromosome_length(self):
        pool = build_random_region_pool(LENGTHS, bed_regions=[("chr3", 200, 9999)])
        assert pool.regions == (("chr3", 200, 250),)

    def test_interval_entirely_past_end_dropped(self):
        pool = build_random_region_pool(LENGTHS, bed_regions=[("chr3", 300, 400)])
        assert len(pool) == 0

    def test_overlapping_intervals_merged(self):
        pool = build_random_region_pool(LENGTHS, bed_regions=[("chr1", 0, 100), ("chr1", 50, 150)])
        assert pool.regions == (("chr1", 0, 150),)
        assert pool.total_bases == 150

    def test_touching_intervals_merged(self):
        pool = build_random_region_pool(LENGTHS, bed_regions=[("chr1", 0, 100), ("chr1", 100, 200)])
        assert pool.regions == (("chr1", 0, 200),)

    def test_contained_interval_absorbed(self):
        pool = build_random_region_pool(LENGTHS, bed_regions=[("chr1", 0, 500), ("chr1", 100, 200)])
        assert pool.regions == (("chr1", 0, 500),)

    def test_disjoint_intervals_kept_separate(self):
        pool = build_random_region_pool(LENGTHS, bed_regions=[("chr1", 0, 100), ("chr1", 200, 300)])
        assert len(pool) == 2

    def test_order_independent_of_bed_line_order(self):
        a = build_random_region_pool(LENGTHS, bed_regions=[("chr2", 0, 10), ("chr1", 5, 20)])
        b = build_random_region_pool(LENGTHS, bed_regions=[("chr1", 5, 20), ("chr2", 0, 10)])
        assert a.regions == b.regions == (("chr1", 5, 20), ("chr2", 0, 10))

    def test_unknown_chromosome_ignored_with_note(self):
        pool = build_random_region_pool(
            LENGTHS, bed_regions=[("chrZ", 0, 10), ("chrZ", 20, 30), ("chr1", 0, 10)])
        assert pool.regions == (("chr1", 0, 10),)
        assert len(pool.notes) == 1
        assert "2 interval(s)" in pool.notes[0] and "chrZ" in pool.notes[0]

    def test_disallowed_chromosome_dropped_silently(self):
        pool = build_random_region_pool(
            LENGTHS, allowed_chroms=["chr1"], bed_regions=[("chr1", 0, 10), ("chr2", 0, 10)])
        assert pool.regions == (("chr1", 0, 10),)
        assert pool.notes == ()

    def test_empty_bed_gives_empty_pool_not_whole_genome(self):
        pool = build_random_region_pool(LENGTHS, bed_regions=[])
        assert len(pool) == 0 and pool.total_bases == 0


class TestDraw:
    def test_draw_returns_random_region_from_pool(self):
        pool = build_random_region_pool(LENGTHS)
        rng = random.Random(0)
        for _ in range(200):
            r = pool.draw(rng)
            assert isinstance(r, RandomRegion)
            assert (r.chrom, r.start, r.end) in pool.regions

    def test_draw_is_length_weighted(self):
        pool = build_random_region_pool(
            LENGTHS, bed_regions=[("chr1", 0, 750), ("chr2", 0, 250)])   # 3:1
        rng = random.Random(1)
        first = sum(pool.draw(rng).chrom == "chr1" for _ in range(8000)) / 8000
        assert first == pytest.approx(0.75, abs=0.02)

    def test_every_region_reachable(self):
        pool = build_random_region_pool(LENGTHS)
        rng = random.Random(2)
        assert {pool.draw(rng).chrom for _ in range(500)} == {"chr1", "chr2", "chr3"}

    def test_single_base_region_drawable(self):
        pool = build_random_region_pool({"chr1": 100}, bed_regions=[("chr1", 5, 6)])
        assert pool.draw(random.Random(0)).length == 1

    def test_draw_from_empty_pool_raises(self):
        with pytest.raises(ValueError, match="empty"):
            RandomRegionPool(regions=(), cumulative=()).draw(random.Random(0))

    def test_reproducible(self):
        pool = build_random_region_pool(LENGTHS)
        a = [pool.draw(random.Random(5)) for _ in range(3)]
        b = [pool.draw(random.Random(5)) for _ in range(3)]
        assert a == b


class TestSelector:
    def test_next_never_returns_none(self):
        pool = build_random_region_pool({"chr1": 10})
        sel = RandomRegionSelector(pool, random.Random(0))
        assert all(sel.next() is not None for _ in range(5000))

    def test_default_max_attempts(self):
        sel = RandomRegionSelector(build_random_region_pool(LENGTHS), random.Random(0))
        assert sel.max_attempts == RANDOM_MAX_ATTEMPTS == 1000

    def test_custom_max_attempts(self):
        sel = RandomRegionSelector(build_random_region_pool(LENGTHS), random.Random(0), max_attempts=7)
        assert sel.max_attempts == 7
