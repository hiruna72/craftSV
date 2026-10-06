"""Tests for the primitives added for random_insertion / random_deletion:
random_sequence, gc_fraction, region_usable_span, sample_position_in_region,
and the loguniform DistributionSpec family (incl. DistributionSpec.from_user).
"""

import math
import random

import pytest

from craftsv.mechanisms.primitives.construction import (
    region_usable_span,
    sample_position_in_region,
)
from craftsv.mechanisms.primitives.sequence_ops import gc_fraction, random_sequence
from craftsv.mechanisms.primitives.stochastic import (
    DistributionSpec,
    sample_float,
    sample_integer,
)


class TestRandomSequence:
    def test_exact_length(self):
        for n in (1, 7, 50, 10_000):
            assert len(random_sequence(n, 0.41, random.Random(0))) == n

    def test_zero_length_is_empty(self):
        assert random_sequence(0, 0.5, random.Random(0)) == ""

    def test_only_acgt(self):
        assert set(random_sequence(5000, 0.41, random.Random(1))) <= set("ACGT")

    @pytest.mark.parametrize("gc", [0.2, 0.41, 0.6, 0.8])
    def test_gc_close_to_requested(self, gc):
        seq = random_sequence(50_000, gc, random.Random(2))
        assert gc_fraction(seq) == pytest.approx(gc, abs=0.01)

    def test_gc_zero_has_no_gc(self):
        assert gc_fraction(random_sequence(1000, 0.0, random.Random(3))) == 0.0

    def test_gc_one_is_all_gc(self):
        assert gc_fraction(random_sequence(1000, 1.0, random.Random(3))) == 1.0

    def test_reproducible_for_same_seed(self):
        a = random_sequence(500, 0.41, random.Random(7))
        b = random_sequence(500, 0.41, random.Random(7))
        assert a == b

    def test_differs_across_seeds(self):
        assert random_sequence(500, 0.41, random.Random(7)) != \
               random_sequence(500, 0.41, random.Random(8))

    @pytest.mark.parametrize("gc", [-0.1, 1.1])
    def test_invalid_gc_raises(self, gc):
        with pytest.raises(ValueError, match="gc"):
            random_sequence(10, gc, random.Random(0))

    def test_negative_length_raises(self):
        with pytest.raises(ValueError, match="length"):
            random_sequence(-1, 0.4, random.Random(0))


class TestGcFraction:
    def test_basic(self):
        assert gc_fraction("ATGC") == 0.5

    def test_case_insensitive(self):
        assert gc_fraction("atgc") == 0.5

    def test_empty_is_zero(self):
        assert gc_fraction("") == 0.0


class TestRegionUsableSpan:
    def test_interior_region(self):
        assert region_usable_span(100, 600) == 500

    def test_region_at_chromosome_start_loses_one_base(self):
        assert region_usable_span(0, 600) == 599


class TestSamplePositionInRegion:
    def test_insertion_position_inside_region(self):
        rng = random.Random(0)
        for _ in range(500):
            p = sample_position_in_region(100, 200, 0, rng)
            assert 100 <= p <= 199

    def test_deletion_span_fits_inside_region(self):
        rng = random.Random(0)
        for _ in range(500):
            p = sample_position_in_region(100, 200, 30, rng)
            assert 100 <= p and p + 30 <= 200

    def test_span_equal_to_region_has_single_position(self):
        assert sample_position_in_region(100, 130, 30, random.Random(0)) == 100

    def test_position_never_zero(self):
        rng = random.Random(0)
        assert all(sample_position_in_region(0, 10, 3, rng) >= 1 for _ in range(300))

    def test_covers_both_ends(self):
        rng = random.Random(0)
        seen = {sample_position_in_region(10, 15, 1, rng) for _ in range(500)}
        assert seen == {10, 11, 12, 13, 14}

    def test_span_too_large_raises(self):
        with pytest.raises(ValueError, match="no valid start"):
            sample_position_in_region(100, 130, 31, random.Random(0))

    def test_reproducible(self):
        a = sample_position_in_region(0, 10_000, 50, random.Random(5))
        b = sample_position_in_region(0, 10_000, 50, random.Random(5))
        assert a == b


class TestLogUniform:
    def spec(self, lo=50, hi=10_000):
        return DistributionSpec(family="loguniform", min=lo, max=hi)

    def test_integer_draws_within_bounds(self):
        rng = random.Random(0)
        spec = self.spec()
        assert all(50 <= sample_integer(spec, rng) <= 10_000 for _ in range(2000))

    def test_float_draws_within_bounds(self):
        rng = random.Random(0)
        spec = self.spec()
        assert all(50 <= sample_float(spec, rng) <= 10_000 for _ in range(2000))

    def test_uniform_in_log_space(self):
        # Half the mass lies below the geometric midpoint sqrt(min*max) = 707.
        rng = random.Random(1)
        spec = self.spec()
        draws = [sample_integer(spec, rng) for _ in range(20_000)]
        below = sum(d < math.sqrt(50 * 10_000) for d in draws) / len(draws)
        assert below == pytest.approx(0.5, abs=0.02)

    def test_reproducible(self):
        a = sample_integer(self.spec(), random.Random(9))
        b = sample_integer(self.spec(), random.Random(9))
        assert a == b

    def test_requires_min_and_max(self):
        with pytest.raises(ValueError, match="min and max"):
            DistributionSpec(family="loguniform", min=1)

    def test_min_must_be_positive(self):
        with pytest.raises(ValueError, match="> 0"):
            DistributionSpec(family="loguniform", min=0, max=10)

    def test_min_greater_than_max_raises(self):
        with pytest.raises(ValueError, match="min .* > max"):
            DistributionSpec(family="loguniform", min=10, max=5)

    def test_degenerate_min_equals_max(self):
        assert sample_integer(self.spec(100, 100), random.Random(0)) == 100


class TestFromUser:
    DEFAULT = {"family": "loguniform", "min": 50, "max": 10_000}

    def test_shorthand_keeps_yaml_family(self):
        spec = DistributionSpec.from_user([100, 2000], self.DEFAULT)
        assert (spec.family, spec.min, spec.max) == ("loguniform", 100.0, 2000.0)

    def test_shorthand_tuple(self):
        assert DistributionSpec.from_user((10, 20), self.DEFAULT).max == 20.0

    def test_full_mapping(self):
        spec = DistributionSpec.from_user(
            {"family": "normal", "mean": 500, "sd": 50, "min": 50}, self.DEFAULT
        )
        assert (spec.family, spec.mean, spec.sd, spec.min) == ("normal", 500.0, 50.0, 50.0)

    def test_passes_through_existing_spec(self):
        s = DistributionSpec(family="uniform", min=1, max=2)
        assert DistributionSpec.from_user(s, self.DEFAULT) is s

    def test_shorthand_rejected_for_normal_default(self):
        with pytest.raises(ValueError, match="only valid for uniform/loguniform"):
            DistributionSpec.from_user([1, 2], {"family": "normal"})

    def test_shorthand_wrong_length(self):
        with pytest.raises(ValueError, match=r"\[min, max\]"):
            DistributionSpec.from_user([1, 2, 3], self.DEFAULT)

    def test_non_numeric_bound(self):
        with pytest.raises(ValueError, match="must be a number"):
            DistributionSpec.from_user(["a", 5], self.DEFAULT)

    def test_bool_bound_rejected(self):
        with pytest.raises(ValueError, match="must be a number"):
            DistributionSpec.from_user([True, 5], self.DEFAULT)

    def test_mapping_without_family(self):
        with pytest.raises(ValueError, match="requires 'family'"):
            DistributionSpec.from_user({"min": 1, "max": 2}, self.DEFAULT)

    def test_mapping_unknown_family(self):
        with pytest.raises(ValueError, match="unknown distribution family"):
            DistributionSpec.from_user({"family": "zipf"}, self.DEFAULT)

    def test_mapping_unknown_key(self):
        with pytest.raises(ValueError, match="unknown distribution key"):
            DistributionSpec.from_user({"family": "uniform", "lo": 1}, self.DEFAULT)

    def test_inverted_bounds(self):
        with pytest.raises(ValueError, match="min .* > max"):
            DistributionSpec.from_user([200, 100], self.DEFAULT)

    def test_scalar_rejected(self):
        with pytest.raises(ValueError, match="expected"):
            DistributionSpec.from_user(500, self.DEFAULT)
