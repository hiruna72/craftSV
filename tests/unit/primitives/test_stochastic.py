import random

import pytest

from craftsv.mechanisms.primitives.stochastic import (
    DistributionSpec,
    conditional,
    sample_float,
    sample_integer,
)


# ---------------------------------------------------------------------------
# DistributionSpec construction and validation
# ---------------------------------------------------------------------------

class TestDistributionSpec:

    # --- valid construction ---

    def test_uniform_valid(self):
        spec = DistributionSpec(family="uniform", min=7, max=20)
        assert spec.family == "uniform"
        assert spec.min == 7
        assert spec.max == 20

    def test_normal_valid(self):
        spec = DistributionSpec(family="normal", mean=25.0, sd=8.0, min=10.0, max=80.0)
        assert spec.mean == 25.0
        assert spec.sd == 8.0

    def test_normal_valid_without_bounds(self):
        # min/max are optional for normal
        spec = DistributionSpec(family="normal", mean=25.0, sd=8.0)
        assert spec.min is None
        assert spec.max is None

    def test_exponential_valid(self):
        spec = DistributionSpec(family="exponential", mean=900.0)
        assert spec.mean == 900.0

    def test_exponential_valid_with_max(self):
        spec = DistributionSpec(family="exponential", mean=900.0, max=6000.0)
        assert spec.max == 6000.0

    # --- uniform validation ---

    def test_uniform_missing_min_raises(self):
        with pytest.raises(ValueError, match="min and max"):
            DistributionSpec(family="uniform", max=20)

    def test_uniform_missing_max_raises(self):
        with pytest.raises(ValueError, match="min and max"):
            DistributionSpec(family="uniform", min=7)

    def test_uniform_min_greater_than_max_raises(self):
        with pytest.raises(ValueError, match="min.*>.*max"):
            DistributionSpec(family="uniform", min=20, max=7)

    def test_uniform_min_equals_max_valid(self):
        # degenerate but not invalid
        spec = DistributionSpec(family="uniform", min=10, max=10)
        assert spec.min == spec.max

    # --- normal validation ---

    def test_normal_missing_mean_raises(self):
        with pytest.raises(ValueError, match="mean and sd"):
            DistributionSpec(family="normal", sd=8.0)

    def test_normal_missing_sd_raises(self):
        with pytest.raises(ValueError, match="mean and sd"):
            DistributionSpec(family="normal", mean=25.0)

    def test_normal_negative_sd_raises(self):
        with pytest.raises(ValueError, match="sd must be >= 0"):
            DistributionSpec(family="normal", mean=25.0, sd=-1.0)

    def test_normal_bounds_inverted_raises(self):
        with pytest.raises(ValueError, match="min.*>.*max"):
            DistributionSpec(family="normal", mean=25.0, sd=8.0, min=80.0, max=10.0)

    # --- exponential validation ---

    def test_exponential_missing_mean_raises(self):
        with pytest.raises(ValueError, match="requires mean"):
            DistributionSpec(family="exponential")

    def test_exponential_zero_mean_raises(self):
        with pytest.raises(ValueError, match="mean must be > 0"):
            DistributionSpec(family="exponential", mean=0.0)

    def test_exponential_negative_mean_raises(self):
        with pytest.raises(ValueError, match="mean must be > 0"):
            DistributionSpec(family="exponential", mean=-100.0)

    # --- from_dict ---

    def test_from_dict_uniform(self):
        d = {"family": "uniform", "min": 7, "max": 20}
        spec = DistributionSpec.from_dict(d)
        assert spec.family == "uniform"
        assert spec.min == 7
        assert spec.max == 20

    def test_from_dict_normal_with_bounds(self):
        d = {"family": "normal", "mean": 25.0, "sd": 8.0, "min": 10.0, "max": 80.0}
        spec = DistributionSpec.from_dict(d)
        assert spec.mean == 25.0
        assert spec.sd == 8.0
        assert spec.min == 10.0

    def test_from_dict_exponential(self):
        d = {"family": "exponential", "mean": 900.0}
        spec = DistributionSpec.from_dict(d)
        assert spec.mean == 900.0
        assert spec.min is None

    def test_from_dict_ignores_absent_optional_fields(self):
        d = {"family": "normal", "mean": 25.0, "sd": 8.0}
        spec = DistributionSpec.from_dict(d)
        assert spec.min is None
        assert spec.max is None


# ---------------------------------------------------------------------------
# sample_integer
# ---------------------------------------------------------------------------

class TestSampleInteger:

    def test_uniform_within_bounds(self):
        rng = random.Random(0)
        spec = DistributionSpec(family="uniform", min=7, max=20)
        results = [sample_integer(spec, rng) for _ in range(200)]
        assert all(7 <= r <= 20 for r in results)

    def test_uniform_returns_int(self):
        rng = random.Random(42)
        spec = DistributionSpec(family="uniform", min=7, max=20)
        assert isinstance(sample_integer(spec, rng), int)

    def test_uniform_covers_full_range(self):
        # Over enough draws all values in [7, 20] should appear
        rng = random.Random(0)
        spec = DistributionSpec(family="uniform", min=7, max=20)
        results = set(sample_integer(spec, rng) for _ in range(500))
        assert results == set(range(7, 21))

    def test_uniform_degenerate_always_returns_min(self):
        rng = random.Random(0)
        spec = DistributionSpec(family="uniform", min=10, max=10)
        assert all(sample_integer(spec, rng) == 10 for _ in range(20))

    def test_normal_returns_int(self):
        rng = random.Random(1)
        spec = DistributionSpec(family="normal", mean=25.0, sd=8.0, min=10.0, max=80.0)
        assert isinstance(sample_integer(spec, rng), int)

    def test_normal_clamped_to_bounds(self):
        rng = random.Random(1)
        spec = DistributionSpec(family="normal", mean=25.0, sd=8.0, min=10.0, max=80.0)
        results = [sample_integer(spec, rng) for _ in range(500)]
        assert all(10 <= r <= 80 for r in results)

    def test_normal_centres_near_mean(self):
        rng = random.Random(7)
        spec = DistributionSpec(family="normal", mean=25.0, sd=8.0, min=10.0, max=80.0)
        results = [sample_integer(spec, rng) for _ in range(1000)]
        mean = sum(results) / len(results)
        assert 20 < mean < 30

    def test_exponential_returns_positive_int(self):
        rng = random.Random(0)
        spec = DistributionSpec(family="exponential", mean=900.0)
        results = [sample_integer(spec, rng) for _ in range(200)]
        assert all(r >= 0 for r in results)
        assert all(isinstance(r, int) for r in results)

    def test_exponential_clamped_to_max(self):
        rng = random.Random(0)
        spec = DistributionSpec(family="exponential", mean=900.0, max=6000.0)
        results = [sample_integer(spec, rng) for _ in range(200)]
        assert all(r <= 6000 for r in results)

    def test_reproducible_with_same_seed(self):
        spec = DistributionSpec(family="uniform", min=1, max=100)
        r1 = [sample_integer(spec, random.Random(99)) for _ in range(20)]
        r2 = [sample_integer(spec, random.Random(99)) for _ in range(20)]
        assert r1 == r2


# ---------------------------------------------------------------------------
# sample_float
# ---------------------------------------------------------------------------

class TestSampleFloat:

    def test_uniform_within_bounds(self):
        rng = random.Random(0)
        spec = DistributionSpec(family="uniform", min=0.0, max=1.0)
        results = [sample_float(spec, rng) for _ in range(200)]
        assert all(0.0 <= r <= 1.0 for r in results)

    def test_uniform_returns_float(self):
        rng = random.Random(0)
        spec = DistributionSpec(family="uniform", min=0.0, max=1.0)
        assert isinstance(sample_float(spec, rng), float)

    def test_normal_clamped_to_bounds(self):
        rng = random.Random(1)
        spec = DistributionSpec(family="normal", mean=25.0, sd=8.0, min=10.0, max=80.0)
        results = [sample_float(spec, rng) for _ in range(500)]
        assert all(10.0 <= r <= 80.0 for r in results)

    def test_normal_without_bounds_can_exceed_integers(self):
        # Without clamping, normal can produce values outside any fixed range
        rng = random.Random(0)
        spec = DistributionSpec(family="normal", mean=0.0, sd=100.0)
        results = [sample_float(spec, rng) for _ in range(500)]
        assert any(r > 50 or r < -50 for r in results)

    def test_exponential_always_positive(self):
        rng = random.Random(0)
        spec = DistributionSpec(family="exponential", mean=900.0)
        results = [sample_float(spec, rng) for _ in range(200)]
        assert all(r > 0.0 for r in results)

    def test_exponential_clamped_to_max(self):
        rng = random.Random(0)
        spec = DistributionSpec(family="exponential", mean=900.0, max=6000.0)
        results = [sample_float(spec, rng) for _ in range(200)]
        assert all(r <= 6000.0 for r in results)

    def test_reproducible_with_same_seed(self):
        spec = DistributionSpec(family="normal", mean=25.0, sd=8.0)
        r1 = [sample_float(spec, random.Random(3)) for _ in range(10)]
        r2 = [sample_float(spec, random.Random(3)) for _ in range(10)]
        assert r1 == r2


# ---------------------------------------------------------------------------
# conditional
# ---------------------------------------------------------------------------

class TestConditional:

    def test_probability_zero_always_false(self):
        rng = random.Random(0)
        assert all(conditional(0.0, rng) is False for _ in range(50))

    def test_probability_one_always_true(self):
        rng = random.Random(0)
        assert all(conditional(1.0, rng) is True for _ in range(50))

    def test_returns_bool(self):
        rng = random.Random(0)
        result = conditional(0.5, rng)
        assert isinstance(result, bool)

    def test_probability_half_roughly_balanced(self):
        rng = random.Random(42)
        results = [conditional(0.5, rng) for _ in range(1000)]
        true_fraction = sum(results) / len(results)
        assert 0.44 < true_fraction < 0.56

    def test_probability_five_percent_rare(self):
        # full_length_fraction for L1 is 0.05
        rng = random.Random(0)
        results = [conditional(0.05, rng) for _ in range(1000)]
        true_fraction = sum(results) / len(results)
        assert 0.02 < true_fraction < 0.09

    def test_invalid_probability_below_zero_raises(self):
        with pytest.raises(ValueError, match="\\[0, 1\\]"):
            conditional(-0.1, random.Random(0))

    def test_invalid_probability_above_one_raises(self):
        with pytest.raises(ValueError, match="\\[0, 1\\]"):
            conditional(1.1, random.Random(0))

    def test_reproducible_with_same_seed(self):
        results_a = [conditional(0.3, random.Random(5)) for _ in range(20)]
        results_b = [conditional(0.3, random.Random(5)) for _ in range(20)]
        assert results_a == results_b
