"""Tests for the random_insertion and random_deletion control mechanisms.

Both run through the real executor and real default registry; the
coordinator's role is played by passing a RandomRegion as ``candidate=``.
No genome object is needed — neither mechanism reads the reference.

Mechanism flow (insertion):
  select_random_region → RandomRegion (candidate)
  usable_span          → region_end - max(region_start, 1)   (unused here)
  length               → sample_integer(size)
  inserted_sequence    → random_sequence(length, gc)
  position             → sample_position_in_region(region, span=0)
  output: insertion, ref_span 0

Mechanism flow (deletion, inherits insertion):
  length               → size, max lowered to usable_span     (overridden)
  position             → sample_position_in_region(region, span=length)
  output: deletion, ref_span = length, empty sequence
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.registry import OperationRegistry
from craftsv.mechanisms.primitives.stochastic import DistributionSpec
from craftsv.models.genomic import RandomRegion
from craftsv.models.resolved_sv import ResolvedSingleLocusSV, SVType

DEFINITIONS_DIR = (
    Path(__file__).parent.parent.parent.parent
    / "craftsv" / "mechanisms" / "definitions"
)
INSERTION_YAML = str(DEFINITIONS_DIR / "random_insertion.yaml")
DELETION_YAML  = str(DEFINITIONS_DIR / "random_deletion.yaml")

CHROM_REGION = RandomRegion(chrom="chr1", start=0, end=5_000_000)
INTERIOR     = RandomRegion(chrom="chr2", start=1_000, end=2_000_000)


def _run(yaml_path, *, region=CHROM_REGION, seed=42, params=None,
         sv_id="craftSV.RND.X.001") -> ResolvedSingleLocusSV:
    executor  = MechanismExecutor(OperationRegistry.build_default())
    mechanism = executor.load_mechanism(yaml_path)
    result = executor.execute(
        mechanism=mechanism,
        params=params or {},
        genome=None,
        rng=random.Random(seed),
        sv_id=sv_id,
        haplotype=1,
        candidate=region,
    )
    assert isinstance(result, ResolvedSingleLocusSV)
    return result


def _ins(**kw):
    return _run(INSERTION_YAML, **kw)


def _dele(**kw):
    return _run(DELETION_YAML, **kw)


# ---------------------------------------------------------------------------
# Insertion
# ---------------------------------------------------------------------------

class TestInsertionOutput:
    def test_type_and_ref_span(self):
        sv = _ins()
        assert sv.sv_type == SVType.INSERTION
        assert sv.ref_span == 0

    def test_chrom_from_region(self):
        assert _ins(region=INTERIOR).chrom == "chr2"

    def test_position_inside_region(self):
        for seed in range(100):
            sv = _ins(region=INTERIOR, seed=seed)
            assert INTERIOR.start <= sv.position < INTERIOR.end

    def test_sequence_is_nonempty_dna(self):
        sv = _ins()
        assert sv.sequence and set(sv.sequence) <= set("ACGT")

    def test_svlen_equals_sequence_length(self):
        sv = _ins()
        assert sv.svlen == len(sv.sequence)

    def test_reproducible(self):
        a, b = _ins(seed=7), _ins(seed=7)
        assert (a.position, a.sequence) == (b.position, b.sequence)

    def test_differs_across_seeds(self):
        assert _ins(seed=1).sequence != _ins(seed=2).sequence


class TestInsertionSize:
    def test_default_size_within_50_to_10000(self):
        lengths = [len(_ins(seed=s).sequence) for s in range(300)]
        assert min(lengths) >= 50 and max(lengths) <= 10_000

    def test_default_size_is_log_spread(self):
        # Log-uniform: roughly half of draws fall below sqrt(50*10000) ≈ 707.
        lengths = [len(_ins(seed=s).sequence) for s in range(600)]
        below = sum(l < 707 for l in lengths) / len(lengths)
        assert 0.4 < below < 0.6

    def test_size_shorthand_override(self):
        for seed in range(100):
            n = len(_ins(seed=seed, params={"size": [100, 200]}).sequence)
            assert 100 <= n <= 200

    def test_size_mapping_override(self):
        spec = {"family": "uniform", "min": 300, "max": 300}
        assert len(_ins(params={"size": spec}).sequence) == 300

    def test_invalid_size_override_names_parameter(self):
        with pytest.raises(ValueError, match="Parameter 'size'"):
            _ins(params={"size": [200, 100]})

    @pytest.mark.parametrize("size", [
        {"family": "uniform", "min": 0, "max": 3},
        {"family": "normal", "mean": 10, "sd": 50},
        {"family": "exponential", "mean": 5},
    ])
    def test_size_that_can_reach_zero_is_rejected(self, size):
        with pytest.raises(ValueError, match="'min' must be set and >= 1"):
            _ins(params={"size": size})
        with pytest.raises(ValueError, match="'min' must be set and >= 1"):
            _dele(params={"size": size})

    def test_bounded_normal_never_below_min(self):
        size = {"family": "normal", "mean": 10, "sd": 50, "min": 1}
        for seed in range(200):
            assert len(_ins(seed=seed, params={"size": size}).sequence) >= 1
            assert _dele(seed=seed, params={"size": size}).ref_span >= 1


class TestInsertionGc:
    def test_default_gc_requested_metadata(self):
        assert _ins().metadata["gc_requested"] == 0.41

    def test_gc_observed_matches_sequence(self):
        sv = _ins(params={"size": [5000, 5000]})
        gc = sum(b in "GC" for b in sv.sequence) / len(sv.sequence)
        assert sv.metadata["gc_observed"] == pytest.approx(gc)

    @pytest.mark.parametrize("gc", [0.3, 0.55])
    def test_gc_parameter_respected(self, gc):
        sv = _ins(params={"gc": gc, "size": [8000, 8000]})
        assert sv.metadata["gc_requested"] == gc
        assert sv.metadata["gc_observed"] == pytest.approx(gc, abs=0.03)


class TestInsertionMetadata:
    def test_fields(self):
        sv = _ins(region=INTERIOR)
        m = sv.metadata
        assert m["mechanism"] == "random_insertion"
        assert m["length"] == len(sv.sequence)
        assert (m["region_start"], m["region_end"]) == (INTERIOR.start, INTERIOR.end)


# ---------------------------------------------------------------------------
# Deletion
# ---------------------------------------------------------------------------

class TestDeletionOutput:
    def test_type_and_empty_sequence(self):
        sv = _dele()
        assert sv.sv_type == SVType.DELETION
        assert sv.sequence == ""

    def test_svlen_is_ref_span(self):
        sv = _dele()
        assert sv.svlen == sv.ref_span == sv.metadata["length"]

    def test_default_size_within_50_to_10000(self):
        spans = [_dele(seed=s).ref_span for s in range(300)]
        assert min(spans) >= 50 and max(spans) <= 10_000

    def test_span_inside_region(self):
        for seed in range(200):
            sv = _dele(region=INTERIOR, seed=seed)
            assert INTERIOR.start <= sv.position
            assert sv.position + sv.ref_span <= INTERIOR.end

    def test_position_at_least_one(self):
        for seed in range(200):
            assert _dele(region=RandomRegion("chr1", 0, 500), seed=seed).position >= 1

    def test_reproducible(self):
        a, b = _dele(seed=3), _dele(seed=3)
        assert (a.position, a.ref_span) == (b.position, b.ref_span)

    def test_size_override(self):
        for seed in range(100):
            sv = _dele(seed=seed, params={"size": [100, 200]})
            assert 100 <= sv.ref_span <= 200

    def test_metadata_fields(self):
        m = _dele(region=INTERIOR).metadata
        assert m["mechanism"] == "random_deletion"
        assert (m["region_start"], m["region_end"]) == (INTERIOR.start, INTERIOR.end)

    def test_no_sequence_fields_in_metadata(self):
        assert "gc_observed" not in _dele().metadata


class TestDeletionFitsSmallRegions:
    """The size maximum is lowered to the region's usable span."""

    def test_size_bounded_by_region(self):
        region = RandomRegion("chr1", 10_000, 10_300)    # usable span 300
        for seed in range(300):
            sv = _dele(region=region, seed=seed)
            assert 50 <= sv.ref_span <= 300
            assert region.start <= sv.position
            assert sv.position + sv.ref_span <= region.end

    def test_region_exactly_minimum_size(self):
        region = RandomRegion("chr1", 10_000, 10_050)    # usable span 50 == size.min
        sv = _dele(region=region)
        assert (sv.position, sv.ref_span) == (10_000, 50)

    def test_region_at_chromosome_start_uses_usable_span(self):
        region = RandomRegion("chr1", 0, 100)            # usable span 99
        for seed in range(200):
            sv = _dele(region=region, seed=seed)
            assert sv.position >= 1
            assert sv.position + sv.ref_span <= 100

    def test_truncation_skews_sizes_small(self):
        small = RandomRegion("chr1", 10_000, 10_300)
        big   = RandomRegion("chr1", 10_000, 5_000_000)
        mean = lambda r: sum(_dele(region=r, seed=s).ref_span for s in range(200)) / 200
        assert mean(small) < mean(big)


# ---------------------------------------------------------------------------
# Inheritance and parameter override
# ---------------------------------------------------------------------------

class TestInheritance:
    def test_deletion_inherits_size_and_gc_parameters(self):
        executor = MechanismExecutor(OperationRegistry.build_default())
        params = executor.load_mechanism(DELETION_YAML)["parameters"]
        assert {"size", "gc"} <= set(params)

    def test_size_is_marked_overridable(self):
        executor = MechanismExecutor(OperationRegistry.build_default())
        assert executor.load_mechanism(INSERTION_YAML)["parameters"]["size"]["user_overridable"]

    def test_deletion_step_order_has_usable_span_before_length(self):
        executor = MechanismExecutor(OperationRegistry.build_default())
        names = [s["name"] for s in executor.load_mechanism(DELETION_YAML)["steps"]]
        assert names.index("usable_span") < names.index("length") < names.index("position")


class TestUserOverridableFlag:
    SPECS = {
        "fixed":    {"type": "distribution", "family": "uniform", "min": 1, "max": 2},
        "flexible": {"type": "distribution", "family": "uniform", "min": 1, "max": 2,
                     "user_overridable": True},
    }

    def _coerce(self, user):
        executor = MechanismExecutor(OperationRegistry.build_default())
        return executor._coerce_parameters(self.SPECS, user)

    def test_non_overridable_ignores_user_value(self):
        out = self._coerce({"fixed": [10, 20]})
        # user value is not applied; the spec comes from the YAML. (The
        # pass-through of undeclared user params only applies to unknown names.)
        assert isinstance(out["fixed"], DistributionSpec)
        assert (out["fixed"].min, out["fixed"].max) == (1, 2)

    def test_overridable_applies_user_value(self):
        out = self._coerce({"flexible": [10, 20]})
        assert (out["flexible"].min, out["flexible"].max) == (10.0, 20.0)

    def test_overridable_defaults_when_not_supplied(self):
        out = self._coerce({})
        assert (out["flexible"].min, out["flexible"].max) == (1, 2)


class TestSampleFromMaxClamp:
    """``max`` in a sample_from node only lowers the distribution's maximum."""

    def _sample(self, spec, max_):
        executor = MechanismExecutor(OperationRegistry.build_default())
        node = {"sample_from": spec, "max": max_}
        return [executor._resolve_node(node, {}, random.Random(s)) for s in range(300)]

    def test_lower_max_applies(self):
        spec = DistributionSpec(family="loguniform", min=50, max=10_000)
        assert max(self._sample(spec, 300)) <= 300

    def test_higher_max_does_not_raise_bound(self):
        spec = DistributionSpec(family="loguniform", min=50, max=10_000)
        assert max(self._sample(spec, 5_000_000)) <= 10_000

    def test_max_applies_when_spec_has_no_max(self):
        spec = DistributionSpec(family="normal", mean=500, sd=400)
        assert max(self._sample(spec, 600)) <= 600
