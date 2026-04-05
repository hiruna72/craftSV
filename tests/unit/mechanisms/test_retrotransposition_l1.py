"""
Tests for the L1 retrotransposition mechanism.

All genome-dependent operations (scan_motif, extract_at_site,
load_consensus) are replaced with deterministic mocks so the full
executor pipeline runs without any file I/O.

Strand orientation model:
  - Minus-strand EN site (strand="-"): TTAAAA on plus strand.
    Sense insertion: TSD (downstream) + element + poly-A.
  - Plus-strand EN site (strand="+"): TTTTAA on plus strand.
    Antisense insertion: RC(element + poly-A) + TSD (upstream).

Key differences from Alu:
  - 85% of insertions are 5'-truncated (retained_fraction in Uniform[0.01, 0.99])
  - Full-length (15%) have truncation=False, truncated_length == full_length
  - Metadata includes: truncation, truncated_length, full_length
  - Element family is LINE/L1; poly-A distribution is wider (mean=50)
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.primitives.construction import add_int, identity, scale_int
from craftsv.mechanisms.primitives.sequence_ops import (
    ConsensusElement,
    concatenate,
    repeat_base,
    reverse_complement,
    truncate_5prime,
)
from craftsv.mechanisms.primitives.stochastic import (
    sample_float,
    sample_integer,
)
from craftsv.mechanisms.registry import OperationRegistry
from craftsv.models.genomic import MotifSite, Strand
from craftsv.models.resolved_sv import ResolvedSingleLocusSV, SVType

# ---------------------------------------------------------------------------
# Shared test fixtures
# ---------------------------------------------------------------------------

DEFINITIONS_DIR = (
    Path(__file__).parent.parent.parent.parent
    / "craftsv" / "mechanisms" / "definitions"
)

L1_YAML = str(DEFINITIONS_DIR / "retrotransposition_l1.yaml")

# Fixed values — chosen to be recognisable in assertions.
# MOCK_TSD is 20 bp; all TSD draws [7,20] and the 1-bp ref_base_at_nick fit within it.
MOCK_TSD = "AATTCTGATGCCAGTNNNTG"   # 20 bp

MOCK_EN_SITE = MotifSite(           # minus-strand site -> sense insertion
    chrom="chr1",
    position=5_023_481,
    strand=Strand.MINUS,
    motif_match="TTTTAA",
    degeneracy=0,
    score=0.88,
)
MOCK_EN_SITE_PLUS = MotifSite(      # plus-strand site -> antisense insertion
    chrom="chr1",
    position=5_023_481,
    strand=Strand.PLUS,
    motif_match="TTTTAA",
    degeneracy=0,
    score=0.79,
)

# ~500 bp mock L1 element -- long enough to show truncation meaningfully
MOCK_ELEMENT_SEQ = ("ACGT" * 125)   # 500 bp


def _make_registry(en_site: MotifSite = MOCK_EN_SITE) -> OperationRegistry:
    """Build a registry with real pure primitives + deterministic mocks."""
    registry = OperationRegistry()

    # Real pure primitives
    registry.register("add_int",             add_int)
    registry.register("concatenate",         concatenate)
    registry.register("identity",            identity)
    registry.register("repeat_base",         repeat_base)
    registry.register("reverse_complement",  reverse_complement)
    registry.register("sample_float",        sample_float)
    registry.register("sample_integer",      sample_integer)
    registry.register("scale_int",           scale_int)
    registry.register("truncate_5prime",     truncate_5prime)

    # Deterministic mocks for genome/DFAM-dependent operations
    def mock_scan_motif(**kwargs) -> MotifSite:
        return en_site

    def mock_extract_at_site(site, length, direction="downstream", nick_offset=0, **kwargs) -> str:
        return MOCK_TSD[:length]

    def mock_load_consensus(family, subfamily, database=None, **kwargs) -> ConsensusElement:
        return ConsensusElement(family=family, subfamily=subfamily,
                                sequence=MOCK_ELEMENT_SEQ)

    registry.register("scan_motif",      mock_scan_motif)
    registry.register("extract_at_site", mock_extract_at_site)
    registry.register("load_consensus",  mock_load_consensus)

    return registry


def _run(
    params:    dict | None = None,
    seed:      int         = 42,
    sv_id:     str         = "craftSV.TPRT.INS.001",
    haplotype: int         = 1,
    en_site:   MotifSite   = MOCK_EN_SITE,
) -> ResolvedSingleLocusSV:
    executor  = MechanismExecutor(_make_registry(en_site))
    mechanism = executor.load_mechanism(L1_YAML)
    result    = executor.execute(
        mechanism  = mechanism,
        params     = params or {"subfamily": "L1HS"},
        genome     = None,
        rng        = random.Random(seed),
        sv_id      = sv_id,
        haplotype  = haplotype,
    )
    assert isinstance(result, ResolvedSingleLocusSV)
    return result


def _run_plus(**kwargs) -> ResolvedSingleLocusSV:
    """Convenience wrapper for plus-strand (antisense) tests."""
    return _run(en_site=MOCK_EN_SITE_PLUS, **kwargs)


def _find_seed(predicate, n: int = 100) -> int:
    """Return the first seed in range(n) satisfying predicate(_run(seed=seed))."""
    for s in range(n):
        if predicate(_run(seed=s)):
            return s
    raise AssertionError(f"No seed in range({n}) satisfied predicate")


# ---------------------------------------------------------------------------
# Output type
# ---------------------------------------------------------------------------

class TestOutputType:
    def test_returns_single_locus_sv(self):
        assert isinstance(_run(), ResolvedSingleLocusSV)

    def test_sv_type_is_insertion(self):
        assert _run().sv_type == SVType.INSERTION

    def test_stable_id_preserved(self):
        assert _run(sv_id="craftSV.LINE.INS.007").id == "craftSV.LINE.INS.007"

    def test_haplotype_preserved(self):
        assert _run(haplotype=2).haplotype == 2


# ---------------------------------------------------------------------------
# Placement
# ---------------------------------------------------------------------------

class TestPlacement:
    def test_chrom_from_en_site(self):
        assert _run().chrom == MOCK_EN_SITE.chrom

    def test_minus_strand_position_is_motif_plus_2(self):
        # Minus-strand site: nick at TT|AAAA -> offset 2
        assert _run().position == MOCK_EN_SITE.position + 2

    def test_plus_strand_position_is_motif_plus_4(self):
        # Plus-strand site: nick at TTTT|AA -> offset 4
        assert _run_plus().position == MOCK_EN_SITE_PLUS.position + 4

    def test_position_is_not_zero(self):
        assert _run().position != 0


# ---------------------------------------------------------------------------
# Orientation
# ---------------------------------------------------------------------------

class TestOrientation:
    def test_sense_orientation_minus_strand(self):
        assert _run().metadata["orientation"] == "sense"

    def test_antisense_orientation_plus_strand(self):
        assert _run_plus().metadata["orientation"] == "antisense"

    def test_sense_en_site_strand(self):
        assert _run().metadata["en_site_strand"] == "-"

    def test_antisense_en_site_strand(self):
        assert _run_plus().metadata["en_site_strand"] == "+"

    def test_sense_sequence_starts_with_tsd(self):
        result = _run()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.startswith(tsd)

    def test_antisense_sequence_ends_with_tsd(self):
        result = _run_plus()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.endswith(tsd)

    def test_sense_sequence_ends_with_poly_a(self):
        result     = _run()
        poly_a_len = result.metadata["poly_a_length"]
        assert result.sequence.endswith("A" * poly_a_len)

    def test_antisense_sequence_starts_with_poly_t(self):
        result     = _run_plus()
        poly_a_len = result.metadata["poly_a_length"]
        assert result.sequence.startswith("T" * poly_a_len)


# ---------------------------------------------------------------------------
# TSD
# ---------------------------------------------------------------------------

class TestTSD:
    def test_tsd_length_within_spec_range(self):
        assert 7 <= _run().metadata["tsd_length"] <= 20

    def test_tsd_sequence_length_matches_tsd_length_field(self):
        result = _run()
        assert len(result.metadata["tsd_sequence"]) == result.metadata["tsd_length"]

    def test_tsd_at_5prime_in_sense(self):
        result = _run()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.startswith(tsd)

    def test_tsd_at_3prime_in_antisense(self):
        result = _run_plus()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.endswith(tsd)


# ---------------------------------------------------------------------------
# Poly-A tail
# ---------------------------------------------------------------------------

class TestPolyATail:
    def test_poly_a_length_within_spec_range(self):
        # Normal, mean=50, sd=20, clamped [10, 150]
        assert 10 <= _run().metadata["poly_a_length"] <= 150

    def test_sense_ends_with_poly_a_run(self):
        result     = _run()
        poly_a_len = result.metadata["poly_a_length"]
        poly_a_region = result.sequence[-poly_a_len:]
        assert all(b == "A" for b in poly_a_region)

    def test_antisense_starts_with_poly_t_run(self):
        result     = _run_plus()
        poly_a_len = result.metadata["poly_a_length"]
        poly_t_region = result.sequence[:poly_a_len]
        assert all(b == "T" for b in poly_t_region)


# ---------------------------------------------------------------------------
# 5'-truncation
# ---------------------------------------------------------------------------

class TestTruncation:
    def test_some_seeds_produce_truncated_insertions(self):
        """~85% truncation probability -- most seeds should give truncated."""
        truncated = [_run(seed=s).metadata["truncation"] for s in range(20)]
        assert any(truncated), "No truncated insertion found in 20 seeds"

    def test_some_seeds_produce_full_length_insertions(self):
        """~15% full-length probability -- some seeds in 100 should be full-length."""
        full_length = [not _run(seed=s).metadata["truncation"] for s in range(100)]
        assert any(full_length), "No full-length insertion found in 100 seeds"

    def test_truncated_length_le_full_length(self):
        for seed in range(20):
            result = _run(seed=seed)
            assert result.metadata["truncated_length"] <= result.metadata["full_length"], (
                f"seed={seed}: truncated_length > full_length"
            )

    def test_full_length_equals_mock_element_length(self):
        result = _run()
        assert result.metadata["full_length"] == len(MOCK_ELEMENT_SEQ)

    def test_full_length_insertion_has_truncated_length_eq_full_length(self):
        seed = _find_seed(lambda r: not r.metadata["truncation"])
        result = _run(seed=seed)
        assert result.metadata["truncated_length"] == result.metadata["full_length"]

    def test_truncated_insertion_has_truncated_length_lt_full_length(self):
        seed = _find_seed(lambda r: r.metadata["truncation"])
        result = _run(seed=seed)
        assert result.metadata["truncated_length"] < result.metadata["full_length"]

    def test_truncated_flag_consistent_with_lengths(self):
        """truncation == (truncated_length < full_length)."""
        for seed in range(30):
            result = _run(seed=seed)
            expected_flag = result.metadata["truncated_length"] < result.metadata["full_length"]
            assert result.metadata["truncation"] == expected_flag, (
                f"seed={seed}: truncation flag inconsistent with lengths"
            )

    def test_sense_sequence_length_invariant(self):
        """Sense: len(sequence) == tsd_length + truncated_length + poly_a_length."""
        for seed in range(10):
            result  = _run(seed=seed)
            tsd_len = result.metadata["tsd_length"]
            trunc   = result.metadata["truncated_length"]
            poly_a  = result.metadata["poly_a_length"]
            expected = tsd_len + trunc + poly_a
            assert len(result.sequence) == expected, (
                f"seed={seed}: expected {expected} ({tsd_len}+{trunc}+{poly_a}), "
                f"got {len(result.sequence)}"
            )

    def test_antisense_sequence_length_invariant(self):
        """Antisense: len(sequence) == truncated_length + poly_a_length + tsd_length."""
        for seed in range(10):
            result  = _run_plus(seed=seed)
            tsd_len = result.metadata["tsd_length"]
            trunc   = result.metadata["truncated_length"]
            poly_a  = result.metadata["poly_a_length"]
            expected = trunc + poly_a + tsd_len
            assert len(result.sequence) == expected, (
                f"seed={seed}: expected {expected}, got {len(result.sequence)}"
            )


# ---------------------------------------------------------------------------
# Metadata completeness
# ---------------------------------------------------------------------------

class TestMetadata:
    def test_mechanism_field(self):
        assert _run().metadata["mechanism"] == "retrotransposition"

    def test_element_family(self):
        assert _run().metadata["element_family"] == "LINE/L1"

    def test_subfamily_from_params(self):
        result = _run(params={"subfamily": "L1PA2"})
        assert result.metadata["subfamily"] == "L1PA2"

    def test_en_site_quality_from_mock(self):
        assert _run().metadata["en_site_quality"] == MOCK_EN_SITE.score

    def test_ref_base_at_nick_is_single_character(self):
        for en_site in (MOCK_EN_SITE, MOCK_EN_SITE_PLUS):
            result = _run(en_site=en_site)
            ref_base = result.metadata["ref_base_at_nick"]
            assert isinstance(ref_base, str) and len(ref_base) == 1

    def test_all_expected_keys_present(self):
        expected = {
            "mechanism", "element_family", "subfamily",
            "tsd_sequence", "tsd_length", "poly_a_length",
            "truncation", "truncated_length", "full_length",
            "en_site_quality", "en_site_strand", "orientation",
            "ref_base_at_nick",
        }
        assert expected.issubset(_run().metadata.keys())


# ---------------------------------------------------------------------------
# Reproducibility
# ---------------------------------------------------------------------------

class TestReproducibility:
    def test_same_seed_produces_identical_output(self):
        r1 = _run(seed=7)
        r2 = _run(seed=7)
        assert r1.sequence  == r2.sequence
        assert r1.metadata  == r2.metadata
        assert r1.position  == r2.position

    def test_different_seeds_produce_different_sequences(self):
        sequences = {_run(seed=s).sequence for s in range(20)}
        assert len(sequences) > 1
