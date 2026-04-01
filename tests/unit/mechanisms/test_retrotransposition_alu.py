"""
Tests for the Alu retrotransposition mechanism.

All genome-dependent operations (scan_motif, extract_at_site,
load_consensus) are replaced with deterministic mocks so the full
executor pipeline runs without any file I/O.

Key assertions (from the architecture doc / roadmap):
  - TSD sequence appears at both ends of the inserted sequence
  - Poly-A tail is present
  - Inserted sequence length is emergent: 2*TSD + element + poly_A
  - Mechanism metadata fields are all populated correctly
  - Position and chrom come from the mock EN site, not from parameters
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.primitives.construction import identity
from craftsv.mechanisms.primitives.sequence_ops import (
    ConsensusElement,
    concatenate,
    repeat_base,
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

ALU_YAML = str(DEFINITIONS_DIR / "retrotransposition_alu.yaml")

# Fixed values used across tests — chosen to be recognisable in assertions.
# MOCK_TSD has 20 chars so slicing [:length] always works for any TSD in [7,20].
MOCK_TSD = "AATTCTGATGCCAGTNNNTG"   # 20 bp
MOCK_EN_SITE = MotifSite(
    chrom="chr1",
    position=5_023_481,
    strand=Strand.MINUS,
    motif_match="TTTTAA",
    degeneracy=0,
    score=0.92,
)
MOCK_ELEMENT_SEQ = "GGCC" * 70 + "TGCA"   # 284 bp — plausible Alu length


def _make_registry() -> OperationRegistry:
    """Build a registry with real pure primitives + deterministic mocks
    for the three genome/DFAM-dependent operations."""
    registry = OperationRegistry()

    # Real pure primitives
    registry.register("concatenate",    concatenate)
    registry.register("repeat_base",    repeat_base)
    registry.register("sample_integer", sample_integer)
    registry.register("sample_float",   sample_float)
    registry.register("truncate_5prime", truncate_5prime)
    registry.register("identity",       identity)

    # Deterministic mocks
    def mock_scan_motif(**kwargs) -> MotifSite:
        return MOCK_EN_SITE

    def mock_extract_at_site(site, length, direction="downstream", **kwargs) -> str:
        # Return the first `length` bases of MOCK_TSD — simulates genomic extraction.
        # MOCK_TSD is 20 bp; TSD length is uniform [7,20] so this always succeeds.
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
) -> ResolvedSingleLocusSV:
    executor  = MechanismExecutor(_make_registry())
    mechanism = executor.load_mechanism(ALU_YAML)
    result    = executor.execute(
        mechanism  = mechanism,
        params     = params or {"subfamily": "AluYa5"},
        genome     = None,
        rng        = random.Random(seed),
        sv_id      = sv_id,
        haplotype  = haplotype,
    )
    assert isinstance(result, ResolvedSingleLocusSV)
    return result


# ---------------------------------------------------------------------------
# Output type
# ---------------------------------------------------------------------------

class TestOutputType:
    def test_returns_single_locus_sv(self):
        assert isinstance(_run(), ResolvedSingleLocusSV)

    def test_sv_type_is_insertion(self):
        assert _run().sv_type == SVType.INSERTION

    def test_stable_id_preserved(self):
        assert _run(sv_id="craftSV.TPRT.INS.007").id == "craftSV.TPRT.INS.007"

    def test_haplotype_preserved(self):
        assert _run(haplotype=2).haplotype == 2


# ---------------------------------------------------------------------------
# Placement — position and chrom come from the EN site, not from parameters
# ---------------------------------------------------------------------------

class TestPlacement:
    def test_chrom_from_en_site(self):
        assert _run().chrom == MOCK_EN_SITE.chrom

    def test_position_from_en_site(self):
        assert _run().position == MOCK_EN_SITE.position

    def test_position_is_not_zero(self):
        # Guard against silent default
        assert _run().position != 0


# ---------------------------------------------------------------------------
# TSD — must appear identically at both ends of the inserted sequence
# ---------------------------------------------------------------------------

class TestTSD:
    def test_tsd_at_5prime_end(self):
        result = _run()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.startswith(tsd), (
            f"Inserted sequence does not start with TSD {tsd!r}"
        )

    def test_tsd_at_3prime_end(self):
        result = _run()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.endswith(tsd), (
            f"Inserted sequence does not end with TSD {tsd!r}"
        )

    def test_5prime_tsd_equals_3prime_tsd(self):
        result  = _run()
        tsd_len = result.metadata["tsd_length"]
        prefix  = result.sequence[:tsd_len]
        suffix  = result.sequence[-tsd_len:]
        assert prefix == suffix, (
            f"5' TSD {prefix!r} != 3' TSD {suffix!r}"
        )

    def test_tsd_length_within_spec_range(self):
        assert 7 <= _run().metadata["tsd_length"] <= 20

    def test_tsd_sequence_matches_tsd_length(self):
        result = _run()
        assert len(result.metadata["tsd_sequence"]) == result.metadata["tsd_length"]


# ---------------------------------------------------------------------------
# Poly-A tail — must be present between the element and the 3' TSD
# ---------------------------------------------------------------------------

class TestPolyATail:
    def test_poly_a_present_in_sequence(self):
        result     = _run()
        poly_a_len = result.metadata["poly_a_length"]
        assert "A" * poly_a_len in result.sequence, (
            f"Poly-A tail of length {poly_a_len} not found in inserted sequence"
        )

    def test_poly_a_length_within_spec_range(self):
        # Normal dist, mean=25 sd=8, clamped to [10, 80]
        assert 10 <= _run().metadata["poly_a_length"] <= 80

    def test_poly_a_is_all_adenines(self):
        result     = _run()
        tsd_len    = result.metadata["tsd_length"]
        poly_a_len = result.metadata["poly_a_length"]
        # Sequence layout: [5'TSD][ELEMENT][POLY_A][3'TSD]
        # poly_a_region = sequence[-(tsd_len + poly_a_len) : -tsd_len]
        poly_a_region = result.sequence[-(tsd_len + poly_a_len):-tsd_len]
        assert len(poly_a_region) == poly_a_len, (
            f"Extracted region length {len(poly_a_region)} != poly_a_len {poly_a_len}"
        )
        assert all(b == "A" for b in poly_a_region), (
            f"Expected all A's in poly-A region, got {poly_a_region!r}"
        )


# ---------------------------------------------------------------------------
# Emergent sequence length — size is never a parameter, it is a consequence
# ---------------------------------------------------------------------------

class TestEmergentLength:
    def test_sequence_length_equals_two_tsds_plus_element_plus_poly_a(self):
        result   = _run()
        tsd_len  = result.metadata["tsd_length"]
        poly_a   = result.metadata["poly_a_length"]
        elem_len = len(MOCK_ELEMENT_SEQ)
        expected = 2 * tsd_len + elem_len + poly_a
        assert len(result.sequence) == expected, (
            f"Expected {expected} (2×{tsd_len} TSD + {elem_len} element "
            f"+ {poly_a} poly-A), got {len(result.sequence)}"
        )

    def test_element_sequence_present_in_insertion(self):
        assert MOCK_ELEMENT_SEQ in _run().sequence

    def test_sequence_is_non_empty(self):
        assert len(_run().sequence) > 0

    def test_different_seeds_produce_different_lengths(self):
        # TSD and poly-A are sampled — different seeds should give different totals
        lengths = {len(_run(seed=s).sequence) for s in range(20)}
        assert len(lengths) > 1, "All seeds produced identical lengths — sampling not working"


# ---------------------------------------------------------------------------
# Metadata completeness
# ---------------------------------------------------------------------------

class TestMetadata:
    def test_mechanism_field(self):
        assert _run().metadata["mechanism"] == "retrotransposition"

    def test_element_family(self):
        assert _run().metadata["element_family"] == "SINE/Alu"

    def test_subfamily_from_params(self):
        result = _run(params={"subfamily": "AluYb8"})
        assert result.metadata["subfamily"] == "AluYb8"

    def test_truncation_is_false(self):
        # Alu base mechanism has no truncation
        assert _run().metadata["truncation"] is False

    def test_en_site_quality_from_mock(self):
        assert _run().metadata["en_site_quality"] == MOCK_EN_SITE.score

    def test_all_expected_keys_present(self):
        expected = {
            "mechanism", "element_family", "subfamily",
            "tsd_sequence", "tsd_length", "poly_a_length",
            "truncation", "en_site_quality",
        }
        assert expected.issubset(_run().metadata.keys())


# ---------------------------------------------------------------------------
# Reproducibility
# ---------------------------------------------------------------------------

class TestReproducibility:
    def test_same_seed_produces_identical_output(self):
        r1 = _run(seed=0)
        r2 = _run(seed=0)
        assert r1.sequence == r2.sequence
        assert r1.metadata == r2.metadata
        assert r1.position == r2.position

    def test_different_seeds_can_differ(self):
        sequences = {_run(seed=s).sequence for s in range(10)}
        assert len(sequences) > 1
