"""
Tests for the Alu retrotransposition mechanism.

All genome-dependent operations (scan_motif, extract_at_site,
load_consensus) are replaced with deterministic mocks so the full
executor pipeline runs without any file I/O.

Strand orientation model:
  - Minus-strand EN site (strand="-"): TTAAAA on plus strand.
    Sense insertion: TSD (downstream) + element + poly-A.
  - Plus-strand EN site (strand="+"): TTTTAA on plus strand.
    Antisense insertion: RC(element + poly-A) + TSD (upstream).

Key assertions:
  - Correct single-TSD structure per strand orientation
  - Poly-A tail is present (sense: trailing A's; antisense: leading T's)
  - Inserted sequence length is emergent: TSD + element + poly_A
  - Mechanism metadata fields are all populated correctly
  - Position and chrom come from the mock EN site, not from parameters
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.primitives.construction import add_int, identity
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

ALU_YAML = str(DEFINITIONS_DIR / "retrotransposition_alu.yaml")

# Fixed values used across tests — chosen to be recognisable in assertions.
# MOCK_TSD has 20 chars so slicing [:length] always works for any TSD in [7,20].
MOCK_TSD = "AATTCTGATGCCAGTNNNTG"   # 20 bp
MOCK_EN_SITE = MotifSite(           # minus-strand site → sense insertion
    chrom="chr1",
    position=5_023_481,
    strand=Strand.MINUS,
    motif_match="TTTTAA",
    degeneracy=0,
    score=0.92,
)
MOCK_EN_SITE_PLUS = MotifSite(      # plus-strand site → antisense insertion
    chrom="chr1",
    position=5_023_481,
    strand=Strand.PLUS,
    motif_match="TTTTAA",
    degeneracy=0,
    score=0.85,
)
MOCK_ELEMENT_SEQ = "GGCC" * 70 + "TGCA"   # 284 bp — plausible Alu length


def _make_registry(en_site: MotifSite = MOCK_EN_SITE) -> OperationRegistry:
    """Build a registry with real pure primitives + deterministic mocks
    for the three genome/DFAM-dependent operations."""
    registry = OperationRegistry()

    # Real pure primitives
    registry.register("add_int",           add_int)
    registry.register("concatenate",       concatenate)
    registry.register("repeat_base",       repeat_base)
    registry.register("reverse_complement", reverse_complement)
    registry.register("sample_integer",    sample_integer)
    registry.register("sample_float",      sample_float)
    registry.register("truncate_5prime",   truncate_5prime)
    registry.register("identity",          identity)

    # Deterministic mocks
    def mock_scan_motif(**kwargs) -> MotifSite:
        return en_site

    def mock_extract_at_site(site, length, direction="downstream", nick_offset=0, **kwargs) -> str:
        # Return MOCK_TSD[:length] regardless of nick_offset/direction.
        # The real implementation shifts the anchor into the motif, but the mock
        # is only concerned with structural correctness (right length, consistent
        # value), not exact genomic coordinates.
        # MOCK_TSD is 20 bp; TSD length is uniform [7,20] and ref_base_at_nick
        # uses length=1 — both fit within 20 bp.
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


def _run_plus(**kwargs) -> ResolvedSingleLocusSV:
    """Convenience wrapper for plus-strand (antisense) tests."""
    return _run(en_site=MOCK_EN_SITE_PLUS, **kwargs)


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

    def test_position_is_nick_position(self):
        # Minus-strand site: nick is at motif_start + 2 (TT|AAAA)
        result = _run()
        assert result.position == MOCK_EN_SITE.position + 2

    def test_plus_strand_position_is_nick_position(self):
        # Plus-strand site: nick is at motif_start + 4 (TTTT|AA)
        result = _run_plus()
        assert result.position == MOCK_EN_SITE_PLUS.position + 4

    def test_position_is_not_zero(self):
        # Guard against silent default
        assert _run().position != 0


# ---------------------------------------------------------------------------
# Orientation — strand-conditional insertion structure
# ---------------------------------------------------------------------------

class TestOrientation:
    # Sense (minus-strand site): TSD + element + poly-A
    def test_sense_orientation_recorded(self):
        result = _run()   # MOCK_EN_SITE is strand=MINUS
        assert result.metadata["orientation"] == "sense"

    def test_sense_en_site_strand_recorded(self):
        result = _run()
        assert result.metadata["en_site_strand"] == "-"

    def test_sense_sequence_starts_with_tsd(self):
        result = _run()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.startswith(tsd), (
            f"Sense insertion should start with TSD {tsd!r}"
        )

    def test_sense_sequence_ends_with_poly_a(self):
        result     = _run()
        poly_a_len = result.metadata["poly_a_length"]
        assert result.sequence.endswith("A" * poly_a_len), (
            f"Sense insertion should end with {poly_a_len} A's"
        )

    # Antisense (plus-strand site): RC(element + poly-A) + TSD
    def test_antisense_orientation_recorded(self):
        result = _run_plus()
        assert result.metadata["orientation"] == "antisense"

    def test_antisense_en_site_strand_recorded(self):
        result = _run_plus()
        assert result.metadata["en_site_strand"] == "+"

    def test_antisense_sequence_ends_with_tsd(self):
        result = _run_plus()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.endswith(tsd), (
            f"Antisense insertion should end with TSD {tsd!r}"
        )

    def test_antisense_sequence_starts_with_poly_t(self):
        result     = _run_plus()
        poly_a_len = result.metadata["poly_a_length"]
        # RC of poly-A is poly-T; the sequence opens with poly-T
        assert result.sequence.startswith("T" * poly_a_len), (
            f"Antisense insertion should start with {poly_a_len} T's "
            f"(RC of poly-A tail)"
        )

    def test_antisense_contains_rc_element(self):
        rc_elem = reverse_complement(MOCK_ELEMENT_SEQ)
        assert rc_elem in _run_plus().sequence


# ---------------------------------------------------------------------------
# TSD — present exactly once; position depends on orientation
# ---------------------------------------------------------------------------

class TestTSD:
    def test_tsd_at_5prime_sense(self):
        """Sense (minus-strand): TSD is the 5' prefix."""
        result = _run()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.startswith(tsd)

    def test_tsd_at_3prime_antisense(self):
        """Antisense (plus-strand): TSD is the 3' suffix."""
        result = _run_plus()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.endswith(tsd)

    def test_tsd_length_within_spec_range(self):
        assert 7 <= _run().metadata["tsd_length"] <= 20

    def test_tsd_sequence_matches_tsd_length(self):
        result = _run()
        assert len(result.metadata["tsd_sequence"]) == result.metadata["tsd_length"]

    def test_tsd_appears_once_in_sense(self):
        """Sense: only one TSD copy in the novel sequence (reference has the other)."""
        result = _run()
        tsd = result.metadata["tsd_sequence"]
        assert result.sequence.count(tsd) >= 1   # at least the 5' copy
        # Sequence = TSD + element + polyA — TSD should NOT appear at 3' end
        tsd_len = result.metadata["tsd_length"]
        assert result.sequence[-tsd_len:] != tsd, (
            "Sense insertion should not have a 3' TSD (reference carries it)"
        )


# ---------------------------------------------------------------------------
# Poly-A tail — trailing A's in sense, leading T's in antisense
# ---------------------------------------------------------------------------

class TestPolyATail:
    def test_poly_a_length_within_spec_range(self):
        # Normal dist, mean=25 sd=8, clamped to [10, 60]
        assert 10 <= _run().metadata["poly_a_length"] <= 60

    def test_poly_a_present_in_sense_sequence(self):
        result     = _run()
        poly_a_len = result.metadata["poly_a_length"]
        assert "A" * poly_a_len in result.sequence

    def test_poly_a_region_in_sense_is_all_adenines(self):
        result     = _run()
        poly_a_len = result.metadata["poly_a_length"]
        # Sense layout: [TSD][ELEMENT][POLY_A]
        poly_a_region = result.sequence[-poly_a_len:]
        assert len(poly_a_region) == poly_a_len
        assert all(b == "A" for b in poly_a_region), (
            f"Expected all A's at end of sense insertion, got {poly_a_region!r}"
        )

    def test_poly_t_region_in_antisense_is_all_thymines(self):
        result     = _run_plus()
        poly_a_len = result.metadata["poly_a_length"]
        # Antisense layout: [POLY_T][RC_ELEMENT][TSD]
        poly_t_region = result.sequence[:poly_a_len]
        assert len(poly_t_region) == poly_a_len
        assert all(b == "T" for b in poly_t_region), (
            f"Expected all T's at start of antisense insertion, got {poly_t_region!r}"
        )


# ---------------------------------------------------------------------------
# Emergent sequence length — size is never a parameter, it is a consequence
# ---------------------------------------------------------------------------

class TestEmergentLength:
    def test_sense_length_equals_tsd_plus_element_plus_poly_a(self):
        """Sense: [TSD][ELEMENT][POLY_A] — single TSD copy."""
        result   = _run()
        tsd_len  = result.metadata["tsd_length"]
        poly_a   = result.metadata["poly_a_length"]
        elem_len = len(MOCK_ELEMENT_SEQ)
        expected = tsd_len + elem_len + poly_a
        assert len(result.sequence) == expected, (
            f"Expected {expected} ({tsd_len} TSD + {elem_len} element "
            f"+ {poly_a} poly-A), got {len(result.sequence)}"
        )

    def test_antisense_length_equals_element_plus_poly_a_plus_tsd(self):
        """Antisense: [RC(element+polyA)][TSD] — same total, TSD at end."""
        result   = _run_plus()
        tsd_len  = result.metadata["tsd_length"]
        poly_a   = result.metadata["poly_a_length"]
        elem_len = len(MOCK_ELEMENT_SEQ)
        expected = elem_len + poly_a + tsd_len
        assert len(result.sequence) == expected, (
            f"Expected {expected} ({elem_len} element + {poly_a} poly-A "
            f"+ {tsd_len} TSD), got {len(result.sequence)}"
        )

    def test_element_sequence_present_in_sense(self):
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
            "en_site_strand", "orientation", "ref_base_at_nick",
        }
        assert expected.issubset(_run().metadata.keys())

    def test_ref_base_at_nick_is_single_base(self):
        for en_site in (MOCK_EN_SITE, MOCK_EN_SITE_PLUS):
            result = _run(en_site=en_site)
            ref_base = result.metadata["ref_base_at_nick"]
            assert isinstance(ref_base, str) and len(ref_base) == 1, (
                f"ref_base_at_nick should be a single character, got {ref_base!r}"
            )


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
