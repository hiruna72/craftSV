import random
from pathlib import Path

import pytest

from craftsv.genome.loader import FastaGenome
from craftsv.mechanisms.primitives.sequence_ops import (
    ConsensusElement,
    TruncationResult,
    concatenate,
    extract_at_site,
    invert_5prime_segment,
    load_consensus,
    repeat_base,
    replicate_with_errors,
    reverse_complement,
    truncate_5prime,
)
from craftsv.models.genomic import MotifSite, Strand

FIXTURES = Path(__file__).parent.parent.parent / "fixtures"
SIMPLE   = FIXTURES / "simple_test.fa"


# ---------------------------------------------------------------------------
# reverse_complement
# ---------------------------------------------------------------------------

class TestReverseComplement:
    def test_basic(self):
        assert reverse_complement("ATCG") == "CGAT"

    def test_known_alu_snippet(self):
        # TTTTAA (L1 EN site) → complement is AAAATT, reversed → TTAAAA
        assert reverse_complement("TTTTAA") == "TTAAAA"

    def test_palindrome(self):
        # AATT is its own reverse complement
        assert reverse_complement("AATT") == "AATT"

    def test_single_bases(self):
        assert reverse_complement("A") == "T"
        assert reverse_complement("T") == "A"
        assert reverse_complement("C") == "G"
        assert reverse_complement("G") == "C"

    def test_lowercase_preserved(self):
        assert reverse_complement("atcg") == "cgat"

    def test_mixed_case_preserved(self):
        assert reverse_complement("ATcg") == "cgAT"

    def test_n_passes_through(self):
        assert reverse_complement("ANG") == "CNT"
        assert reverse_complement("N") == "N"
        assert reverse_complement("NNN") == "NNN"

    def test_empty_string(self):
        assert reverse_complement("") == ""

    def test_double_reverse_complement_is_identity(self):
        seq = "ACGTNNACGT"
        assert reverse_complement(reverse_complement(seq)) == seq


# ---------------------------------------------------------------------------
# concatenate
# ---------------------------------------------------------------------------

class TestConcatenate:
    def test_basic(self):
        assert concatenate(["AAA", "TTT"]) == "AAATTT"

    def test_empty_strings_skipped(self):
        assert concatenate(["AAA", "", "TTT"]) == "AAATTT"

    def test_empty_list(self):
        assert concatenate([]) == ""

    def test_single_element(self):
        assert concatenate(["ACGT"]) == "ACGT"

    def test_preserves_order(self):
        result = concatenate(["5TSD", "ELEMENT", "POLYA", "3TSD"])
        assert result == "5TSDELEMENTPOLYA3TSD"


# ---------------------------------------------------------------------------
# repeat_base
# ---------------------------------------------------------------------------

class TestRepeatBase:
    def test_poly_a(self):
        result = repeat_base("A", 25)
        assert result == "A" * 25
        assert len(result) == 25

    def test_zero_length(self):
        assert repeat_base("A", 0) == ""

    def test_other_bases(self):
        assert repeat_base("C", 5) == "CCCCC"

    def test_invalid_base_raises(self):
        with pytest.raises(ValueError, match="single character"):
            repeat_base("AA", 10)

    def test_empty_base_raises(self):
        with pytest.raises(ValueError, match="single character"):
            repeat_base("", 10)

    def test_negative_length_raises(self):
        with pytest.raises(ValueError, match=">="):
            repeat_base("A", -1)


# ---------------------------------------------------------------------------
# truncate_5prime
# ---------------------------------------------------------------------------

class TestTruncate5prime:
    def test_truncation_retains_3prime_end(self):
        result = truncate_5prime("AAAATTTT", retained_length=4)
        assert result.sequence == "TTTT"
        assert result.was_truncated is True

    def test_length_property(self):
        result = truncate_5prime("ACGTACGT", retained_length=3)
        assert result.length == 3

    def test_full_length_when_retained_equals_seq_length(self):
        seq = "ACGTACGT"
        result = truncate_5prime(seq, retained_length=len(seq))
        assert result.sequence == seq
        assert result.was_truncated is False

    def test_full_length_when_retained_exceeds_seq_length(self):
        seq = "ACGT"
        result = truncate_5prime(seq, retained_length=1000)
        assert result.sequence == seq
        assert result.was_truncated is False

    def test_retain_one_base(self):
        result = truncate_5prime("AAAAT", retained_length=1)
        assert result.sequence == "T"
        assert result.was_truncated is True

    def test_retain_zero_returns_empty(self):
        result = truncate_5prime("ACGT", retained_length=0)
        assert result.sequence == ""
        assert result.was_truncated is True
        assert result.length == 0

    def test_negative_retained_length_raises(self):
        with pytest.raises(ValueError, match=">= 0"):
            truncate_5prime("ACGT", retained_length=-1)

    def test_l1_like_truncation(self):
        # Full L1HS is ~6 kb; typical truncation retains ~900 bp from 3' end
        full_l1 = "A" * 900 + "T" * 5100
        result = truncate_5prime(full_l1, retained_length=900)
        assert result.sequence == "T" * 900
        assert result.was_truncated is True
        assert result.length == 900


# ---------------------------------------------------------------------------
# invert_5prime_segment
# ---------------------------------------------------------------------------

class TestInvert5primeSegment:
    def test_basic(self):
        # 5' segment "AAAA" → RC is "TTTT"; 3' "CCCC" unchanged
        result = invert_5prime_segment("AAAACCCC", inversion_point=4)
        assert result == "TTTTCCCC"

    def test_single_base_inverted(self):
        result = invert_5prime_segment("ACGT", inversion_point=1)
        assert result == "TCGT"

    def test_rc_applied_to_5prime_only(self):
        seq = "ATCGNNNN"
        result = invert_5prime_segment(seq, inversion_point=4)
        assert result.endswith("NNNN")
        assert result[:4] == reverse_complement("ATCG")

    def test_inversion_point_zero_raises(self):
        with pytest.raises(ValueError):
            invert_5prime_segment("ACGT", inversion_point=0)

    def test_inversion_point_at_end_raises(self):
        with pytest.raises(ValueError):
            invert_5prime_segment("ACGT", inversion_point=4)

    def test_inversion_point_beyond_end_raises(self):
        with pytest.raises(ValueError):
            invert_5prime_segment("ACGT", inversion_point=10)

    def test_output_length_preserved(self):
        seq = "ACGTACGTACGT"
        result = invert_5prime_segment(seq, inversion_point=6)
        assert len(result) == len(seq)


# ---------------------------------------------------------------------------
# replicate_with_errors
# ---------------------------------------------------------------------------

class TestReplicateWithErrors:
    _error_types = {"substitution": 0.6, "insertion": 0.2, "deletion": 0.2}

    def test_zero_error_rate_produces_exact_copies(self):
        rng = random.Random(42)
        motif = "AAGGG"
        result = replicate_with_errors(motif, copies=10, error_rate=0.0,
                                       error_types=self._error_types, rng=rng)
        assert result == motif * 10

    def test_copy_count_without_errors(self):
        rng = random.Random(0)
        motif = "ATG"
        result = replicate_with_errors(motif, copies=5, error_rate=0.0,
                                       error_types=self._error_types, rng=rng)
        assert len(result) == len(motif) * 5

    def test_zero_copies_returns_empty(self):
        rng = random.Random(0)
        result = replicate_with_errors("AAGGG", copies=0, error_rate=0.02,
                                       error_types=self._error_types, rng=rng)
        assert result == ""

    def test_substitutions_change_bases(self):
        # With error_rate=1 and only substitutions, every base must change
        rng = random.Random(1)
        motif = "ACGT"
        result = replicate_with_errors(motif, copies=1, error_rate=1.0,
                                       error_types={"substitution": 1.0,
                                                    "insertion": 0.0,
                                                    "deletion": 0.0},
                                       rng=rng)
        assert len(result) == len(motif)
        for orig, mutated in zip(motif, result):
            assert orig != mutated, f"Base {orig!r} was not substituted"

    def test_deletions_shorten_output(self):
        # With error_rate=1 and only deletions, output must be empty
        rng = random.Random(1)
        result = replicate_with_errors("ACGT", copies=3, error_rate=1.0,
                                       error_types={"substitution": 0.0,
                                                    "insertion": 0.0,
                                                    "deletion": 1.0},
                                       rng=rng)
        assert result == ""

    def test_insertions_lengthen_output(self):
        # With error_rate=1 and only insertions, output is 2× per base
        rng = random.Random(1)
        motif = "ACGT"
        result = replicate_with_errors(motif, copies=1, error_rate=1.0,
                                       error_types={"substitution": 0.0,
                                                    "insertion": 1.0,
                                                    "deletion": 0.0},
                                       rng=rng)
        assert len(result) == len(motif) * 2

    def test_realistic_error_rate_output_length_in_range(self):
        # error_rate=0.02, mix of types — output length should be close to
        # copies * len(motif); allow ±10% slack over many copies
        rng = random.Random(99)
        motif = "AAGGG"
        copies = 200
        result = replicate_with_errors(motif, copies=copies, error_rate=0.02,
                                       error_types=self._error_types, rng=rng)
        expected = len(motif) * copies
        assert expected * 0.9 < len(result) < expected * 1.1

    def test_output_contains_only_valid_bases(self):
        rng = random.Random(7)
        result = replicate_with_errors("ACGT", copies=50, error_rate=0.1,
                                       error_types=self._error_types, rng=rng)
        assert all(b in "ACGT" for b in result)

    def test_negative_copies_raises(self):
        with pytest.raises(ValueError, match=">= 0"):
            replicate_with_errors("ACGT", copies=-1, error_rate=0.0,
                                  error_types=self._error_types,
                                  rng=random.Random(0))

    def test_invalid_error_rate_raises(self):
        rng = random.Random(0)
        with pytest.raises(ValueError, match="\\[0, 1\\]"):
            replicate_with_errors("ACGT", copies=1, error_rate=1.5,
                                  error_types=self._error_types, rng=rng)

    def test_empty_motif_raises(self):
        with pytest.raises(ValueError, match="non-empty"):
            replicate_with_errors("", copies=5, error_rate=0.0,
                                  error_types=self._error_types,
                                  rng=random.Random(0))

    def test_zero_weight_error_types_raises(self):
        with pytest.raises(ValueError, match="positive"):
            replicate_with_errors("ACGT", copies=1, error_rate=0.1,
                                  error_types={"substitution": 0.0,
                                               "insertion": 0.0,
                                               "deletion": 0.0},
                                  rng=random.Random(0))


# ---------------------------------------------------------------------------
# Stubs raise NotImplementedError
# ---------------------------------------------------------------------------

ELEMENT_DB = Path(__file__).parent.parent.parent.parent / "craftsv" / "data" / "element_db"


class TestLoadConsensus:
    def test_none_database_raises(self):
        with pytest.raises(ValueError, match="element_db"):
            load_consensus(None, "SINE/Alu", "AluYa5")

    def test_missing_family_file_raises(self, tmp_path):
        with pytest.raises(ValueError, match="No element database file"):
            load_consensus(tmp_path, "SINE/Alu", "AluYa5")

    def test_missing_subfamily_raises(self, tmp_path):
        fa = tmp_path / "SINE_Alu.fa"
        fa.write_text(">AluY SINE/Alu DF000000002\nACGTACGT\n")
        with pytest.raises(ValueError, match="AluYa5"):
            load_consensus(tmp_path, "SINE/Alu", "AluYa5")

    def test_returns_consensus_element(self, tmp_path):
        fa = tmp_path / "SINE_Alu.fa"
        fa.write_text(">AluYa5 SINE/Alu DF000000053\nACGTACGT\n")
        result = load_consensus(tmp_path, "SINE/Alu", "AluYa5")
        assert isinstance(result, ConsensusElement)
        assert result.subfamily == "AluYa5"
        assert result.family    == "SINE/Alu"
        assert result.sequence  == "ACGTACGT"

    def test_sequence_uppercased(self, tmp_path):
        fa = tmp_path / "SINE_Alu.fa"
        fa.write_text(">AluYa5 SINE/Alu DF000000053\nacgtacgt\n")
        result = load_consensus(tmp_path, "SINE/Alu", "AluYa5")
        assert result.sequence == "ACGTACGT"

    def test_multiline_sequence(self, tmp_path):
        fa = tmp_path / "SINE_Alu.fa"
        fa.write_text(">AluYa5 SINE/Alu DF000000053\nACGT\nACGT\n")
        result = load_consensus(tmp_path, "SINE/Alu", "AluYa5")
        assert result.sequence == "ACGTACGT"

    def test_selects_correct_subfamily_from_multi_record_file(self, tmp_path):
        fa = tmp_path / "SINE_Alu.fa"
        fa.write_text(
            ">AluY SINE/Alu DF000000002\nAAAA\n"
            ">AluYa5 SINE/Alu DF000000053\nCCCC\n"
            ">AluJb SINE/Alu DF000000007\nGGGG\n"
        )
        assert load_consensus(tmp_path, "SINE/Alu", "AluYa5").sequence == "CCCC"
        assert load_consensus(tmp_path, "SINE/Alu", "AluY").sequence   == "AAAA"
        assert load_consensus(tmp_path, "SINE/Alu", "AluJb").sequence  == "GGGG"

    def test_slash_family_normalised_to_filename(self, tmp_path):
        # SINE/Alu → SINE_Alu.fa
        fa = tmp_path / "SINE_Alu.fa"
        fa.write_text(">AluYa5 SINE/Alu DF000000053\nACGT\n")
        result = load_consensus(tmp_path, "SINE/Alu", "AluYa5")
        assert result.sequence == "ACGT"

    def test_length_property(self, tmp_path):
        fa = tmp_path / "SINE_Alu.fa"
        fa.write_text(">AluYa5 SINE/Alu DF000000053\nACGTACGT\n")
        result = load_consensus(tmp_path, "SINE/Alu", "AluYa5")
        assert result.length == 8

    # Built-in database sanity checks
    def test_builtin_db_exists(self):
        assert (ELEMENT_DB / "SINE_Alu.fa").exists()

    def test_builtin_alu_subfamilies_loadable(self):
        for subfamily in ("AluYa5", "AluYb8", "AluY", "AluSx", "AluJb"):
            result = load_consensus(ELEMENT_DB, "SINE/Alu", subfamily)
            assert len(result.sequence) > 200, f"{subfamily} sequence too short"
            assert result.subfamily == subfamily

    def test_builtin_sequences_are_dna(self):
        result = load_consensus(ELEMENT_DB, "SINE/Alu", "AluYa5")
        assert set(result.sequence) <= set("ACGTN")


# ---------------------------------------------------------------------------
# extract_at_site
# ---------------------------------------------------------------------------

def _site(chrom: str, position: int) -> MotifSite:
    return MotifSite(chrom=chrom, position=position, strand=Strand.PLUS,
                     motif_match="TTTTAA", degeneracy=0, score=1.0)


class TestExtractAtSite:
    def test_downstream_extracts_correct_sequence(self):
        genome = FastaGenome(SIMPLE)
        site   = _site("chr1", 50)
        seq    = extract_at_site(genome, site, length=6, direction="downstream")
        assert seq == "TTTTAA"

    def test_downstream_length_respected(self):
        genome = FastaGenome(SIMPLE)
        site   = _site("chr1", 0)
        seq    = extract_at_site(genome, site, length=4, direction="downstream")
        assert len(seq) == 4

    def test_upstream_extracts_before_position(self):
        genome = FastaGenome(SIMPLE)
        # fetch 4 bp upstream of position 4: [0, 4) = "ACGT"
        site   = _site("chr1", 4)
        seq    = extract_at_site(genome, site, length=4, direction="upstream")
        assert seq == "ACGT"

    def test_returns_uppercase(self):
        genome = FastaGenome(SIMPLE)
        site   = _site("chr1", 0)
        seq    = extract_at_site(genome, site, length=10)
        assert seq == seq.upper()

    def test_default_direction_is_downstream(self):
        genome = FastaGenome(SIMPLE)
        site   = _site("chr1", 50)
        assert extract_at_site(genome, site, length=6) == \
               extract_at_site(genome, site, length=6, direction="downstream")

    def test_invalid_direction_raises(self):
        genome = FastaGenome(SIMPLE)
        site   = _site("chr1", 50)
        with pytest.raises(ValueError, match="direction"):
            extract_at_site(genome, site, length=6, direction="sideways")

    def test_out_of_bounds_raises(self):
        genome = FastaGenome(SIMPLE)
        site   = _site("chr1", 0)
        with pytest.raises(ValueError):
            extract_at_site(genome, site, length=10_000, direction="downstream")
