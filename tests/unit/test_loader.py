"""
Tests for craftsv.genome.loader.

Fixtures used:
  simple_test.fa    — chr1, 600 bp, TTTTAA at positions 50, 200, 400
  two_chrom_test.fa — chr1 300 bp (TTTTAA@50) + chr2 300 bp (TTTTAA@150)

Masking tests create temporary FASTA files using pytest's tmp_path fixture
to avoid committing large or redundant fixture files.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from craftsv.genome.loader import (
    FastaGenome,
    GenomeBuild,
    GenomeValidationError,
    load_genome,
    validate_genome,
)
from craftsv.validation.types import Severity

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

FIXTURES  = Path(__file__).parent.parent / "fixtures"
SIMPLE    = FIXTURES / "simple_test.fa"
TWO_CHROM = FIXTURES / "two_chrom_test.fa"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _write_fasta(path: Path, sequences: dict[str, str], width: int = 60) -> None:
    """Write a minimal FASTA file from {name: sequence}."""
    with open(path, "w") as fh:
        for name, seq in sequences.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


# ---------------------------------------------------------------------------
# FastaGenome.fetch
# ---------------------------------------------------------------------------

class TestFetch:
    def test_en_site_at_position_50(self):
        assert FastaGenome(SIMPLE).fetch("chr1", 50, 56) == "TTTTAA"

    def test_en_site_at_position_200(self):
        assert FastaGenome(SIMPLE).fetch("chr1", 200, 206) == "TTTTAA"

    def test_en_site_at_position_400(self):
        assert FastaGenome(SIMPLE).fetch("chr1", 400, 406) == "TTTTAA"

    def test_fetch_full_chromosome(self):
        seq = FastaGenome(SIMPLE).fetch("chr1", 0, 600)
        assert len(seq) == 600

    def test_fetch_single_base(self):
        # pos 0 in ACGT-repeating background is A
        assert FastaGenome(SIMPLE).fetch("chr1", 0, 1) == "A"

    def test_fetch_empty_interval(self):
        assert FastaGenome(SIMPLE).fetch("chr1", 100, 100) == ""

    def test_fetch_returns_uppercase(self):
        seq = FastaGenome(SIMPLE).fetch("chr1", 0, 20)
        assert seq == seq.upper()

    def test_fetch_two_chromosomes(self):
        genome = FastaGenome(TWO_CHROM)
        assert genome.fetch("chr1", 50, 56)   == "TTTTAA"
        assert genome.fetch("chr2", 150, 156) == "TTTTAA"

    def test_fetch_invalid_chrom_raises(self):
        with pytest.raises(KeyError, match="chrX"):
            FastaGenome(SIMPLE).fetch("chrX", 0, 10)

    def test_fetch_negative_start_raises(self):
        with pytest.raises(ValueError, match="start must be >= 0"):
            FastaGenome(SIMPLE).fetch("chr1", -1, 10)

    def test_fetch_end_exceeds_length_raises(self):
        with pytest.raises(ValueError, match="exceeds chromosome"):
            FastaGenome(SIMPLE).fetch("chr1", 0, 10_000)

    def test_fetch_start_greater_than_end_raises(self):
        with pytest.raises(ValueError, match="start .* > end"):
            FastaGenome(SIMPLE).fetch("chr1", 100, 50)


# ---------------------------------------------------------------------------
# FastaGenome metadata
# ---------------------------------------------------------------------------

class TestMetadata:
    def test_chromosomes_single(self):
        assert FastaGenome(SIMPLE).chromosomes == ["chr1"]

    def test_chromosomes_two(self):
        assert FastaGenome(TWO_CHROM).chromosomes == ["chr1", "chr2"]

    def test_chromosome_count_single(self):
        assert FastaGenome(SIMPLE).chromosome_count == 1

    def test_chromosome_count_two(self):
        assert FastaGenome(TWO_CHROM).chromosome_count == 2

    def test_chromosome_length_simple(self):
        assert FastaGenome(SIMPLE).chromosome_length("chr1") == 600

    def test_chromosome_length_two_chrom(self):
        genome = FastaGenome(TWO_CHROM)
        assert genome.chromosome_length("chr1") == 300
        assert genome.chromosome_length("chr2") == 300

    def test_chromosome_length_invalid_raises(self):
        with pytest.raises(KeyError, match="chrZ"):
            FastaGenome(SIMPLE).chromosome_length("chrZ")

    def test_genome_size_single(self):
        assert FastaGenome(SIMPLE).genome_size == 600

    def test_genome_size_two_chrom(self):
        assert FastaGenome(TWO_CHROM).genome_size == 600

    def test_uses_chr_prefix_true(self):
        assert FastaGenome(SIMPLE).uses_chr_prefix is True

    def test_uses_chr_prefix_false(self, tmp_path):
        fa = tmp_path / "nopfx.fa"
        _write_fasta(fa, {"1": "ACGT" * 10})
        assert FastaGenome(fa).uses_chr_prefix is False

    def test_contains_present(self):
        assert "chr1" in FastaGenome(SIMPLE)

    def test_contains_absent(self):
        assert "chrX" not in FastaGenome(SIMPLE)

    def test_repr_contains_filename(self):
        assert "simple_test.fa" in repr(FastaGenome(SIMPLE))

    def test_repr_contains_chrom_count(self):
        assert "chromosomes=1" in repr(FastaGenome(SIMPLE))


# ---------------------------------------------------------------------------
# validate_genome — build profile
# ---------------------------------------------------------------------------

class TestBuildProfileValidation:
    def test_unknown_build_no_errors(self):
        result = validate_genome(FastaGenome(SIMPLE), build=GenomeBuild.UNKNOWN)
        assert not result.has_errors

    def test_grch38_chromosome_count_error(self):
        # simple_test.fa has 1 chrom; GRCh38 expects ≥24
        result = validate_genome(FastaGenome(SIMPLE), build=GenomeBuild.GRCH38)
        checks = {e.check for e in result.errors}
        assert "build_chromosome_count" in checks

    def test_grch38_genome_size_error(self):
        # simple_test.fa is 600 bp; GRCh38 expects ≥2.9 Gbp
        result = validate_genome(FastaGenome(SIMPLE), build=GenomeBuild.GRCH38)
        checks = {e.check for e in result.errors}
        assert "build_genome_size" in checks

    def test_error_message_is_actionable(self):
        result = validate_genome(FastaGenome(SIMPLE), build=GenomeBuild.GRCH38)
        for err in result.errors:
            assert len(err.message) > 20   # not an empty/trivial message


# ---------------------------------------------------------------------------
# validate_genome — chromosome naming
# ---------------------------------------------------------------------------

class TestChrNamingValidation:
    def test_consistent_chr_prefix_no_warning(self):
        result = validate_genome(FastaGenome(SIMPLE), build=GenomeBuild.UNKNOWN)
        checks = {w.check for w in result.warnings}
        assert "chr_naming_mixed" not in checks

    def test_mixed_naming_produces_warning(self, tmp_path):
        fa = tmp_path / "mixed.fa"
        _write_fasta(fa, {"chr1": "ACGT" * 10, "2": "ACGT" * 10})
        result = validate_genome(FastaGenome(fa), build=GenomeBuild.UNKNOWN)
        checks = {w.check for w in result.warnings}
        assert "chr_naming_mixed" in checks


# ---------------------------------------------------------------------------
# validate_genome — masking
# ---------------------------------------------------------------------------

class TestMaskingValidation:
    def test_unmasked_genome_no_masking_issue(self):
        result = validate_genome(FastaGenome(SIMPLE), build=GenomeBuild.UNKNOWN,
                                 rng=random.Random(0))
        checks = {i.check for i in result.issues}
        assert "masking" not in checks

    def test_heavy_masking_raises_error(self, tmp_path):
        # 400/1000 = 40% N — above ERROR threshold (30%)
        fa  = tmp_path / "masked.fa"
        seq = "N" * 400 + "ACGT" * 150
        _write_fasta(fa, {"chr1": seq})
        result = validate_genome(FastaGenome(fa), build=GenomeBuild.UNKNOWN,
                                 rng=random.Random(0))
        errors = [e for e in result.errors if e.check == "masking"]
        assert errors, "Expected masking ERROR for >30% N"

    def test_moderate_masking_warning(self, tmp_path):
        # 150/1000 = 15% N — between WARNING (10%) and ERROR (30%) thresholds
        fa  = tmp_path / "partial.fa"
        seq = "N" * 150 + "ACGT" * 212 + "AC"   # 150 + 850 = 1000 bp
        assert len(seq) == 1000
        _write_fasta(fa, {"chr1": seq})
        result = validate_genome(FastaGenome(fa), build=GenomeBuild.UNKNOWN,
                                 rng=random.Random(0))
        masking = [i for i in result.issues if i.check == "masking"]
        assert masking
        assert masking[0].severity == Severity.WARNING

    def test_masking_error_message_mentions_unmasked(self, tmp_path):
        fa  = tmp_path / "heavy.fa"
        seq = "N" * 500 + "ACGT" * 125
        _write_fasta(fa, {"chr1": seq})
        result = validate_genome(FastaGenome(fa), build=GenomeBuild.UNKNOWN,
                                 rng=random.Random(0))
        errors = [e for e in result.errors if e.check == "masking"]
        assert any("unmasked" in e.message.lower() for e in errors)


# ---------------------------------------------------------------------------
# load_genome
# ---------------------------------------------------------------------------

class TestLoadGenome:
    def test_file_not_found_raises(self):
        with pytest.raises(FileNotFoundError, match="not found"):
            load_genome("/nonexistent/genome.fa")

    def test_valid_load_returns_genome(self):
        genome = load_genome(SIMPLE, build=GenomeBuild.UNKNOWN)
        assert isinstance(genome, FastaGenome)

    def test_build_stored_on_genome(self):
        genome = load_genome(SIMPLE, build=GenomeBuild.UNKNOWN)
        assert genome.build == GenomeBuild.UNKNOWN

    def test_strict_true_raises_on_build_errors(self):
        with pytest.raises(GenomeValidationError, match="validation failed"):
            load_genome(SIMPLE, build=GenomeBuild.GRCH38, strict=True)

    def test_strict_false_returns_genome_despite_errors(self):
        genome = load_genome(SIMPLE, build=GenomeBuild.GRCH38, strict=False)
        assert isinstance(genome, FastaGenome)

    def test_path_as_string_accepted(self):
        genome = load_genome(str(SIMPLE), build=GenomeBuild.UNKNOWN)
        assert isinstance(genome, FastaGenome)
