"""
Reference genome loader.

Wraps pyfaidx to provide random-access sequence retrieval and validates
the FASTA file against known genome builds before the pipeline runs.

Usage:
    genome = load_genome("/path/to/GRCh38.fa", build=GenomeBuild.GRCH38)
    seq = genome.fetch("chr1", 1000, 2000)   # 0-based, half-open
"""

from __future__ import annotations

import random
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Optional

import pyfaidx

from craftsv.validation.types import Severity, ValidationResult


# ---------------------------------------------------------------------------
# Enumerations and build profiles
# ---------------------------------------------------------------------------

class GenomeBuild(str, Enum):
    GRCH38    = "GRCh38"
    T2T_CHM13 = "T2T-CHM13"
    UNKNOWN   = "unknown"


@dataclass(frozen=True)
class BuildProfile:
    """Expected properties of a known reference genome build."""
    build:            GenomeBuild
    min_chromosomes:  int    # minimum number of sequences expected
    min_genome_size:  int    # minimum total base pairs (approximate)
    chr_prefix:       bool   # True if chromosomes are named "chr1", False for "1"


_BUILD_PROFILES: dict[GenomeBuild, BuildProfile] = {
    GenomeBuild.GRCH38: BuildProfile(
        build=GenomeBuild.GRCH38,
        min_chromosomes=24,           # chr1-22 + chrX + chrY minimum
        min_genome_size=2_900_000_000,
        chr_prefix=True,
    ),
    GenomeBuild.T2T_CHM13: BuildProfile(
        build=GenomeBuild.T2T_CHM13,
        min_chromosomes=23,           # chr1-22 + chrX (haploid — no chrY)
        min_genome_size=3_000_000_000,
        chr_prefix=True,
    ),
}

# Fraction of sampled bases that are N before triggering masking issues
_MASKING_WARNING_THRESHOLD = 0.10
_MASKING_ERROR_THRESHOLD   = 0.30

# Number of random positions sampled per masking check
_MASKING_SAMPLE_SIZE = 10_000


# ---------------------------------------------------------------------------
# FastaGenome — primary object passed through the pipeline
# ---------------------------------------------------------------------------

class FastaGenome:
    """
    pyfaidx-backed random-access reference genome.

    All coordinates are 0-based, half-open (BED convention), matching the
    coordinate system used throughout craftSV.

    Parameters
    ----------
    fasta_path:
        Path to the FASTA file. A .fai index is created automatically by
        pyfaidx if absent.
    build:
        Declared genome build. Used for validation and metadata only;
        does not affect sequence retrieval.
    """

    def __init__(
        self,
        fasta_path: str | Path,
        build:      GenomeBuild = GenomeBuild.UNKNOWN,
    ) -> None:
        self.path  = Path(fasta_path)
        self.build = build
        self._fasta = pyfaidx.Fasta(str(self.path), as_raw=True)

    # ------------------------------------------------------------------
    # Sequence access
    # ------------------------------------------------------------------

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """Return the reference sequence for chrom:[start, end).

        Coordinates are 0-based, half-open. Returns uppercase sequence;
        N's are preserved. Soft-masked lowercase bases are uppercased.
        """
        if chrom not in self._fasta:
            raise KeyError(f"Chromosome {chrom!r} not found in {self.path.name}")
        if start < 0:
            raise ValueError(f"start must be >= 0, got {start}")
        chrom_len = len(self._fasta[chrom])
        if end > chrom_len:
            raise ValueError(
                f"end {end} exceeds chromosome {chrom!r} length {chrom_len}"
            )
        if start > end:
            raise ValueError(f"start {start} > end {end}")
        return str(self._fasta[chrom][start:end]).upper()

    def chromosome_length(self, chrom: str) -> int:
        """Return the length of a chromosome in base pairs."""
        if chrom not in self._fasta:
            raise KeyError(f"Chromosome {chrom!r} not found in {self.path.name}")
        return len(self._fasta[chrom])

    # ------------------------------------------------------------------
    # Metadata
    # ------------------------------------------------------------------

    @property
    def chromosomes(self) -> list[str]:
        """All sequence names in the FASTA, in file order."""
        return list(self._fasta.keys())

    @property
    def chromosome_count(self) -> int:
        return len(self._fasta.keys())

    @property
    def genome_size(self) -> int:
        """Total number of bases across all sequences."""
        return sum(len(self._fasta[c]) for c in self._fasta.keys())

    @property
    def uses_chr_prefix(self) -> bool:
        """True if the first sequence name starts with 'chr'."""
        first = next(iter(self._fasta.keys()), "")
        return first.startswith("chr")

    def __contains__(self, chrom: str) -> bool:
        return chrom in self._fasta

    def __repr__(self) -> str:
        return (
            f"FastaGenome(path={self.path.name!r}, build={self.build.value!r}, "
            f"chromosomes={self.chromosome_count})"
        )

    def __del__(self) -> None:
        try:
            self._fasta.close()
        except Exception:
            pass


# ---------------------------------------------------------------------------
# Public loader function
# ---------------------------------------------------------------------------

def load_genome(
    fasta_path: str | Path,
    build:      GenomeBuild          = GenomeBuild.UNKNOWN,
    strict:     bool                 = True,
    rng:        Optional[random.Random] = None,
) -> FastaGenome:
    """Load and validate a reference genome FASTA.

    Parameters
    ----------
    fasta_path:
        Path to the FASTA file. A .fai index is built automatically if absent.
    build:
        Declared genome build for validation. Use GenomeBuild.UNKNOWN to
        skip build-specific checks (e.g. for synthetic test genomes).
    strict:
        If True (default), raise GenomeValidationError on any ERROR-severity
        finding. Set to False to get a genome object even with errors
        (useful for testing).
    rng:
        Random state for masking sampling. If None, seed 0 is used so
        results are deterministic.

    Returns
    -------
    FastaGenome

    Raises
    ------
    FileNotFoundError
        If the FASTA file does not exist.
    GenomeValidationError
        If strict=True and any ERROR-severity check fails.
    """
    fasta_path = Path(fasta_path)

    if not fasta_path.exists():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

    try:
        genome = FastaGenome(fasta_path, build=build)
    except Exception as exc:
        raise GenomeValidationError(
            f"Failed to open FASTA {fasta_path}: {exc}"
        ) from exc

    result = validate_genome(genome, build=build, rng=rng or random.Random(0))

    if strict and result.has_errors:
        msg = "\n".join(str(e) for e in result.errors)
        raise GenomeValidationError(
            f"Reference genome validation failed:\n{msg}"
        )

    return genome


def validate_genome(
    genome: FastaGenome,
    build:  GenomeBuild            = GenomeBuild.UNKNOWN,
    rng:    Optional[random.Random] = None,
) -> ValidationResult:
    """Run all genome validation checks and return a ValidationResult.

    Does not raise — callers decide how to handle errors and warnings.
    """
    if rng is None:
        rng = random.Random(0)

    result = ValidationResult()
    _check_build_profile(genome, build, result)
    _check_chr_naming(genome, result)
    _check_masking(genome, rng, result)
    return result


# ---------------------------------------------------------------------------
# Individual validation checks
# ---------------------------------------------------------------------------

def _check_build_profile(
    genome: FastaGenome,
    build:  GenomeBuild,
    result: ValidationResult,
) -> None:
    if build == GenomeBuild.UNKNOWN:
        return

    profile = _BUILD_PROFILES[build]

    if genome.chromosome_count < profile.min_chromosomes:
        result.add(
            Severity.ERROR,
            "build_chromosome_count",
            f"{build.value} expects at least {profile.min_chromosomes} sequences, "
            f"found {genome.chromosome_count}. "
            f"Check that the correct FASTA was provided."
        )

    if genome.genome_size < profile.min_genome_size:
        result.add(
            Severity.ERROR,
            "build_genome_size",
            f"{build.value} expects at least {profile.min_genome_size:,} bp total, "
            f"found {genome.genome_size:,} bp. "
            f"File may be truncated or incorrect."
        )


def _check_chr_naming(
    genome: FastaGenome,
    result: ValidationResult,
) -> None:
    """Warn if chromosome naming is inconsistent within the FASTA."""
    chroms = genome.chromosomes
    if not chroms:
        return

    prefixed   = sum(1 for c in chroms if c.startswith("chr"))
    unprefixed = len(chroms) - prefixed

    if prefixed > 0 and unprefixed > 0:
        result.add(
            Severity.WARNING,
            "chr_naming_mixed",
            f"FASTA contains both 'chr'-prefixed and unprefixed sequence names "
            f"({prefixed} prefixed, {unprefixed} unprefixed). "
            f"Ensure config chromosome names match the FASTA convention."
        )


def _check_masking(
    genome: FastaGenome,
    rng:    random.Random,
    result: ValidationResult,
) -> None:
    """Sample random positions to estimate hard-masking level.

    Hard masking (N's) prevents EN site scanning. Soft masking (lowercase)
    is handled transparently — pyfaidx with as_raw=True uppercases on fetch.
    """
    chroms      = genome.chromosomes
    sample_size = min(_MASKING_SAMPLE_SIZE, genome.genome_size)
    n_count     = 0
    sampled     = 0

    for _ in range(sample_size):
        chrom = rng.choice(chroms)
        c_len = genome.chromosome_length(chrom)
        if c_len < 2:
            continue
        pos  = rng.randint(0, c_len - 2)
        base = genome.fetch(chrom, pos, pos + 1)
        if base == "N":
            n_count += 1
        sampled += 1

    if sampled == 0:
        return

    n_fraction = n_count / sampled

    if n_fraction >= _MASKING_ERROR_THRESHOLD:
        result.add(
            Severity.ERROR,
            "masking",
            f"{n_fraction:.0%} of sampled bases are N — genome appears to be "
            f"hard-masked. craftSV requires an unmasked reference for EN site "
            f"scanning. Provide an unmasked FASTA."
        )
    elif n_fraction >= _MASKING_WARNING_THRESHOLD:
        result.add(
            Severity.WARNING,
            "masking",
            f"{n_fraction:.0%} of sampled bases are N — genome has significant "
            f"hard-masked regions. Placement in these regions will be avoided, "
            f"which may reduce available candidate sites."
        )


# ---------------------------------------------------------------------------
# Exceptions
# ---------------------------------------------------------------------------

class GenomeValidationError(Exception):
    """Raised when strict genome validation fails."""
