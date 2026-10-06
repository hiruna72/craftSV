"""
Pure sequence manipulation primitives.

All functions here operate only on strings and plain Python types — no
genome file I/O, no DFAM access. Each function is independently testable
without any external data.

Two functions (load_consensus, extract_at_site) are stubbed; they require
the genome and DFAM layers built in Cycle 3.
"""

from __future__ import annotations

import random
from dataclasses import dataclass


# ---------------------------------------------------------------------------
# Return types
# ---------------------------------------------------------------------------

@dataclass
class TruncationResult:
    """
    Returned by truncate_5prime.

    was_truncated  — False when retained_length >= len(original sequence),
                     i.e. the full element was kept.
    sequence       — the (possibly truncated) sequence, always from the 3' end.
    """
    sequence:      str
    was_truncated: bool

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass
class ConsensusElement:
    """
    A mobile element consensus sequence loaded from DFAM.
    Returned by load_consensus (stubbed until Cycle 3).
    """
    family:    str
    subfamily: str
    sequence:  str

    @property
    def length(self) -> int:
        return len(self.sequence)


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

_COMPLEMENT: dict[str, str] = str.maketrans("ACGTacgt", "TGCAtgca")

_BASES = ("A", "C", "G", "T")


# ---------------------------------------------------------------------------
# Implemented primitives (pure — no external data)
# ---------------------------------------------------------------------------

def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA sequence.

    Preserves case. Non-ACGT characters (e.g. N) are passed through
    untouched after complement translation (N has no complement entry,
    so it maps to itself).
    """
    return sequence.translate(_COMPLEMENT)[::-1]


def concatenate(sequences: list[str]) -> str:
    """Join an ordered list of sequences into one string.

    Corresponds to the ``concatenate`` operation in mechanism YAML.
    Empty strings in the list are silently skipped.
    """
    return "".join(sequences)


def repeat_base(base: str, length: int) -> str:
    """Generate a homopolymer run of ``base`` with the given ``length``.

    Used to produce poly-A tails in TPRT mechanism definitions.

    >>> repeat_base("A", 25)
    'AAAAAAAAAAAAAAAAAAAAAAAAA'
    """
    if len(base) != 1:
        raise ValueError(f"repeat_base expects a single character, got {base!r}")
    if length < 0:
        raise ValueError(f"length must be >= 0, got {length}")
    return base * length


def repeat_unit(unit: str, count: float) -> str:
    """Repeat a multi-character sequence unit ``count`` times, supporting fractional counts.

    The integer part of ``count`` gives full copies; the fractional part gives
    a partial copy using the first ``floor(frac * len(unit))`` bases of the unit.

    Used in SVA mechanism definitions to assemble the VNTR domain from a
    representative 49 bp repeat unit, where ``count`` is sampled from a
    continuous distribution to model the natural variability in VNTR length.

    >>> repeat_unit("ACGT", 2.5)
    'ACGTACGTAC'
    >>> repeat_unit("CCCTAA", 3.0)
    'CCCTAACCCTAACCCTAA'
    >>> repeat_unit("ACGT", 0.0)
    ''
    """
    if not unit:
        raise ValueError("unit must be a non-empty string")
    if count < 0:
        raise ValueError(f"count must be >= 0, got {count}")
    whole = int(count)
    partial_len = int((count - whole) * len(unit))
    return unit * whole + unit[:partial_len]


def truncate_5prime(sequence: str, retained_length: int) -> TruncationResult:
    """Remove bases from the 5' end, keeping only the 3'-most ``retained_length`` bases.

    Models premature termination of reverse transcription in L1 insertions,
    where only the 3' portion of the element is incorporated.

    If ``retained_length`` >= len(sequence) the full sequence is returned
    and ``was_truncated`` is False.

    >>> r = truncate_5prime("AAAATTTT", retained_length=4)
    >>> r.sequence
    'TTTT'
    >>> r.was_truncated
    True
    """
    if retained_length < 0:
        raise ValueError(f"retained_length must be >= 0, got {retained_length}")

    if retained_length == 0:
        return TruncationResult(sequence="", was_truncated=True)

    if retained_length >= len(sequence):
        return TruncationResult(sequence=sequence, was_truncated=False)

    return TruncationResult(
        sequence=sequence[-retained_length:],
        was_truncated=True,
    )


def invert_5prime_segment(sequence: str, inversion_point: int) -> str:
    """Reverse-complement the 5' segment up to ``inversion_point``, leaving
    the 3' portion unchanged.

    Models twin priming during L1 retrotransposition: a portion of the 5'
    end is reverse-transcribed from the opposite strand and joined to the
    3' portion, creating a characteristic internal inversion.

    ``inversion_point`` is a 0-based offset; the segment [0, inversion_point)
    is inverted.

    >>> invert_5prime_segment("AAAACCCC", inversion_point=4)
    'TTTTCCCC'
    """
    if not 0 < inversion_point < len(sequence):
        raise ValueError(
            f"inversion_point {inversion_point} out of range for sequence of length {len(sequence)}"
        )
    inverted = reverse_complement(sequence[:inversion_point])
    return inverted + sequence[inversion_point:]


def replicate_with_errors(
    motif:       str,
    copies:      int,
    error_rate:  float,
    error_types: dict[str, float],
    rng:         random.Random,
) -> str:
    """Generate ``copies`` copies of ``motif`` with per-base stochastic errors.

    Models imperfect replication during tandem repeat slippage.

    Parameters
    ----------
    motif:
        The repeat unit to copy (e.g. ``"AAGGG"``).
    copies:
        Number of new copies to produce.
    error_rate:
        Probability of an error at each base position (e.g. 0.02).
    error_types:
        Proportions of each error class. Keys must be a subset of
        ``{"substitution", "insertion", "deletion"}``. Values are
        relative weights (need not sum to 1; they are normalised).
    rng:
        Seeded ``random.Random`` instance for reproducibility.

    Returns
    -------
    str
        Concatenated new repeat copies with errors applied.
    """
    if copies < 0:
        raise ValueError(f"copies must be >= 0, got {copies}")
    if not 0.0 <= error_rate <= 1.0:
        raise ValueError(f"error_rate must be in [0, 1], got {error_rate}")
    if not motif:
        raise ValueError("motif must be a non-empty string")

    # Normalise error type weights
    total_weight = sum(error_types.values())
    if total_weight <= 0:
        raise ValueError("error_types weights must sum to a positive value")
    sub_p   = error_types.get("substitution", 0.0) / total_weight
    ins_p   = error_types.get("insertion",    0.0) / total_weight
    # del_p = remainder; no need to store it

    result: list[str] = []

    for _ in range(copies):
        for base in motif:
            if rng.random() >= error_rate:
                result.append(base)
                continue

            # An error occurs — pick the type
            r = rng.random()
            if r < sub_p:
                # Substitution: replace with a different base
                choices = [b for b in _BASES if b != base.upper()]
                result.append(rng.choice(choices))
            elif r < sub_p + ins_p:
                # Insertion: keep original base and insert a random one after
                result.append(base)
                result.append(rng.choice(_BASES))
            else:
                # Deletion: skip this base (append nothing)
                pass

    return "".join(result)


# ---------------------------------------------------------------------------
# Stubbed primitives — implemented in Cycle 3 (genome / DFAM layer)
# ---------------------------------------------------------------------------

def load_consensus(database: object, family: str, subfamily: str) -> ConsensusElement:
    """Load a mobile element consensus sequence from the element database.

    Parameters
    ----------
    database:
        Path (str or Path) to the element_db directory containing FASTA files
        named by family (e.g. ``SINE_Alu.fa``, ``LINE_L1.fa``).
    family:
        Element family in DFAM slash notation, e.g. ``"SINE/Alu"``.
        Slashes are converted to underscores to form the filename.
    subfamily:
        Specific subfamily name, e.g. ``"AluYa5"``.  Matched against the
        first whitespace-delimited token of each FASTA header (``>token ...``).

    Returns
    -------
    ConsensusElement
        Dataclass with ``family``, ``subfamily``, and ``sequence`` fields.

    Raises
    ------
    ValueError
        If ``database`` is None, the family file is not found, or the
        subfamily record is absent from the file.
    """
    if database is None:
        raise ValueError(
            f"load_consensus requires element_db to be set in the config. "
            f"Requested: {family}/{subfamily}. "
            f"Set element_db to craftsv/data/element_db/ to use the built-in database."
        )

    from pathlib import Path as _Path

    db_dir      = _Path(database)
    family_file = family.replace("/", "_") + ".fa"
    fasta_path  = db_dir / family_file

    if not fasta_path.exists():
        raise ValueError(
            f"No element database file for family '{family}' — "
            f"expected {fasta_path}"
        )

    current_name:     str | None     = None
    current_seq_parts: list[str]     = []

    def _make(name: str, parts: list[str]) -> ConsensusElement:
        return ConsensusElement(
            family=family,
            subfamily=name,
            sequence="".join(parts).upper(),
        )

    with open(fasta_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if current_name == subfamily:
                    return _make(current_name, current_seq_parts)
                current_name      = line[1:].split()[0]
                current_seq_parts = []
            else:
                current_seq_parts.append(line)

    # Check last record in file
    if current_name == subfamily:
        return _make(current_name, current_seq_parts)

    raise ValueError(
        f"Subfamily '{subfamily}' not found in {fasta_path}. "
        f"Available: check the '>' headers in that file."
    )


def extract_at_site(
    genome:      object,
    site:        object,
    length:      int,
    direction:   str = "downstream",
    nick_offset: int = 0,
) -> str:
    """Extract a genomic sequence window at a candidate site.

    Parameters
    ----------
    genome:
        FastaGenome instance used for sequence retrieval.
    site:
        Object with ``.chrom`` (str) and ``.position`` (int, 0-based)
        attributes — typically a MotifSite returned by the indexer.
    length:
        Number of bases to extract.
    direction:
        ``"downstream"`` → [anchor, anchor+length)
        ``"upstream"``   → [anchor-length, anchor)
    nick_offset:
        Shift the anchor by this many bases into the motif before
        computing the window.  Used to align TSD extraction to the
        EN nick position rather than the motif start.
        E.g. for TTAAAA (minus-strand site) the nick is at TT|AAAA
        so nick_offset=2; for TTTTAA (plus-strand site) the nick is
        at TTTT|AA so nick_offset=4.

    Returns uppercase sequence; delegates bounds checking to FastaGenome.fetch.
    """
    chrom  = site.chrom
    anchor = site.position + nick_offset

    if direction == "downstream":
        start, end = anchor, anchor + length
    elif direction == "upstream":
        start, end = anchor - length, anchor
    else:
        raise ValueError(
            f"direction must be 'downstream' or 'upstream', got {direction!r}"
        )

    return genome.fetch(chrom, start, end)

def random_sequence(length: int, gc: float, rng: random.Random) -> str:
    """Return a random DNA sequence of ``length`` bases at GC fraction ``gc``.

    Each base is drawn independently: G and C with probability gc/2 each,
    A and T with probability (1 - gc)/2 each. No CpG depletion or other
    dinucleotide structure is modelled. Used by random_insertion as a
    negative-control sequence.

    >>> import random
    >>> len(random_sequence(10, 0.41, random.Random(0)))
    10
    """
    length = int(length)
    gc = float(gc)
    if length < 0:
        raise ValueError(f"random_sequence: length must be >= 0, got {length}")
    if not 0.0 <= gc <= 1.0:
        raise ValueError(f"random_sequence: gc must be in [0, 1], got {gc}")
    if length == 0:
        return ""
    at, cg = (1.0 - gc) / 2.0, gc / 2.0
    return "".join(rng.choices("ACGT", weights=(at, cg, cg, at), k=length))


def gc_fraction(sequence: str) -> float:
    """Return the fraction of G/C bases in ``sequence`` (case-insensitive).

    Returns 0.0 for an empty sequence.

    >>> gc_fraction("ATGC")
    0.5
    """
    if not sequence:
        return 0.0
    seq = sequence.upper()
    return (seq.count("G") + seq.count("C")) / len(seq)
