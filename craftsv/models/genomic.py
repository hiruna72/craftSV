"""
Genomic coordinate and feature types shared across the craftSV pipeline.

These are pure value objects — no business logic, no genome I/O.
All types used as intermediate results by mechanism primitives and
as fields in ResolvedSV output objects live here.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Optional


# ---------------------------------------------------------------------------
# Enumerations
# ---------------------------------------------------------------------------

class Strand(str, Enum):
    PLUS  = "+"
    MINUS = "-"


class JunctionType(str, Enum):
    BLUNT          = "blunt"
    MICROHOMOLOGY  = "microhomology"
    NONTEMPLATED   = "nontemplated"


# ---------------------------------------------------------------------------
# Core coordinate types
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class GenomicPosition:
    """A single base-pair position on a chromosome with strand."""
    chrom:    str
    position: int       # 0-based, half-open (BED convention)
    strand:   Strand = Strand.PLUS


@dataclass(frozen=True)
class Segment:
    """An oriented chromosomal segment — used in complex SV topologies."""
    chrom:       str
    start:       int        # 0-based inclusive
    end:         int        # 0-based exclusive
    orientation: Strand = Strand.PLUS

    @property
    def length(self) -> int:
        return self.end - self.start


# ---------------------------------------------------------------------------
# Repeat / mobile element loci
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Locus:
    """An existing tandem repeat locus in the reference genome."""
    id:           str
    chrom:        str
    start:        int
    end:          int
    repeat_class: str       # e.g. "STR", "VNTR"
    motif:        str       # consensus repeat unit
    copy_count:   int

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class RepeatLocus:
    """A tandem repeat locus from a population TR catalog (prepare_tr_catalog.py output).

    Used as a candidate site for tandem_repeat_expansion and tandem_repeat_contraction.
    ref_copies, pop_min, and pop_max are floating-point to support sub-unit resolution
    (e.g. a locus spanning 2.5 copies of a 4-mer motif).
    """
    chrom:      str
    start:      int    # 0-based
    end:        int    # 0-based exclusive
    motif:      str    # repeat unit sequence
    ref_copies: float  # reference genome copy number = (end - start) / len(motif)
    pop_min:    float  # min copies observed in population (from col5 of TR catalog)
    pop_max:    float  # max copies observed in population

    @property
    def motif_length(self) -> int:
        return len(self.motif)


@dataclass(frozen=True)
class RandomRegion:
    """A genomic region from which random_insertion / random_deletion sample a position.

    Either a whole chromosome or an interval of the global random_regions_bed.
    start is 0-based, end is 0-based exclusive.
    """
    chrom: str
    start: int
    end:   int

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class ElementInfo:
    """A mobile element or segmental duplication instance in the reference."""
    id:         str
    chrom:      str
    start:      int
    end:        int
    strand:     Strand
    family:     str         # e.g. "SINE/Alu", "LINE/L1", "segdup"
    subfamily:  str         # e.g. "AluYa5", "L1HS"

    @property
    def length(self) -> int:
        return self.end - self.start


# ---------------------------------------------------------------------------
# Genome scanning results
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class MotifSite:
    """A single EN cleavage site hit returned by scan_motif."""
    chrom:        str
    position:     int       # position of the nick / cleavage site
    strand:       Strand
    motif_match:  str       # actual sequence matched (e.g. "TTTAAA")
    degeneracy:   int       # number of mismatches from the consensus motif
    score:        float     # match quality in [0, 1]; 1.0 = perfect match


@dataclass
class Alignment:
    """
    Pairwise alignment summary between two homologous elements.
    Carries enough information for select_crossover to pick a position
    within the shared homology region.
    """
    identity:       float   # fraction of aligned positions that match
    aligned_start_a: int    # start of aligned region in element_a (0-based)
    aligned_end_a:   int    # end of aligned region in element_a (exclusive)
    aligned_start_b: int
    aligned_end_b:   int


@dataclass(frozen=True)
class ElementPair:
    """
    A pair of homologous elements suitable for NAHR.
    Returned by scan_element_pairs; consumed by select_crossover.
    """
    element_a:      ElementInfo
    element_b:      ElementInfo
    element_type:   str         # "Alu" | "L1" | "segdup"
    homology_score: float       # sequence identity between the two elements
    alignment:      Alignment


# ---------------------------------------------------------------------------
# Mechanism construction intermediates
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class CrossoverPoint:
    """
    A crossover position within the homology region of an element pair.
    Returned by select_crossover; consumed by define_deletion / nahr_translocation.
    """
    position:             int   # genomic coordinate of the crossover (chrom from element_a)
    position_in_element_a: int  # offset into element_a's sequence
    position_in_element_b: int  # offset into element_b's sequence (corresponding position)


@dataclass(frozen=True)
class DeletionInterval:
    """A genomic interval to be deleted. Returned by define_deletion."""
    chrom:  str
    start:  int
    end:    int

    @property
    def length(self) -> int:
        return self.end - self.start


# ---------------------------------------------------------------------------
# Breakpoint junction features
# ---------------------------------------------------------------------------

@dataclass
class JunctionFeatures:
    """
    Sequence-level features at a breakpoint junction.
    Used in ResolvedTranslocation and (future) ResolvedComplexSV.
    """
    junction_type:       JunctionType
    microhomology_seq:   Optional[str] = None   # present when type == MICROHOMOLOGY
    microhomology_len:   int           = 0
    nontemplated_seq:    Optional[str] = None   # present when type == NONTEMPLATED
    crossover_position:  Optional[int] = None   # position within the homology region