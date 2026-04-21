"""
Output types produced by the mechanism engine after sequence construction
and coordinated placement.

Hierarchy:
    ResolvedSV (base)
    ├── ResolvedSingleLocusSV   insertions, deletions, inversions, duplications
    ├── ResolvedTranslocation   interchromosomal NAHR reciprocal translocations
    └── ResolvedComplexSV       chromothripsis, BFB, chromoplexy  (future, not v1.0)

All types carry a stable ID (assigned at config expansion) and a metadata
dict whose keys are mechanism-specific (TSD/poly-A for TPRT, element pair
info for NAHR, motif/copy counts for tandem repeats).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Optional

from craftsv.models.genomic import GenomicPosition, JunctionFeatures, Segment


# ---------------------------------------------------------------------------
# Enumerations
# ---------------------------------------------------------------------------

class SVType(str, Enum):
    INSERTION   = "insertion"
    DELETION    = "deletion"
    INVERSION   = "inversion"
    DUPLICATION = "duplication"


class ComplexTopology(str, Enum):
    CHROMOTHRIPSIS = "chromothripsis"
    BFB            = "bfb"
    CHROMOPLEXY    = "chromoplexy"


# ---------------------------------------------------------------------------
# Base
# ---------------------------------------------------------------------------

@dataclass
class ResolvedSV:
    """
    Base class for all mechanism-constructed SVs.

    id        — stable craftSV ID e.g. craftSV.TPRT.INS.001, assigned at
                config expansion and unchanged through placement and export.
    haplotype — 1 or 2.
    metadata  — mechanism-specific biological details; see each subclass
                docstring for the keys expected per mechanism.
    """
    id:        str
    haplotype: int
    metadata:  dict[str, Any] = field(default_factory=dict)


# ---------------------------------------------------------------------------
# Single-locus events
# ---------------------------------------------------------------------------

@dataclass
class ResolvedSingleLocusSV(ResolvedSV):
    """
    An SV that occupies one contiguous genomic interval.
    Covers all initial-release mechanism outputs:
      - Retrotransposition (TPRT): sv_type=INSERTION, sequence=TSD+element+polyA+TSD
      - NAHR intrachromosomal: sv_type=DELETION | INVERSION | DUPLICATION
      - Tandem repeat expansion: sv_type=INSERTION, sequence=new repeat copies

    Coordinates are 0-based, half-open (BED convention).

    sequence  — full inserted sequence for INS events; empty string for
                DEL/INV/DUP (the change is fully described by coordinates).
    ref_span  — reference bases consumed at the event site.
                0 for all insertions (point events; no reference bases removed).
                For DEL/INV/DUP: number of reference bases deleted/inverted/duplicated.

    Expected metadata keys by mechanism:

    TPRT (Alu / L1 / SVA):
        mechanism, element_family, subfamily, tsd_sequence, tsd_length,
        poly_a_length, truncation (bool), retained_length, en_site_quality,
        has_inversion (L1 only)

    NAHR (intrachromosomal):
        mechanism, mediating_element_a, mediating_element_b, element_type,
        homology, crossover_position, deleted_size (DEL only)

    Tandem repeat:
        mechanism, repeat_class, motif, original_copies, added_copies,
        final_copies, per_copy_error_rate, locus_id
    """
    sv_type:  SVType  = SVType.INSERTION
    chrom:    str     = ""
    position: int     = 0       # insertion point (INS) or interval start (DEL/INV/DUP)
    ref_span: int     = 0       # reference bases consumed; 0 for all insertions
    sequence: str     = ""      # populated for INS; empty for DEL/INV/DUP

    def __post_init__(self) -> None:
        if self.svlen == 0:
            raise ValueError(
                f"[{self.id}] placed SV has svlen=0: "
                f"sv_type={self.sv_type.value!r}, "
                f"sequence={self.sequence!r}, ref_span={self.ref_span}"
            )

    @property
    def svlen(self) -> int:
        """Effective SV size in bp: len(sequence) for INS, ref_span for DEL/INV/DUP."""
        if self.sv_type == SVType.INSERTION:
            return len(self.sequence)
        return self.ref_span


# ---------------------------------------------------------------------------
# Translocation events
# ---------------------------------------------------------------------------

@dataclass
class ResolvedTranslocation(ResolvedSV):
    """
    A reciprocal translocation produced by interchromosomal NAHR.
    Involves coordinated changes at two positions on different chromosomes.

    Both breakpoints must be reserved atomically during placement.
    Exported as a paired BND record in VCF (craftSV.NAHR.BND.001a / .001b).

    Expected metadata keys:
        mechanism, scope ("interchromosomal"), mediating_element_a,
        mediating_element_b, element_type, homology, crossover_position,
        chrom_a, chrom_b
    """
    breakpoint_a: Optional[GenomicPosition]  = None
    breakpoint_b: Optional[GenomicPosition]  = None
    balanced:     bool                       = True
    junction_a:   Optional[JunctionFeatures] = None
    junction_b:   Optional[JunctionFeatures] = None

    # Paired VCF record ID for the mate breakend (set by the export layer)
    mate_id:      Optional[str]              = None


# ---------------------------------------------------------------------------
# Complex multi-breakpoint events (future — not implemented in v1.0)
# ---------------------------------------------------------------------------

@dataclass
class ResolvedComplexSV(ResolvedSV):
    """
    An SV involving many interdependent breakpoints (chromothripsis, BFB,
    chromoplexy). Not produced by any v1.0 mechanism — defined here so
    the type hierarchy is complete and downstream code (export layer,
    placement coordinator) can import it without breaking changes when
    complex mechanisms are added.

    breakpoints          — all N breakpoints in genomic order.
    segments             — ordered retained segments with orientations.
    junctions            — features at each of the N-1 junctions between
                           consecutive retained segments.
    affected_chromosomes — deduplicated list of chromosomes involved.
    """
    topology:             Optional[ComplexTopology] = None
    breakpoints:          list[GenomicPosition]     = field(default_factory=list)
    segments:             list[Segment]             = field(default_factory=list)
    junctions:            list[JunctionFeatures]    = field(default_factory=list)
    affected_chromosomes: list[str]                 = field(default_factory=list)
