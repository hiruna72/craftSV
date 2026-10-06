"""
Construction primitives — coordinate geometry and sequence assembly
operations used during NAHR and repeat expansion mechanism execution.

All functions here are stubs. Full implementation is part of Cycle 3
(genome layer) or later cycles (NAHR mechanisms).
"""

from __future__ import annotations

import random

from craftsv.models.genomic import Alignment, CrossoverPoint, DeletionInterval, ElementPair, Locus


def select_crossover(
    element_a: object,
    element_b: object,
    alignment: Alignment,
) -> CrossoverPoint:
    """Pick a crossover position within the homology region of an element pair.

    Stub — implemented when NAHR mechanisms are added.
    """
    raise NotImplementedError(
        f"select_crossover is not yet implemented. "
        f"element_a={element_a!r}, element_b={element_b!r}"
    )


def define_deletion(start: int, end: int, chrom: str) -> DeletionInterval:
    """Define the genomic interval removed by an NAHR deletion.

    Stub — implemented when NAHR mechanisms are added.
    """
    raise NotImplementedError(
        f"define_deletion is not yet implemented. "
        f"chrom={chrom}, start={start}, end={end}"
    )


def insert_at_locus(locus: Locus, sequence: str, position: str) -> object:
    """Insert a sequence at an existing tandem repeat locus.

    Stub — implemented when tandem repeat expansion mechanisms are added.
    """
    raise NotImplementedError(
        f"insert_at_locus is not yet implemented. "
        f"locus={locus!r}, position={position}"
    )


def identity(input: object) -> object:
    """Pass-through operation — returns its input unchanged.

    Used as the no-op branch in L1 conditional steps (e.g. full-length
    element retained, no truncation applied).
    """
    return input


def add_int(value: int, addend: int) -> int:
    """Return value + addend (integer arithmetic).

    Used in mechanism YAML to shift a genomic position by a fixed offset,
    e.g. computing the EN nick position from the motif start position.
    """
    return int(value) + int(addend)


def subtract_int(value: int, subtrahend: int) -> int:
    """Return value - subtrahend (integer arithmetic).

    Used in tandem repeat contraction YAML to compute the deletion start
    position: locus_end - deletion_length (trim from the 3′ end of the repeat).
    """
    return int(value) - int(subtrahend)


def scale_int(value: int, factor: float) -> int:
    """Return max(1, int(value * factor)).

    Used in mechanism YAML to compute a retained element length from a
    full-length sequence and a sampled retention fraction.  The floor of 1
    ensures at least one base is retained even for very small factors.
    """
    return max(1, int(int(value) * float(factor)))


def subtract_float(value: float, subtrahend: float) -> float:
    """Return value - subtrahend (floating-point arithmetic).

    Used in tandem repeat YAML to compute delta_copies:
      expansion  : delta = new_copies - ref_copies  (positive; fed into repeat_unit)
      contraction: delta = ref_copies - new_copies  (positive; fed into scale_int
                   to derive deletion_length)
    """
    return float(value) - float(subtrahend)


def add_float(value: float, addend: float) -> float:
    """Return value + addend (floating-point arithmetic).

    Used in tandem repeat YAML to compute copies_bound: the minimum new_copies
    that guarantees at least 1 bp is inserted/deleted (ref ± 1/motif_length).
    """
    return float(value) + float(addend)


def divide_float(value: float, divisor: float) -> float:
    """Return value / divisor (floating-point arithmetic).

    Used in tandem repeat YAML to compute copy_step = 1 / motif_length —
    the minimum copy-number delta that produces ≥1 inserted/deleted base.
    """
    if float(divisor) == 0.0:
        raise ValueError(f"divide_float: divisor is 0")
    return float(value) / float(divisor)


def region_usable_span(region_start: int, region_end: int) -> int:
    """Return the bases of a region available for a span: end - max(start, 1).

    Position 0 is excluded because a deletion needs an anchor base before the
    span. Used by random_deletion to bound the sampled size.
    """
    return int(region_end) - max(int(region_start), 1)


def sample_position_in_region(
    region_start: int,
    region_end:   int,
    span:         int,
    rng:          random.Random,
) -> int:
    """Draw a 0-based start so that [start, start + span) lies inside the region.

    start is at least 1 (anchor base before a deletion) and, for span 0
    (insertion), at most region_end - 1. Uniform over the valid starts.

    Raises ValueError if the region has no valid start for this span; the
    coordinator and the size bound in random_deletion prevent that.
    """
    lo = max(int(region_start), 1)
    hi = int(region_end) - max(int(span), 1)
    if hi < lo:
        raise ValueError(
            f"sample_position_in_region: no valid start for span {span} in "
            f"region [{region_start}, {region_end})"
        )
    return rng.randint(lo, hi)
