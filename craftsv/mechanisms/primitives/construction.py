"""
Construction primitives — coordinate geometry and sequence assembly
operations used during NAHR and repeat expansion mechanism execution.

All functions here are stubs. Full implementation is part of Cycle 3
(genome layer) or later cycles (NAHR mechanisms).
"""

from __future__ import annotations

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


def scale_int(value: int, factor: float) -> int:
    """Return max(1, int(value * factor)).

    Used in mechanism YAML to compute a retained element length from a
    full-length sequence and a sampled retention fraction.  The floor of 1
    ensures at least one base is retained even for very small factors.
    """
    return max(1, int(int(value) * float(factor)))
