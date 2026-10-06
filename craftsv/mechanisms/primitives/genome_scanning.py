"""
Genome scanning primitives — operations that find candidate sites for each
mechanism type.

Design (Model B):
  These functions serve as semantic labels in mechanism YAML definitions.
  At execution time the placement coordinator pre-selects a site from the
  genome index (craftsv.genome.indexer) and passes it to the executor as
  ``candidate``.  The executor pre-populates the step's context entry so
  these functions are never actually called.

  They remain registered in the OperationRegistry so that:
    - YAML validation can confirm operation names are known.
    - Tests that bypass the coordinator can inject mock implementations.
    - A future direct-scan mode could substitute real implementations here.
"""

from __future__ import annotations

from craftsv.models.genomic import ElementPair, Locus, MotifSite, RandomRegion


def scan_motif(
    genome:           object,
    motif:            str,
    allow_degeneracy: int,
    strand:           str,
    score_by:         str,
) -> MotifSite:
    """Semantic label for EN site selection in mechanism YAML.

    Under normal execution the placement coordinator pre-selects a MotifSite
    from the genome index and the executor returns it as a pass-through before
    this function is called.  Raises if called directly (e.g. coordinator not
    used and no mock registered).
    """
    raise NotImplementedError(
        "scan_motif is a coordinator pass-through and should not be called "
        "directly. Pass candidate= to MechanismExecutor.execute(), or register "
        "a mock implementation for tests that bypass the coordinator."
    )


def scan_element_pairs(
    genome:        object,
    element_types: list[str],
    orientation:   str,
    scope:         str,
    min_homology:  float,
    score_by:      str,
    **kwargs,
) -> ElementPair:
    """Semantic label for homologous element pair selection in mechanism YAML.

    Raises if called directly — see scan_motif docstring.
    """
    raise NotImplementedError(
        "scan_element_pairs is a coordinator pass-through. "
        "Pass candidate= to MechanismExecutor.execute()."
    )


def select_repeat_locus(
    genome:              object,
    source:              str,
    min_existing_copies: int,
    **kwargs,
) -> Locus:
    """Semantic label for repeat locus selection in mechanism YAML.

    Raises if called directly — see scan_motif docstring.
    """
    raise NotImplementedError(
        "select_repeat_locus is a coordinator pass-through. "
        "Pass candidate= to MechanismExecutor.execute()."
    )


def select_random_region(genome: object, **kwargs) -> RandomRegion:
    """Semantic label for random-region selection in mechanism YAML.

    Raises if called directly — see scan_motif docstring.
    """
    raise NotImplementedError(
        "select_random_region is a coordinator pass-through. "
        "Pass candidate= to MechanismExecutor.execute()."
    )
