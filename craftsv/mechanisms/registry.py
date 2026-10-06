"""
Operation registry — maps operation names (as used in mechanism YAML files)
to callable Python functions.

Usage:
    registry = OperationRegistry.build_default()
    fn = registry.get("scan_motif")

For testing, build an empty registry and inject mocks:
    registry = OperationRegistry()
    registry.register("scan_motif", my_mock_scan)
    registry.register("load_consensus", my_mock_load)
"""

from __future__ import annotations

from typing import Callable


class OperationRegistry:

    def __init__(self) -> None:
        self._ops: dict[str, Callable] = {}

    def register(self, name: str, fn: Callable) -> None:
        """Register a callable under the given operation name."""
        self._ops[name] = fn

    def get(self, name: str) -> Callable:
        """Return the callable for ``name``.

        Raises KeyError with a clear message if the name is not registered.
        """
        if name not in self._ops:
            raise KeyError(
                f"Operation '{name}' is not registered. "
                f"Registered: {sorted(self._ops.keys())}"
            )
        return self._ops[name]

    def __contains__(self, name: str) -> bool:
        return name in self._ops

    @classmethod
    def build_default(cls) -> OperationRegistry:
        """Build a registry populated with all standard primitives.

        Genome-dependent operations (scan_motif, extract_at_site,
        scan_element_pairs, select_repeat_locus, load_consensus) are
        registered as their current stubs — they raise NotImplementedError
        until Cycle 3 provides real implementations.

        Note: 'conditional' is intentionally absent — it is control flow
        handled directly by the MechanismExecutor, not a registry operation.
        """
        from craftsv.mechanisms.primitives.construction import (
            add_float,
            add_int,
            define_deletion,
            divide_float,
            identity,
            insert_at_locus,
            scale_int,
            select_crossover,
            subtract_float,
            region_usable_span,
            sample_position_in_region,
            subtract_int,
        )
        from craftsv.mechanisms.primitives.genome_scanning import (
            scan_element_pairs,
            scan_motif,
            select_random_region,
            select_repeat_locus,
        )
        from craftsv.mechanisms.primitives.sequence_ops import (
            concatenate,
            extract_at_site,
            gc_fraction,
            invert_5prime_segment,
            load_consensus,
            repeat_base,
            random_sequence,
            repeat_unit,
            replicate_with_errors,
            reverse_complement,
            truncate_5prime,
        )
        from craftsv.mechanisms.primitives.stochastic import (
            sample_float,
            sample_integer,
            sample_uniform,
        )

        reg = cls()

        # Sequence operations
        reg.register("concatenate",           concatenate)
        reg.register("extract_at_site",       extract_at_site)
        reg.register("invert_5prime_segment", invert_5prime_segment)
        reg.register("load_consensus",        load_consensus)
        reg.register("gc_fraction",           gc_fraction)
        reg.register("random_sequence",       random_sequence)
        reg.register("repeat_base",           repeat_base)
        reg.register("repeat_unit",           repeat_unit)
        reg.register("replicate_with_errors", replicate_with_errors)
        reg.register("reverse_complement",    reverse_complement)
        reg.register("truncate_5prime",       truncate_5prime)

        # Stochastic operations
        reg.register("sample_integer",        sample_integer)
        reg.register("sample_float",          sample_float)
        reg.register("sample_uniform",        sample_uniform)

        # Construction operations
        reg.register("add_float",             add_float)
        reg.register("add_int",               add_int)
        reg.register("define_deletion",       define_deletion)
        reg.register("divide_float",          divide_float)
        reg.register("identity",              identity)
        reg.register("scale_int",             scale_int)
        reg.register("subtract_float",        subtract_float)
        reg.register("subtract_int",          subtract_int)
        reg.register("region_usable_span",    region_usable_span)
        reg.register("sample_position_in_region", sample_position_in_region)
        reg.register("insert_at_locus",       insert_at_locus)
        reg.register("select_crossover",      select_crossover)

        # Genome scanning operations (stubs until Cycle 3)
        reg.register("scan_motif",            scan_motif)
        reg.register("scan_element_pairs",    scan_element_pairs)
        reg.register("select_repeat_locus",   select_repeat_locus)
        reg.register("select_random_region",  select_random_region)

        return reg
