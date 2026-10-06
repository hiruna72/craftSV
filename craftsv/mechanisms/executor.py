"""
Mechanism executor — parses mechanism YAML definitions and executes them
using primitives from the operation registry to produce ResolvedSV objects.

Design principles (see docs/claude/roadmap.md, Cycle 2):

  - YAML parameter keys must match Python function parameter names exactly,
    so the executor can call op(**resolved_params) without any remapping.

  - 'genome', 'rng', and 'database' are injected by the executor based on
    the function's signature — they never appear in resolved YAML params.

  - 'conditional' is handled as control flow here, not as a registry op.

  - Step results are stored in the execution context under the step's
    'name' key (no separate 'output' key needed).

  - Distribution parameter specs are always taken from the mechanism YAML
    (biological decisions); enum/float/bool params can be user-supplied.

  - Mechanism inheritance: child 'additional_steps' replace same-named
    base steps in-place, then append any new steps.
"""

from __future__ import annotations

import inspect
import random
import re
from pathlib import Path
from typing import Any, Optional

import yaml

from craftsv.mechanisms.primitives.stochastic import DistributionSpec, sample_integer
from craftsv.mechanisms.registry import OperationRegistry
from craftsv.models.genomic import GenomicPosition
from craftsv.models.resolved_sv import (
    ResolvedSingleLocusSV,
    ResolvedSV,
    ResolvedTranslocation,
    SVType,
)

# Keys that are executor directives on a step dict — not passed to operations.
_STEP_META_KEYS = {"name", "operation", "description", "condition",
                   "if_true", "if_false", "requires"}

# Scanning operations whose results are pre-supplied by the placement coordinator.
# When a candidate is passed to execute(), the first step using one of these
# operations is treated as a pass-through — its context entry is pre-populated
# and the registry function is never called.
_SCANNING_OPERATIONS = {
    "scan_motif", "scan_element_pairs", "select_repeat_locus", "select_random_region",
}

# Matches a string that is entirely a single ${...} reference.
_REF_RE = re.compile(r"^\$\{([^}]+)\}$")


class MechanismExecutor:
    """Parses mechanism YAML definitions and executes them step-by-step."""

    def __init__(
        self,
        registry:   OperationRegistry,
        element_db: object = None,
    ) -> None:
        self.registry   = registry
        self.element_db = element_db   # path injected into load_consensus calls

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def load_mechanism(self, yaml_path: str) -> dict:
        """Load a mechanism YAML file, resolving inheritance if present.

        If the mechanism declares 'inherits: <base_name>', the base YAML
        is loaded from the same directory and the two are merged.
        """
        path = Path(yaml_path)
        with open(path) as fh:
            mech = yaml.safe_load(fh)

        if "inherits" in mech:
            base_path = path.parent / f"{mech['inherits']}.yaml"
            with open(base_path) as fh:
                base = yaml.safe_load(fh)
            mech = self._merge_mechanisms(base, mech)

        return mech

    def execute(
        self,
        mechanism:  dict,
        params:     dict,
        genome:     object,
        rng:        random.Random,
        sv_id:      str,
        haplotype:  int,
        *,
        candidate:  object = None,
    ) -> ResolvedSV:
        """Execute a mechanism definition and return a fully specified SV.

        Parameters
        ----------
        mechanism:
            Loaded (and inheritance-resolved) mechanism dict from load_mechanism.
        params:
            User-supplied parameter values (subfamily, count overrides, etc.).
            Distribution specs are always taken from the mechanism definition;
            user params supply enum/float/bool values.
        genome:
            Reference genome object (injected into genome-dependent primitives).
            May be None in Cycle 2 tests when only pure operations are exercised.
        rng:
            Seeded random.Random instance for full reproducibility.
        sv_id:
            Stable craftSV ID assigned at config expansion (e.g. craftSV.TPRT.INS.001).
        haplotype:
            1 or 2.
        candidate:
            Pre-selected site supplied by the placement coordinator (e.g. a
            MotifSite chosen from the genome index). When provided, the first
            scanning step (scan_motif / scan_element_pairs / select_repeat_locus)
            is treated as a pass-through — its context entry is pre-populated
            and the registry function is never called.
        """
        resolved_params = self._coerce_parameters(
            mechanism.get("parameters", {}), params
        )
        context: dict[str, Any] = {"parameters": resolved_params}

        # Pre-populate context with the coordinator-supplied candidate so that
        # the scanning step becomes a no-op pass-through.
        if candidate is not None:
            for step in mechanism.get("steps", []):
                if step.get("operation") in _SCANNING_OPERATIONS:
                    context[step["name"]] = candidate
                    break

        # Load source element (e.g. DFAM consensus) before executing steps.
        if "source_element" in mechanism:
            context["source_element"] = self._execute_source_element(
                mechanism["source_element"], context, genome, rng
            )

        # Execute steps in order, storing each result under its name.
        for step in mechanism.get("steps", []):
            result = self._execute_step(step, context, genome, rng)
            context[step["name"]] = result

        return self._build_output(
            mechanism["output"], context, sv_id, haplotype
        )

    # ------------------------------------------------------------------
    # Inheritance merging
    # ------------------------------------------------------------------

    def _merge_mechanisms(self, base: dict, child: dict) -> dict:
        """Merge a child mechanism dict into its base.

        Rules:
          - Top-level metadata (mechanism, version, description, references):
            child overrides base.
          - parameters: child entries extend/override base entries.
          - source_element: child overrides base if present.
          - additional_steps: steps sharing a name with a base step replace
            it in-place; new names are appended.
          - output: child overrides base if present.
        """
        merged = dict(base)

        for key in ("mechanism", "version", "description", "references"):
            if key in child:
                merged[key] = child[key]

        merged_params = dict(base.get("parameters", {}))
        merged_params.update(child.get("parameters", {}))
        merged["parameters"] = merged_params

        if "source_element" in child:
            merged["source_element"] = child["source_element"]

        additional = child.get("additional_steps", [])
        if additional:
            steps = list(base.get("steps", []))
            index = {s["name"]: i for i, s in enumerate(steps)}
            for step in additional:
                name = step["name"]
                if name in index:
                    steps[index[name]] = step   # replace in-place
                else:
                    steps.append(step)          # append new step
            merged["steps"] = steps

        if "output" in child:
            merged["output"] = child["output"]

        return merged

    # ------------------------------------------------------------------
    # Step execution
    # ------------------------------------------------------------------

    def _execute_source_element(
        self,
        src:    dict,
        context: dict,
        genome: object,
        rng:    random.Random,
    ) -> Any:
        op_name = src["operation"]
        op_params = {
            k: self._resolve_node(v, context, rng)
            for k, v in src.items()
            # 'operation' is a directive; 'database' is injected, not passed
            if k not in ("operation", "database")
        }
        op_fn = self.registry.get(op_name)
        return op_fn(**self._inject(op_fn, op_params, genome, rng))

    def _execute_step(
        self,
        step:    dict,
        context: dict,
        genome:  object,
        rng:     random.Random,
    ) -> Any:
        # Pass-through: coordinator pre-populated this step's result.
        if step["name"] in context:
            return context[step["name"]]

        operation = step["operation"]

        if operation == "conditional":
            return self._execute_conditional(step, context, genome, rng)

        op_params = {
            k: self._resolve_node(v, context, rng)
            for k, v in step.items()
            if k not in _STEP_META_KEYS
        }
        op_fn = self.registry.get(operation)
        return op_fn(**self._inject(op_fn, op_params, genome, rng))

    def _execute_conditional(
        self,
        step:    dict,
        context: dict,
        genome:  object,
        rng:     random.Random,
    ) -> Any:
        """Evaluate a branch condition and execute the chosen sub-operation.

        Supported condition types:
          probability: <float>   — stochastic branch (P(true) = float)
          equals: [a, b]         — deterministic equality check (true iff a == b)
        """
        condition = step["condition"]

        if "probability" in condition:
            from craftsv.mechanisms.primitives.stochastic import conditional
            probability = self._resolve_node(condition["probability"], context, rng)
            branch_true = conditional(probability, rng)
        elif "equals" in condition:
            a, b = [self._resolve_node(v, context, rng) for v in condition["equals"]]
            branch_true = (a == b)
        else:
            raise ValueError(
                f"Step {step['name']!r}: unknown condition type in {condition!r}. "
                "Expected 'probability' or 'equals'."
            )

        branch_key = "if_true" if branch_true else "if_false"
        branch     = step[branch_key]

        # Execute the branch as an anonymous sub-step.
        sub_step = {**branch, "name": f"_cond_{step['name']}"}
        return self._execute_step(sub_step, context, genome, rng)

    # ------------------------------------------------------------------
    # Reference resolution
    # ------------------------------------------------------------------

    def _resolve_node(
        self,
        node: Any,
        context: dict,
        rng: Optional[random.Random] = None,
    ) -> Any:
        """Recursively resolve ${...} references in any YAML value type.

        Special case: a dict with a 'sample_from' key is treated as an
        inline integer sample expression:
            {sample_from: <DistributionSpec>, max: <optional upper clamp>}
        ``max`` can only lower the distribution's own maximum, never raise it.
        This lets mechanism YAML embed sampling directly in a parameter
        value rather than requiring a separate step.
        """
        if isinstance(node, str):
            return self._resolve_string(node, context)

        if isinstance(node, dict):
            if "sample_from" in node:
                spec = self._resolve_node(node["sample_from"], context, rng)
                if "max" in node:
                    max_val = float(self._resolve_node(node["max"], context, rng))
                    if spec.max is not None:
                        max_val = min(max_val, spec.max)   # clamp: only lowers
                    spec = DistributionSpec(
                        family=spec.family,
                        mean=spec.mean,
                        sd=spec.sd,
                        min=spec.min,
                        max=max_val,
                    )
                return sample_integer(spec, rng)
            return {k: self._resolve_node(v, context, rng) for k, v in node.items()}

        if isinstance(node, list):
            return [self._resolve_node(item, context, rng) for item in node]

        return node   # int, float, bool, None — return as-is

    def _resolve_string(self, value: str, context: dict) -> Any:
        """If the entire string is a ${...} reference, replace it.
        Plain strings (no reference) are returned unchanged."""
        m = _REF_RE.match(value)
        if m:
            return self._resolve_ref(m.group(1), context)
        return value

    def _resolve_ref(self, ref: str, context: dict) -> Any:
        """Resolve a single path expression from the execution context.

        Lookup order for a bare name (no dots):
            1. context[name]                 (step output, source_element, …)
            2. context["parameters"][name]   (mechanism parameter)

        For dotted paths (a.b.c):
            1. Resolve the root as above.
            2. Walk remaining segments via attribute access or dict key.
            3. Special case: .length on str or list → len().
        """
        parts = ref.split(".")
        root  = parts[0]

        if root in context:
            value = context[root]
        elif "parameters" in context and root in context["parameters"]:
            value = context["parameters"][root]
        else:
            raise KeyError(
                f"Cannot resolve ref='{ref}': root='{root}' not found. "
                f"Context keys: {sorted(context.keys())}"
            )

        for attr in parts[1:]:
            if attr == "length" and isinstance(value, (str, list)):
                value = len(value)
            elif isinstance(value, dict):
                value = value[attr]
            else:
                try:
                    value = getattr(value, attr)
                except AttributeError:
                    raise AttributeError(
                        f"Cannot resolve ref='{ref}': "
                        f"{value!r} has no attribute '{attr}'"
                    )

        return value

    # ------------------------------------------------------------------
    # Dependency injection
    # ------------------------------------------------------------------

    def _inject(
        self,
        fn:     Any,
        params: dict,
        genome: object,
        rng:    random.Random,
    ) -> dict:
        """Add genome, rng, and database to params if the function expects them.

        This keeps YAML clean — authors don't need to name these; the executor
        adds them automatically based on the function's signature.
        """
        sig    = inspect.signature(fn)
        result = dict(params)
        if "genome"   in sig.parameters:
            result["genome"]   = genome
        if "rng"      in sig.parameters:
            result["rng"]      = rng
        if "database" in sig.parameters:
            result["database"] = self.element_db
        return result

    # ------------------------------------------------------------------
    # Output construction
    # ------------------------------------------------------------------

    def _coerce_parameters(self, param_specs: dict, user_params: dict) -> dict:
        """Resolve mechanism parameter specs against user-supplied values.

        - Distribution specs (type: distribution) are taken from the mechanism
          YAML and converted to DistributionSpec objects. They are not
          user-overridable (internal biological decisions) unless the YAML
          marks the parameter ``user_overridable: true``, in which case a
          user-supplied value ([min, max] shorthand or a full mapping)
          replaces it.
        - All other param types (enum, float, bool, range, list) use the
          user-supplied value if present, otherwise the mechanism default.
        """
        result: dict[str, Any] = {}

        for name, spec in param_specs.items():
            if not isinstance(spec, dict):
                result[name] = user_params.get(name, spec)
                continue

            if spec.get("type") == "distribution":
                if spec.get("user_overridable") and name in user_params:
                    try:
                        result[name] = DistributionSpec.from_user(
                            user_params[name], spec
                        )
                    except ValueError as exc:
                        raise ValueError(f"Parameter '{name}': {exc}") from exc
                else:
                    result[name] = DistributionSpec.from_dict(spec)
            else:
                if name in user_params:
                    result[name] = user_params[name]
                elif "default" in spec:
                    result[name] = spec["default"]
                # else: required param with no default — config validator catches this

        # Pass through any user params not declared in the spec
        for name, value in user_params.items():
            if name not in result:
                result[name] = value

        return result

    def _build_output(
        self,
        output_spec: dict,
        context:     dict,
        sv_id:       str,
        haplotype:   int,
    ) -> ResolvedSV:
        """Construct the final ResolvedSV from the output specification."""
        sv_type_str = output_spec["type"]

        # Resolve all non-structural keys
        skip = {"type", "metadata", "breakpoint_a", "breakpoint_b"}
        resolved = {
            k: self._resolve_node(v, context)
            for k, v in output_spec.items()
            if k not in skip
        }
        metadata = {
            k: self._resolve_node(v, context)
            for k, v in output_spec.get("metadata", {}).items()
        }

        if sv_type_str in ("insertion", "deletion", "inversion", "duplication"):
            return ResolvedSingleLocusSV(
                id=sv_id,
                haplotype=haplotype,
                metadata=metadata,
                sv_type=SVType(sv_type_str),
                chrom=resolved.get("chrom", ""),
                position=resolved.get("position", 0),
                ref_span=resolved.get("ref_span", 0),
                sequence=resolved.get("sequence", ""),
            )

        if sv_type_str == "reciprocal_translocation":
            def _gp(spec: dict) -> GenomicPosition:
                return GenomicPosition(
                    chrom=self._resolve_node(spec["chrom"], context),
                    position=self._resolve_node(spec["position"], context),
                )
            return ResolvedTranslocation(
                id=sv_id,
                haplotype=haplotype,
                metadata=metadata,
                breakpoint_a=_gp(output_spec["breakpoint_a"]),
                breakpoint_b=_gp(output_spec["breakpoint_b"]),
                balanced=resolved.get("balanced", True),
            )

        raise ValueError(
            f"Unknown SV type in output spec: '{sv_type_str}'. "
            f"Supported: insertion, deletion, inversion, duplication, "
            f"reciprocal_translocation"
        )
