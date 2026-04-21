"""
Stochastic sampling primitives used by the mechanism engine.

All functions accept a seeded ``random.Random`` instance so that runs
are fully reproducible when the same seed is provided in the config.

Three operations are defined here:

    sample_integer   — draw an int from a parametric distribution
    sample_float     — draw a float from a parametric distribution
    conditional      — probabilistic True/False branch selection

Distribution families supported (matching the mechanism YAML spec):

    uniform      requires: min, max
    normal       requires: mean, sd   optional: min, max  (used for clamping)
    exponential  requires: mean       optional: max       (used for clamping)
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass, field
from typing import Literal, Optional


# ---------------------------------------------------------------------------
# Distribution specification
# ---------------------------------------------------------------------------

@dataclass
class DistributionSpec:
    """
    Mirrors the ``distribution`` block in mechanism YAML files, e.g.:

        poly_a_length:
          type: distribution
          family: normal
          mean: 25
          sd: 8
          min: 10
          max: 80

    All numeric fields are stored as float internally; ``sample_integer``
    converts the final draw to int.
    """
    family: Literal["uniform", "normal", "exponential"]
    mean:   Optional[float] = None
    sd:     Optional[float] = None
    min:    Optional[float] = None
    max:    Optional[float] = None

    def __post_init__(self) -> None:
        self._validate()

    def _validate(self) -> None:
        if self.family == "uniform":
            if self.min is None or self.max is None:
                raise ValueError("uniform distribution requires both min and max")
            if self.min > self.max:
                raise ValueError(
                    f"uniform distribution: min ({self.min}) > max ({self.max})"
                )

        elif self.family == "normal":
            if self.mean is None or self.sd is None:
                raise ValueError("normal distribution requires mean and sd")
            if self.sd < 0:
                raise ValueError(f"normal distribution: sd must be >= 0, got {self.sd}")
            if self.min is not None and self.max is not None and self.min > self.max:
                raise ValueError(
                    f"normal distribution: min ({self.min}) > max ({self.max})"
                )

        elif self.family == "exponential":
            if self.mean is None:
                raise ValueError("exponential distribution requires mean")
            if self.mean <= 0:
                raise ValueError(
                    f"exponential distribution: mean must be > 0, got {self.mean}"
                )

    @classmethod
    def from_dict(cls, d: dict) -> DistributionSpec:
        """Construct from a raw dict (e.g. deserialized from mechanism YAML)."""
        return cls(
            family=d["family"],
            mean=d.get("mean"),
            sd=d.get("sd"),
            min=d.get("min"),
            max=d.get("max"),
        )


# ---------------------------------------------------------------------------
# Sampling helpers
# ---------------------------------------------------------------------------

def _draw_float(spec: DistributionSpec, rng: random.Random) -> float:
    """Draw an unclamped float sample from the given distribution."""
    if spec.family == "uniform":
        return rng.uniform(spec.min, spec.max)  # type: ignore[arg-type]

    if spec.family == "normal":
        return rng.gauss(spec.mean, spec.sd)    # type: ignore[arg-type]

    if spec.family == "exponential":
        # random.expovariate takes rate = 1/mean
        return rng.expovariate(1.0 / spec.mean) # type: ignore[arg-type]

    raise ValueError(f"Unknown distribution family: {spec.family!r}")


def _clamp(value: float, lo: Optional[float], hi: Optional[float]) -> float:
    if lo is not None:
        value = max(value, lo)
    if hi is not None:
        value = min(value, hi)
    return value


# ---------------------------------------------------------------------------
# Public primitives
# ---------------------------------------------------------------------------

def sample_float(spec: DistributionSpec, rng: random.Random) -> float:
    """Draw a float from ``spec``, clamped to [min, max] if bounds are set.

    Used for continuous parameters such as homology thresholds.

    >>> import random; rng = random.Random(42)
    >>> spec = DistributionSpec(family="uniform", min=0.0, max=1.0)
    >>> 0.0 <= sample_float(spec, rng) <= 1.0
    True
    """
    raw = _draw_float(spec, rng)
    return _clamp(raw, spec.min if spec.family != "uniform" else None,
                       spec.max if spec.family != "uniform" else None)


def sample_integer(spec: DistributionSpec, rng: random.Random) -> int:
    """Draw an integer from ``spec``, clamped to [min, max] if bounds are set.

    For uniform distributions ``min`` and ``max`` are inclusive endpoints and
    the draw is exact (no float rounding). For normal and exponential the
    float sample is rounded to the nearest integer, then clamped.

    Examples from the mechanism YAML:

        tsd_length:   uniform, min=7,  max=20        → integer in [7, 20]
        poly_a_length: normal, mean=25, sd=8, min=10, max=80
        truncation_length: exponential, mean=900

    >>> import random; rng = random.Random(0)
    >>> spec = DistributionSpec(family="uniform", min=7, max=20)
    >>> 7 <= sample_integer(spec, rng) <= 20
    True
    """
    if spec.family == "uniform":
        # randint is inclusive on both ends
        return rng.randint(int(spec.min), int(spec.max))  # type: ignore[arg-type]

    raw = _draw_float(spec, rng)
    clamped = _clamp(raw, spec.min, spec.max)
    return int(round(clamped))


def sample_uniform(min: float, max: float, rng: random.Random) -> float:
    """Draw a float uniformly from [min, max].

    Unlike sample_float (which requires a pre-built DistributionSpec), this
    function accepts the bounds directly — allowing them to be resolved at
    runtime from mechanism context (e.g. min=${target_locus.ref_copies}).

    Used in tandem_repeat_expansion and tandem_repeat_contraction to sample
    new_copies from the locus-specific population range.

    >>> import random; rng = random.Random(42)
    >>> 1.0 <= sample_uniform(1.0, 5.0, rng) <= 5.0
    True
    """
    lo, hi = float(min), float(max)
    if lo > hi:
        raise ValueError(f"sample_uniform: min ({lo}) > max ({hi})")
    return rng.uniform(lo, hi)


def conditional(probability: float, rng: random.Random) -> bool:
    """Return True with the given ``probability``, False otherwise.

    The mechanism executor calls this to decide which branch of a
    ``conditional`` YAML step to execute (e.g. whether an L1 insertion
    is full-length or truncated).

    ``probability`` must be in [0, 1].

    >>> import random; rng = random.Random(1)
    >>> conditional(0.0, rng)
    False
    >>> conditional(1.0, rng)
    True
    """
    if not 0.0 <= probability <= 1.0:
        raise ValueError(f"probability must be in [0, 1], got {probability}")
    return rng.random() < probability
