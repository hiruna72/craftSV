"""
craftSV configuration schema — Pydantic v2 models.

The config has two modes that share the same internal representation:

  Simple mode
  -----------
  Each SV class is specified once with a count. The parser expands
  these into explicit entries, assigning stable IDs.

      svs:
        - type: retrotransposition_alu
          count: 80
          haplotype: random
          subfamily: AluYa5

  Explicit entries mode
  ---------------------
  Each SV is fully specified with a pre-assigned ID. Machine-generated
  (by `craftsv expand`) or hand-written.

      svs:
        - id: craftSV.TPRT.INS.001
          type: retrotransposition_alu
          haplotype: 1
          subfamily: AluYa5

Both modes share the same top-level structure — only the SV list differs.
After parsing, all entries are in explicit form (SimpleEntry → list of
ExplicitEntry).
"""

from __future__ import annotations

from enum import Enum
from pathlib import Path
from typing import Any, Union

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from craftsv.genome.loader import GenomeBuild


# ---------------------------------------------------------------------------
# Enumerations
# ---------------------------------------------------------------------------

class OnCapacityExceeded(str, Enum):
    REDUCE  = "reduce"   # place as many as fit; log reduction
    RELAX   = "relax"    # widen candidate search (e.g. raise degeneracy)
    DEGRADE = "degrade"  # fall back to a simpler mechanism
    FAIL    = "fail"     # raise an error immediately


class HaplotypeSpec(str, Enum):
    ONE    = "1"
    TWO    = "2"
    RANDOM = "random"


# Known mechanism types — must match the YAML definition filenames under
# craftsv/mechanisms/definitions/.
class MechanismType(str, Enum):
    RETROTRANSPOSITION_ALU  = "retrotransposition_alu"
    RETROTRANSPOSITION_L1   = "retrotransposition_l1"
    RETROTRANSPOSITION_SVA  = "retrotransposition_sva"
    NAHR_DELETION           = "nahr_deletion"
    NAHR_INVERSION          = "nahr_inversion"
    NAHR_DUPLICATION        = "nahr_duplication"
    NAHR_TRANSLOCATION      = "nahr_translocation"
    TANDEM_REPEAT_EXPANSION   = "tandem_repeat_expansion"
    TANDEM_REPEAT_CONTRACTION = "tandem_repeat_contraction"
    RANDOM_INSERTION          = "random_insertion"
    RANDOM_DELETION           = "random_deletion"


# ---------------------------------------------------------------------------
# Genome block
# ---------------------------------------------------------------------------

class GenomeConfig(BaseModel):
    model_config = ConfigDict(frozen=True)

    path:      Path
    build:     GenomeBuild = GenomeBuild.UNKNOWN
    index_dir: Path

    @field_validator("path")
    @classmethod
    def path_must_exist(cls, v: Path) -> Path:
        if not v.exists():
            raise ValueError(f"genome.path does not exist: {v}")
        return v


# ---------------------------------------------------------------------------
# SV entries
# ---------------------------------------------------------------------------

class SimpleEntry(BaseModel):
    """A single SV class specification in simple mode.

    The parser expands this into `count` ExplicitEntry objects.
    """
    model_config = ConfigDict(frozen=True)

    type:      MechanismType
    count:     int = Field(ge=1)
    haplotype: HaplotypeSpec = HaplotypeSpec.RANDOM

    # Mechanism-specific parameters — passed through to the mechanism executor.
    # Validated against the mechanism YAML in ConfigValidator.
    params:    dict[str, Any] = Field(default_factory=dict)

    @field_validator("haplotype", mode="before")
    @classmethod
    def haplotype_accepts_int(cls, v: Any) -> Any:
        """YAML `haplotype: 1` parses as an int; accept it as '1' (and 2 as '2')."""
        if isinstance(v, int) and not isinstance(v, bool) and v in (1, 2):
            return str(v)
        return v

    @model_validator(mode="before")
    @classmethod
    def collect_extra_as_params(cls, data: Any) -> Any:
        """Any key that is not a SimpleEntry field is treated as a mechanism
        parameter and moved into `params`. This lets users write:

            - type: retrotransposition_alu
              count: 80
              subfamily: AluYa5   ← mechanism param, not a schema field

        rather than the more verbose:

            - type: retrotransposition_alu
              count: 80
              params:
                subfamily: AluYa5
        """
        if not isinstance(data, dict):
            return data
        known = {"type", "count", "haplotype", "params"}
        extra = {k: v for k, v in data.items() if k not in known}
        params = dict(data.get("params") or {})
        params.update(extra)
        cleaned = {k: v for k, v in data.items() if k in known}
        cleaned["params"] = params
        return cleaned


class ExplicitEntry(BaseModel):
    """A single fully-specified SV entry with a stable ID.

    Produced by the parser after expanding SimpleEntry objects, or written
    directly in explicit entries mode (e.g. by `craftsv expand`).
    """
    model_config = ConfigDict(frozen=True)

    id:        str            # craftSV.TPRT.INS.001
    type:      MechanismType
    haplotype: int            # 1 or 2 — random resolved at expansion time
    params:    dict[str, Any] = Field(default_factory=dict)

    @field_validator("haplotype")
    @classmethod
    def haplotype_must_be_1_or_2(cls, v: int) -> int:
        if v not in (1, 2):
            raise ValueError(f"haplotype must be 1 or 2, got {v}")
        return v

    @field_validator("id")
    @classmethod
    def id_format(cls, v: str) -> str:
        parts = v.split(".")
        if len(parts) != 4 or parts[0] != "craftSV":
            raise ValueError(
                f"SV id must follow craftSV.<MECHANISM>.<SVTYPE>.<NUMBER>, got {v!r}"
            )
        return v

    @model_validator(mode="before")
    @classmethod
    def collect_extra_as_params(cls, data: Any) -> Any:
        """Same flat-params convenience as SimpleEntry."""
        if not isinstance(data, dict):
            return data
        known = {"id", "type", "haplotype", "params"}
        extra = {k: v for k, v in data.items() if k not in known}
        params = dict(data.get("params") or {})
        params.update(extra)
        cleaned = {k: v for k, v in data.items() if k in known}
        cleaned["params"] = params
        return cleaned


# ---------------------------------------------------------------------------
# Top-level config
# ---------------------------------------------------------------------------

class CraftSVConfig(BaseModel):
    """Top-level configuration model — validated immediately after YAML load."""
    model_config = ConfigDict(frozen=True)

    genome:               GenomeConfig
    output_dir:           Path
    seed:                 int = 42
    on_capacity_exceeded: OnCapacityExceeded = OnCapacityExceeded.REDUCE
    min_sv_distance:      int = Field(default=10_000, ge=0)  # bp between any two SVs on same haplotype

    # Path to a directory containing element consensus FASTA files
    # (e.g. SINE_Alu.fa, LINE_L1.fa). Required for mechanisms that use
    # load_consensus. Point to craftsv/data/element_db/ to use the built-in.
    element_db: Path | None = None

    # Restrict SV placement to these chromosomes only. When set, candidate
    # sites on all other chromosomes are excluded before feasibility assessment
    # and placement. Names must match the FASTA sequence headers exactly
    # (e.g. "chr1", "chrX"). None means genome-wide placement (default).
    allowed_chromosomes: list[str] | None = None

    # Minimum EN site quality score for TPRT placement [0.0, 1.0].
    # Score = 1 - mismatches/6: perfect TTTTAA = 1.0, one mismatch ≈ 0.833,
    # two mismatches ≈ 0.667. None means no quality filter (default).
    min_en_site_quality: float | None = Field(default=None, ge=0.0, le=1.0)

    # BED file of genomic regions to restrict TPRT EN site selection to.
    # Only EN sites whose position falls within one of these intervals are
    # used for feasibility and placement. Intervals are 0-based half-open
    # (standard BED). Combines with allowed_chromosomes and
    # min_en_site_quality via AND logic. None means no region filter.
    allowed_regions_bed: Path | None = None

    # Slim TR catalog TSV produced by tests/scripts/prepare_tr_catalog.py.
    # Required when using tandem_repeat_expansion or tandem_repeat_contraction.
    # The full CHM13 catalog parses in ~5 s; no binary cache is needed.
    repeat_loci_catalog: Path | None = None

    # BED file of regions that random_insertion / random_deletion sample
    # positions from (intervals weighted by length; 0-based half-open).
    # Applies to ALL random_* entries in the run. None means whole-genome
    # sampling (restricted by allowed_chromosomes). Independent of
    # allowed_regions_bed (EN sites) and repeat_loci_catalog (TR loci).
    random_regions_bed: Path | None = None

    @field_validator("element_db")
    @classmethod
    def element_db_must_exist(cls, v: Path | None) -> Path | None:
        if v is not None and not v.exists():
            raise ValueError(f"element_db path does not exist: {v}")
        return v

    @field_validator("allowed_regions_bed")
    @classmethod
    def allowed_regions_bed_must_exist(cls, v: Path | None) -> Path | None:
        if v is not None and not v.exists():
            raise ValueError(f"allowed_regions_bed path does not exist: {v}")
        return v

    @field_validator("random_regions_bed")
    @classmethod
    def random_regions_bed_must_exist(cls, v: Path | None) -> Path | None:
        if v is not None and not v.exists():
            raise ValueError(f"random_regions_bed path does not exist: {v}")
        return v

    @field_validator("repeat_loci_catalog")
    @classmethod
    def repeat_loci_catalog_must_exist(cls, v: Path | None) -> Path | None:
        if v is not None and not v.exists():
            raise ValueError(f"repeat_loci_catalog path does not exist: {v}")
        return v

    # Mixed list: simple and/or explicit entries.
    svs: list[Union[SimpleEntry, ExplicitEntry]] = Field(default_factory=list)

    @field_validator("svs", mode="before")
    @classmethod
    def discriminate_sv_entries(cls, raw: Any) -> list:
        """Route each SV dict to SimpleEntry or ExplicitEntry based on whether
        an 'id' key is present.  Pydantic's Union without a discriminator would
        try SimpleEntry first and swallow ExplicitEntry-specific errors.
        """
        if not isinstance(raw, list):
            return raw
        result = []
        for item in raw:
            if not isinstance(item, dict):
                result.append(item)
            elif "id" in item:
                result.append(ExplicitEntry(**item) if not isinstance(item, ExplicitEntry) else item)
            else:
                result.append(SimpleEntry(**item) if not isinstance(item, SimpleEntry) else item)
        return result

    @model_validator(mode="after")
    def repeat_loci_catalog_required_for_tr(self) -> "CraftSVConfig":
        _tr = {
            MechanismType.TANDEM_REPEAT_EXPANSION,
            MechanismType.TANDEM_REPEAT_CONTRACTION,
        }
        needs_catalog = any(e.type in _tr for e in self.svs)
        if needs_catalog and self.repeat_loci_catalog is None:
            raise ValueError(
                "repeat_loci_catalog is required when using tandem repeat mechanisms "
                "(tandem_repeat_expansion / tandem_repeat_contraction). "
                "Generate it with: python tests/scripts/prepare_tr_catalog.py input.bed output.tsv"
            )
        return self

    @model_validator(mode="after")
    def element_db_required_for_tprt(self) -> "CraftSVConfig":
        _tprt = {
            MechanismType.RETROTRANSPOSITION_ALU,
            MechanismType.RETROTRANSPOSITION_L1,
            MechanismType.RETROTRANSPOSITION_SVA,
        }
        needs_db = any(e.type in _tprt for e in self.svs)
        if needs_db and self.element_db is None:
            raise ValueError(
                "element_db is required when using TPRT mechanisms "
                "(retrotransposition_alu / retrotransposition_l1 / retrotransposition_sva). "
                "Set element_db: craftsv/data/element_db to use the built-in database."
            )
        return self

    @model_validator(mode="after")
    def no_duplicate_explicit_ids(self) -> "CraftSVConfig":
        ids = [e.id for e in self.svs if isinstance(e, ExplicitEntry)]
        seen: set[str] = set()
        for sv_id in ids:
            if sv_id in seen:
                raise ValueError(f"Duplicate SV id: {sv_id!r}")
            seen.add(sv_id)
        return self

    @model_validator(mode="after")
    def svs_not_empty(self) -> "CraftSVConfig":
        if not self.svs:
            raise ValueError("'svs' must contain at least one entry")
        return self
