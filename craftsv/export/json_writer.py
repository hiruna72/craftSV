"""
JSON export — primary source of truth.

Writes craftsv_output.json containing every planned SV, whether placed or
failed.  Nothing is silently dropped.  All other export formats (VCF, BED)
are derived from this file.

Schema per record
-----------------
{
  "id":        "craftSV.TPRT.INS.001",
  "status":    "placed" | "failed",
  "type":      "retrotransposition_alu",
  "haplotype": 1,

  // populated for placed SVs; null for failed
  "sv_type":   "insertion" | "deletion" | "inversion" | "duplication" | "translocation",
  "chrom":     "chr1",
  "position":  50,
  "ref_span":  0,
  "sequence":  "TTTTAA...TTTTAA",

  // translocation-specific (null for single-locus SVs)
  "breakpoint_a": {"chrom": "chr1", "position": 1000},
  "breakpoint_b": {"chrom": "chr2", "position": 2000},
  "balanced":     true,

  "metadata": { ... },

  // null for placed SVs
  "failure": {
    "reason":           "candidates_exhausted",
    "candidates_tried": 12
  }
}
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from craftsv.models.resolved_sv import ResolvedSingleLocusSV, ResolvedTranslocation
from craftsv.placement.coordinator import FailedPlacement, PlacedRecord, PlacementResult


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def write_json(result: PlacementResult, path: str | Path) -> Path:
    """Serialise a PlacementResult to craftsv_output.json.

    Parameters
    ----------
    result:
        Output of place_svs().
    path:
        Output file path.  Parent directory must already exist.

    Returns
    -------
    Path
        The resolved output path.
    """
    path = Path(path)
    records = (
        [_placed_record(p) for p in result.placed]
        + [_failed_record(f) for f in result.failed]
    )
    records.sort(key=lambda r: r["id"])

    path.write_text(
        json.dumps({"svs": records}, indent=2) + "\n",
        encoding="utf-8",
    )
    return path


def load_json(path: str | Path) -> list[dict]:
    """Load SV records from a craftsv_output.json file.

    Returns the ``svs`` array as a list of dicts.
    """
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    return data["svs"]


# ---------------------------------------------------------------------------
# Record builders
# ---------------------------------------------------------------------------

def _placed_record(p: PlacedRecord) -> dict[str, Any]:
    resolved = p.resolved
    base: dict[str, Any] = {
        "id":        resolved.id,
        "status":    "placed",
        "type":      p.entry.type.value,
        "haplotype": resolved.haplotype,
        "metadata":  _serialise_metadata(resolved.metadata),
        "failure":   None,
    }

    if isinstance(resolved, ResolvedSingleLocusSV):
        base.update({
            "sv_type":      resolved.sv_type.value,
            "chrom":        resolved.chrom,
            "position":     resolved.position,
            "ref_span":     resolved.ref_span,
            "sequence":     resolved.sequence,
            "breakpoint_a": None,
            "breakpoint_b": None,
            "balanced":     None,
        })
    elif isinstance(resolved, ResolvedTranslocation):
        base.update({
            "sv_type":  "translocation",
            "chrom":    None,
            "position": None,
            "ref_span": None,
            "sequence": None,
            "breakpoint_a": {
                "chrom":    resolved.breakpoint_a.chrom,
                "position": resolved.breakpoint_a.position,
            } if resolved.breakpoint_a else None,
            "breakpoint_b": {
                "chrom":    resolved.breakpoint_b.chrom,
                "position": resolved.breakpoint_b.position,
            } if resolved.breakpoint_b else None,
            "balanced": resolved.balanced,
        })

    return base


def _failed_record(f: FailedPlacement) -> dict[str, Any]:
    return {
        "id":           f.entry.id,
        "status":       "failed",
        "type":         f.entry.type.value,
        "haplotype":    f.entry.haplotype,
        "sv_type":      None,
        "chrom":        None,
        "position":     None,
        "length":       None,
        "sequence":     None,
        "breakpoint_a": None,
        "breakpoint_b": None,
        "balanced":     None,
        "metadata":     {},
        "failure": {
            "reason":           f.reason,
            "candidates_tried": f.candidates_tried,
        },
    }


def _serialise_metadata(metadata: dict) -> dict:
    """Convert metadata values to JSON-serialisable types."""
    result = {}
    for k, v in metadata.items():
        if isinstance(v, (bool, int, float, str)) or v is None:
            result[k] = v
        else:
            result[k] = str(v)
    return result
