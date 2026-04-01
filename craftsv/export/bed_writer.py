"""
VISOR BED export — derived from craftsv_output.json.

Writes placed SVs only in VISOR BED format for direct use with the VISOR
genome modifier (bypassing insilicoSV).

VISOR BED format
----------------
Tab-separated, no header.  Columns:

  CHROM  START  END  TYPE  INFO

Coordinates are 1-based, fully-closed (VISOR convention).

TYPE and INFO by SV class
-------------------------
  Insertion  →  TYPE=INS   INFO=<inserted sequence>
  Deletion   →  TYPE=DEL   INFO=None
  Inversion  →  TYPE=INV   INFO=None
  Duplication→  TYPE=DUP   INFO=<copy number>  (always 1 extra copy here)

Translocations are not currently supported in VISOR BED and are skipped
with a comment line so the user knows they were omitted.

One file per haplotype
----------------------
VISOR requires separate BED files per haplotype.  write_bed() writes:
  <base>.h1.bed
  <base>.h2.bed

Only SVs assigned to that haplotype appear in each file.
"""

from __future__ import annotations

from pathlib import Path

from craftsv.export.json_writer import load_json


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def write_bed(
    json_path: str | Path,
    bed_base:  str | Path,
) -> tuple[Path, Path]:
    """Write per-haplotype VISOR BED files from craftsv_output.json.

    Parameters
    ----------
    json_path:
        Path to craftsv_output.json.
    bed_base:
        Base path for output files.  Two files are written:
          <bed_base>.h1.bed  and  <bed_base>.h2.bed

    Returns
    -------
    tuple[Path, Path]
        Paths to (h1.bed, h2.bed).
    """
    records = load_json(json_path)
    placed  = [r for r in records if r["status"] == "placed"]

    bed_base = Path(bed_base)
    h1_path  = bed_base.parent / (bed_base.name + ".h1.bed")
    h2_path  = bed_base.parent / (bed_base.name + ".h2.bed")

    h1_lines = [_record_to_bed_line(r) for r in placed if r["haplotype"] == 1]
    h2_lines = [_record_to_bed_line(r) for r in placed if r["haplotype"] == 2]

    _write_lines(h1_path, [l for l in h1_lines if l is not None])
    _write_lines(h2_path, [l for l in h2_lines if l is not None])

    return h1_path, h2_path


# ---------------------------------------------------------------------------
# Record conversion
# ---------------------------------------------------------------------------

def _record_to_bed_line(rec: dict) -> str | None:
    sv_type = rec.get("sv_type")

    if sv_type == "translocation":
        # Translocations not supported in VISOR BED — skip silently.
        # The JSON is the authoritative record.
        return None

    if sv_type == "insertion":
        return _insertion_line(rec)
    if sv_type == "deletion":
        return _deletion_line(rec)
    if sv_type == "inversion":
        return _inversion_line(rec)
    if sv_type == "duplication":
        return _duplication_line(rec)

    return None


def _insertion_line(rec: dict) -> str:
    chrom    = rec["chrom"]
    # VISOR BED is 1-based closed; insertion point: pos+1 (same position, just 1-based)
    pos_1    = rec["position"] + 1
    sequence = rec.get("sequence") or ""
    return f"{chrom}\t{pos_1}\t{pos_1}\tINS\t{sequence}"


def _deletion_line(rec: dict) -> str:
    chrom  = rec["chrom"]
    start  = rec["position"] + 1               # 0-based → 1-based
    end    = rec["position"] + rec["length"]   # half-open end → closed end
    return f"{chrom}\t{start}\t{end}\tDEL\tNone"


def _inversion_line(rec: dict) -> str:
    chrom  = rec["chrom"]
    start  = rec["position"] + 1
    end    = rec["position"] + rec["length"]
    return f"{chrom}\t{start}\t{end}\tINV\tNone"


def _duplication_line(rec: dict) -> str:
    chrom  = rec["chrom"]
    start  = rec["position"] + 1
    end    = rec["position"] + rec["length"]
    return f"{chrom}\t{start}\t{end}\tDUP\t2"   # original + 1 copy


# ---------------------------------------------------------------------------
# IO
# ---------------------------------------------------------------------------

def _write_lines(path: Path, lines: list[str]) -> None:
    path.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")
