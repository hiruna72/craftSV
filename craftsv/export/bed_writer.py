"""
VISOR BED export — derived from craftsv_output.json.

Writes placed SVs only in VISOR BED format for direct use with VISOR HACK
(bypassing insilicoSV).

VISOR BED format
----------------
Tab-separated, no header.  Six columns:

  CHROM  START  END  TYPE  INFO  NTI_LEN

Coordinates are 1-based, fully-closed (VISOR convention).

Column 6 (NTI_LEN) is the length of random non-template sequence to insert
at the start breakpoint.  craftSV always writes 0 (no NTI added).

TYPE and INFO by SV class
-------------------------
  Insertion    →  TYPE=insertion          INFO=<inserted sequence>
  Deletion     →  TYPE=deletion           INFO=None
  Inversion    →  TYPE=inversion          INFO=None
  Duplication  →  TYPE=tandem duplication INFO=<copy number>  (always 2 here)

Translocations are not currently supported in VISOR BED and are skipped.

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
    json_path:      str | Path,
    bed_base:       str | Path,
    contig_order:   list[str] | None = None,
) -> tuple[Path, Path]:
    """Write per-haplotype VISOR BED files from craftsv_output.json.

    Records are sorted by (contig order, START) within each haplotype file.
    When *contig_order* is provided it defines the chromosome sort order;
    otherwise chromosomes are sorted by first appearance among placed records.

    Parameters
    ----------
    json_path:
        Path to craftsv_output.json.
    bed_base:
        Base path for output files.  Two files are written:
          <bed_base>.h1.bed  and  <bed_base>.h2.bed
    contig_order:
        Optional list of chromosome names in desired sort order.

    Returns
    -------
    tuple[Path, Path]
        Paths to (h1.bed, h2.bed).
    """
    records = load_json(json_path)
    placed  = [r for r in records if r["status"] == "placed"]

    # Build chrom → sort-index map.
    if contig_order is not None:
        chrom_idx = {c: i for i, c in enumerate(contig_order)}
    else:
        seen: dict[str, int] = {}
        for r in placed:
            c = r.get("chrom") or ""
            if c and c not in seen:
                seen[c] = len(seen)
        chrom_idx = seen

    bed_base = Path(bed_base)
    h1_path  = bed_base.parent / (bed_base.name + ".h1.bed")
    h2_path  = bed_base.parent / (bed_base.name + ".h2.bed")

    h1_lines = _sorted_lines([r for r in placed if r["haplotype"] == 1], chrom_idx)
    h2_lines = _sorted_lines([r for r in placed if r["haplotype"] == 2], chrom_idx)

    _write_lines(h1_path, h1_lines)
    _write_lines(h2_path, h2_lines)

    return h1_path, h2_path


def _sorted_lines(records: list[dict], chrom_idx: dict[str, int]) -> list[str]:
    """Convert records to BED lines and sort by (chrom order, start)."""
    lines: list[tuple[int, int, str]] = []
    fallback = len(chrom_idx)
    for rec in records:
        line = _record_to_bed_line(rec)
        if line is None:
            continue
        chrom = rec.get("chrom") or ""
        start = rec.get("position", 0) + 1   # 1-based
        lines.append((chrom_idx.get(chrom, fallback), start, line))
    lines.sort(key=lambda t: (t[0], t[1]))
    return [line for _, _, line in lines]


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
    return f"{chrom}\t{pos_1}\t{pos_1}\tinsertion\t{sequence}\t0"


def _deletion_line(rec: dict) -> str:
    chrom  = rec["chrom"]
    start  = rec["position"] + 1               # 0-based → 1-based
    end    = rec["position"] + rec["ref_span"]   # half-open end → closed end
    return f"{chrom}\t{start}\t{end}\tdeletion\tNone\t0"


def _inversion_line(rec: dict) -> str:
    chrom  = rec["chrom"]
    start  = rec["position"] + 1
    end    = rec["position"] + rec["ref_span"]
    return f"{chrom}\t{start}\t{end}\tinversion\tNone\t0"


def _duplication_line(rec: dict) -> str:
    chrom  = rec["chrom"]
    start  = rec["position"] + 1
    end    = rec["position"] + rec["ref_span"]
    return f"{chrom}\t{start}\t{end}\ttandem duplication\t2\t0"


# ---------------------------------------------------------------------------
# IO
# ---------------------------------------------------------------------------

def _write_lines(path: Path, lines: list[str]) -> None:
    path.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")
