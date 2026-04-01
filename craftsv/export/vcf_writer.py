"""
VCF export — derived from craftsv_output.json.

Writes placed SVs only (status == "placed") in VCF 4.2 (default) or 4.3
format.  Failed SVs are excluded; the JSON is the authoritative record of
failures.

VCF version differences
------------------------
4.2  — uses <INS> symbolic allele for insertions
4.3  — uses <INS:ME:ALU> / <INS:ME:LINE1> / <INS:ME:SVA> symbolic alleles
        for mobile element insertions, understood by MEI-aware tools.

Custom INFO tags
----------------
  SVTYPE        SV type (INS / DEL / INV / DUP / BND)
  SVLEN         Length of the variant (positive for INS, negative for DEL)
  END           End position (1-based, closed)
  MECHANISM     craftSV mechanism name
  TSD_SEQ       Target site duplication sequence (TPRT only)
  TSD_LEN       TSD length in bp (TPRT only)
  POLY_A_LEN    Poly-A tail length in bp (TPRT only)
  EN_QUAL       EN site match quality score in [0,1] (TPRT only)
  TRUNCATED     Flag — present if element is 5'-truncated (L1/SVA only)

Coordinates
-----------
VCF uses 1-based, fully-closed coordinates.  craftSV stores 0-based
half-open (BED convention).  Conversion: VCF_POS = craftSV_position + 1.

Genotypes
---------
Phased diploid:
  haplotype 1 → 1|0  (alt on first haplotype)
  haplotype 2 → 0|1  (alt on second haplotype)
"""

from __future__ import annotations

import datetime
from pathlib import Path

from craftsv.export.json_writer import load_json


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

_ME_FAMILY = {
    "retrotransposition_alu": "ALU",
    "retrotransposition_l1":  "LINE1",
    "retrotransposition_sva": "SVA",
}


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def write_vcf(
    json_path:   str | Path,
    vcf_path:    str | Path,
    vcf_version: str = "4.2",
    sample_name: str = "SAMPLE",
) -> Path:
    """Write a VCF from a craftsv_output.json file.

    Parameters
    ----------
    json_path:
        Path to craftsv_output.json.
    vcf_path:
        Output VCF path.
    vcf_version:
        "4.2" (default) or "4.3".
    sample_name:
        Sample column header.

    Returns
    -------
    Path
        The resolved VCF path.

    Raises
    ------
    ValueError
        If vcf_version is not "4.2" or "4.3".
    """
    if vcf_version not in ("4.2", "4.3"):
        raise ValueError(f"vcf_version must be '4.2' or '4.3', got {vcf_version!r}")

    records = load_json(json_path)
    placed  = [r for r in records if r["status"] == "placed"]

    vcf_path = Path(vcf_path)
    with open(vcf_path, "w", encoding="utf-8") as fh:
        _write_header(fh, vcf_version, sample_name)
        for rec in placed:
            lines = _record_to_vcf_lines(rec, vcf_version)
            for line in lines:
                fh.write(line + "\n")

    return vcf_path


# ---------------------------------------------------------------------------
# Header
# ---------------------------------------------------------------------------

def _write_header(fh, vcf_version: str, sample_name: str) -> None:
    date = datetime.date.today().strftime("%Y%m%d")
    fh.write(f"##fileformat=VCFv{vcf_version}\n")
    fh.write(f"##fileDate={date}\n")
    fh.write("##source=craftSV\n")
    fh.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n')
    fh.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between REF and ALT alleles">\n')
    fh.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant (1-based, closed)">\n')
    fh.write('##INFO=<ID=MECHANISM,Number=1,Type=String,Description="craftSV formation mechanism">\n')
    fh.write('##INFO=<ID=TSD_SEQ,Number=1,Type=String,Description="Target site duplication sequence">\n')
    fh.write('##INFO=<ID=TSD_LEN,Number=1,Type=Integer,Description="Target site duplication length in bp">\n')
    fh.write('##INFO=<ID=POLY_A_LEN,Number=1,Type=Integer,Description="Poly-A tail length in bp">\n')
    fh.write('##INFO=<ID=EN_QUAL,Number=1,Type=Float,Description="EN cleavage site match quality [0,1]">\n')
    fh.write('##INFO=<ID=TRUNCATED,Number=0,Type=Flag,Description="Element is 5-prime truncated">\n')
    fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype (haplotype 1: 1|0, haplotype 2: 0|1)">\n')
    fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n")


# ---------------------------------------------------------------------------
# Record conversion
# ---------------------------------------------------------------------------

def _record_to_vcf_lines(rec: dict, vcf_version: str) -> list[str]:
    sv_type = rec.get("sv_type")
    if sv_type == "translocation":
        return _translocation_lines(rec)
    if sv_type in ("insertion", "deletion", "inversion", "duplication"):
        return [_single_locus_line(rec, vcf_version)]
    return []


def _single_locus_line(rec: dict, vcf_version: str) -> str:
    chrom     = rec["chrom"]
    vcf_pos   = rec["position"] + 1      # 0-based → 1-based
    sv_type   = rec["sv_type"]
    length    = rec.get("length") or 0
    mtype     = rec["type"]
    meta      = rec.get("metadata") or {}
    haplotype = rec["haplotype"]

    if sv_type == "insertion":
        svlen = len(rec.get("sequence") or "")
        end   = vcf_pos
        alt   = _insertion_alt(mtype, vcf_version)
    elif sv_type == "deletion":
        svlen = -length
        end   = vcf_pos + length
        alt   = "<DEL>"
    elif sv_type == "inversion":
        svlen = length
        end   = vcf_pos + length
        alt   = "<INV>"
    else:  # duplication
        svlen = length
        end   = vcf_pos + length
        alt   = "<DUP>"

    info = _build_info(sv_type, svlen, end, mtype, meta)
    gt   = _genotype(haplotype)

    return "\t".join([
        chrom, str(vcf_pos), rec["id"], "N", alt,
        ".", "PASS", info, "GT", gt,
    ])


def _translocation_lines(rec: dict) -> list[str]:
    bp_a      = rec["breakpoint_a"]
    bp_b      = rec["breakpoint_b"]
    haplotype = rec["haplotype"]
    mtype     = rec["type"]

    pos_a = bp_a["position"] + 1
    pos_b = bp_b["position"] + 1

    # BND notation: N]chr:pos] means the sequence continues from chr:pos
    alt_a = f"N]{bp_b['chrom']}:{pos_b}]"
    alt_b = f"N]{bp_a['chrom']}:{pos_a}]"

    info_base = f"SVTYPE=BND;MECHANISM={mtype}"
    gt        = _genotype(haplotype)

    line_a = "\t".join([
        bp_a["chrom"], str(pos_a), rec["id"] + "a", "N", alt_a,
        ".", "PASS", info_base, "GT", gt,
    ])
    line_b = "\t".join([
        bp_b["chrom"], str(pos_b), rec["id"] + "b", "N", alt_b,
        ".", "PASS", info_base, "GT", gt,
    ])
    return [line_a, line_b]


def _insertion_alt(mtype: str, vcf_version: str) -> str:
    if vcf_version == "4.3" and mtype in _ME_FAMILY:
        return f"<INS:ME:{_ME_FAMILY[mtype]}>"
    return "<INS>"


def _build_info(sv_type: str, svlen: int, end: int, mtype: str, meta: dict) -> str:
    parts = [
        f"SVTYPE={sv_type.upper()}",
        f"SVLEN={svlen}",
        f"END={end}",
        f"MECHANISM={mtype}",
    ]
    if "tsd_sequence" in meta and meta["tsd_sequence"]:
        parts.append(f"TSD_SEQ={meta['tsd_sequence']}")
    if "tsd_length" in meta and meta["tsd_length"] is not None:
        parts.append(f"TSD_LEN={meta['tsd_length']}")
    if "poly_a_length" in meta and meta["poly_a_length"] is not None:
        parts.append(f"POLY_A_LEN={meta['poly_a_length']}")
    if "en_site_quality" in meta and meta["en_site_quality"] is not None:
        parts.append(f"EN_QUAL={float(meta['en_site_quality']):.4f}")
    if meta.get("truncation") is True:
        parts.append("TRUNCATED")
    return ";".join(parts)


def _genotype(haplotype: int) -> str:
    """Return phased genotype string.

    haplotype 1 → 1|0  (alt on first haplotype)
    haplotype 2 → 0|1  (alt on second haplotype)
    """
    if haplotype == 1:
        return "1|0"
    return "0|1"
