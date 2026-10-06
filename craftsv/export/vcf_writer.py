"""
VCF export — derived from craftsv_output.json.

Writes placed SVs only (status == "placed") in VCF 4.2 (default) or 4.3
format.  Failed SVs are excluded; the JSON is the authoritative record of
failures.

ALT alleles for insertions
--------------------------
When the inserted sequence is stored in the JSON (all placed SVs), the full
sequence is written as a non-symbolic ALT: REF_anchor + inserted_sequence.
The REF anchor is the reference base at POS, taken in order from:
  1. metadata ref_base_at_nick (TPRT: the base at the EN nick)
  2. the genome, when one is supplied to write_vcf() (TR expansion, random
     insertion, and any other mechanism that records no anchor)
  3. tsd_sequence[0] (older JSON), then "N" when nothing else is available
     (no genome, or an insertion at the very end of a contig).
Symbolic alleles (<INS>, <INS:ME:ALU>, …) are used only as a fallback when
no sequence is present.

ALT alleles for deletions
--------------------------
When a genome object is supplied to write_vcf(), the reference sequence is
fetched and both REF and ALT are set to real bases:
  REF = anchor_base + deleted_bases   (ref_span + 1 characters)
  ALT = anchor_base                   (1 character)
  POS = anchor position (1-based)

Without a genome the symbolic form is used: REF = "N", ALT = "<DEL>".

VCF version differences
------------------------
4.2  — symbolic fallback: <INS>
4.3  — symbolic fallback: <INS:ME:ALU> / <INS:ME:LINE1> / <INS:ME:SVA>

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
  ME_SUBFAMILY  Mobile element subfamily name (e.g. AluYa5, L1HS)
  TRUNCATED     Flag — present if element is 5'-truncated (L1/SVA only)

Coordinates
-----------
VCF uses 1-based, fully-closed coordinates.  craftSV stores 0-based
half-open (BED convention).

  Insertions:  VCF_POS = craftSV_position + 1  (point insertion site)
  Deletions:   VCF_POS = craftSV_position       (anchor = one before deletion)
               0-based deletion start == 1-based anchor (the +1 and -1 cancel)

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
    json_path:      str | Path,
    vcf_path:       str | Path,
    vcf_version:    str = "4.2",
    sample_name:    str = "SAMPLE",
    contig_lengths: dict[str, int] | None = None,
    genome=None,
) -> Path:
    """Write a sorted VCF from a craftsv_output.json file.

    Records are sorted by (contig order, POS).  When *contig_lengths* is
    provided the contig order matches the genome; otherwise contigs are sorted
    by first appearance among placed records.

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
    contig_lengths:
        Optional dict mapping chromosome name → length.  When provided,
        ``##contig=<ID=…,length=…>`` lines are written in the header (required
        by tabix) and used for sort order.
    genome:
        Optional FastaGenome (or any object with a ``fetch(chrom, start, end)``
        method returning uppercase bases).  When supplied, deletions receive
        real REF and ALT sequences instead of ``N`` / ``<DEL>``.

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

    # Determine contig order for the header and sort key.
    if contig_lengths is not None:
        contigs: list[tuple[str, int | None]] = [
            (c, contig_lengths[c]) for c in contig_lengths
        ]
    else:
        # Derive from placed records (preserving first-seen order).
        seen: dict[str, None] = {}
        for rec in placed:
            chrom = rec.get("chrom") or ""
            if chrom and chrom not in seen:
                seen[chrom] = None
            if rec.get("sv_type") == "translocation":
                for bp_key in ("breakpoint_a", "breakpoint_b"):
                    c = (rec.get(bp_key) or {}).get("chrom") or ""
                    if c and c not in seen:
                        seen[c] = None
        contigs = [(c, None) for c in seen]

    chrom_order = {c: i for i, (c, _) in enumerate(contigs)}

    # Collect and sort all variant lines.
    variant_lines: list[tuple[int, int, str]] = []  # (chrom_idx, pos, line)
    for rec in placed:
        for line in _record_to_vcf_lines(rec, vcf_version, genome=genome):
            fields = line.split("\t", 2)
            chrom  = fields[0]
            pos    = int(fields[1])
            variant_lines.append((chrom_order.get(chrom, len(chrom_order)), pos, line))
    variant_lines.sort(key=lambda t: (t[0], t[1]))

    vcf_path = Path(vcf_path)
    with open(vcf_path, "w", encoding="utf-8") as fh:
        _write_header(fh, vcf_version, sample_name, contigs)
        for _, _, line in variant_lines:
            fh.write(line + "\n")

    return vcf_path


def bgzip_and_index(vcf_path: str | Path) -> tuple[Path, Path]:
    """Compress *vcf_path* with bgzip and build a tabix index via pysam.

    Creates ``<vcf>.gz`` and ``<vcf>.gz.tbi`` alongside the plain VCF.
    Returns ``(gz_path, tbi_path)``.
    """
    import pysam

    vcf_path = Path(vcf_path)
    gz_path  = Path(str(vcf_path) + ".gz")

    pysam.tabix_compress(str(vcf_path), str(gz_path), force=True)
    pysam.tabix_index(str(gz_path), preset="vcf", force=True)

    return gz_path, gz_path.with_suffix(".gz.tbi")


# ---------------------------------------------------------------------------
# Header
# ---------------------------------------------------------------------------

def _write_header(
    fh,
    vcf_version:  str,
    sample_name:  str,
    contigs:      list[tuple[str, int | None]],
) -> None:
    date = datetime.date.today().strftime("%Y%m%d")
    fh.write(f"##fileformat=VCFv{vcf_version}\n")
    fh.write(f"##fileDate={date}\n")
    fh.write("##source=craftSV\n")
    for chrom, length in contigs:
        if length is not None:
            fh.write(f"##contig=<ID={chrom},length={length}>\n")
        else:
            fh.write(f"##contig=<ID={chrom}>\n")
    fh.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n')
    fh.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between REF and ALT alleles">\n')
    fh.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant (1-based, closed)">\n')
    fh.write('##INFO=<ID=MECHANISM,Number=1,Type=String,Description="craftSV formation mechanism">\n')
    fh.write('##INFO=<ID=TSD_SEQ,Number=1,Type=String,Description="Target site duplication sequence">\n')
    fh.write('##INFO=<ID=TSD_LEN,Number=1,Type=Integer,Description="Target site duplication length in bp">\n')
    fh.write('##INFO=<ID=POLY_A_LEN,Number=1,Type=Integer,Description="Poly-A tail length in bp">\n')
    fh.write('##INFO=<ID=EN_QUAL,Number=1,Type=Float,Description="EN cleavage site match quality [0,1]">\n')
    fh.write('##INFO=<ID=ME_SUBFAMILY,Number=1,Type=String,Description="Mobile element subfamily (e.g. AluYa5, L1HS)">\n')
    fh.write('##INFO=<ID=TRUNCATED,Number=0,Type=Flag,Description="Element is 5-prime truncated">\n')
    fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype (haplotype 1: 1|0, haplotype 2: 0|1)">\n')
    fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n")


# ---------------------------------------------------------------------------
# Record conversion
# ---------------------------------------------------------------------------

def _record_to_vcf_lines(rec: dict, vcf_version: str, *, genome=None) -> list[str]:
    sv_type = rec.get("sv_type")
    if sv_type == "translocation":
        return _translocation_lines(rec)
    if sv_type in ("insertion", "deletion", "inversion", "duplication"):
        return [_single_locus_line(rec, vcf_version, genome=genome)]
    return []


def _reference_base(genome, chrom: str, pos0: int) -> str | None:
    """Return the reference base at 0-based *pos0*, or None if it cannot be read.

    None (→ the caller's "N" fallback) covers an insertion placed at the very
    end of a contig, where no base exists at `position`.
    """
    try:
        return genome.fetch(chrom, pos0, pos0 + 1) or None
    except (ValueError, KeyError):
        return None


def _single_locus_line(rec: dict, vcf_version: str, *, genome=None) -> str:
    chrom     = rec["chrom"]
    vcf_pos   = rec["position"] + 1      # 0-based → 1-based (insertions)
    sv_type   = rec["sv_type"]
    ref_span  = rec.get("ref_span") or 0
    mtype     = rec["type"]
    meta      = rec.get("metadata") or {}
    haplotype = rec["haplotype"]
    ref       = "N"

    if sv_type == "insertion":
        seq   = rec.get("sequence") or ""
        svlen = len(seq)
        end   = vcf_pos
        if seq:
            # Use ref_base_at_nick as the VCF REF anchor.
            # For sense insertions tsd_sequence[0] equals the nick base, but
            # for antisense the TSD is upstream so tsd_sequence[0] is wrong.
            # ref_base_at_nick is always the 1-bp reference base at the nick.
            ref_base = meta.get("ref_base_at_nick")
            if not ref_base and genome is not None:
                # No recorded anchor (TR expansion, random insertion): the VCF
                # REF must still be the reference base at POS, i.e. 0-based
                # base `position`.
                ref_base = _reference_base(genome, chrom, rec["position"])
            if not ref_base:
                tsd_seq  = meta.get("tsd_sequence") or ""
                ref_base = tsd_seq[0] if tsd_seq else "N"
            ref = ref_base
            alt = ref + seq
        else:
            # No sequence stored — fall back to symbolic allele.
            alt = _insertion_alt(mtype, vcf_version)
    elif sv_type == "deletion":
        # VCF deletion anchor convention: POS is the base immediately before
        # the deletion.  0-based deletion start == 1-based anchor, so no +1.
        vcf_pos = rec["position"]
        svlen   = -ref_span
        end     = vcf_pos + ref_span
        if genome is not None and rec["position"] > 0:
            # Fetch anchor_base + deleted_bases: [position-1, position+ref_span)
            ref = genome.fetch(chrom, rec["position"] - 1, rec["position"] + ref_span)
            alt = ref[0]
        else:
            alt = "<DEL>"
    elif sv_type == "inversion":
        svlen = ref_span
        end   = vcf_pos + ref_span
        alt   = "<INV>"
    else:  # duplication
        svlen = ref_span
        end   = vcf_pos + ref_span
        alt   = "<DUP>"

    info = _build_info(sv_type, svlen, end, mtype, meta)
    gt   = _genotype(haplotype)

    return "\t".join([
        chrom, str(vcf_pos), rec["id"], ref, alt,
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


_VCF_SVTYPE: dict[str, str] = {
    "insertion":   "INS",
    "deletion":    "DEL",
    "inversion":   "INV",
    "duplication": "DUP",
}


def _build_info(sv_type: str, svlen: int, end: int, mtype: str, meta: dict) -> str:
    parts = [
        f"SVTYPE={_VCF_SVTYPE.get(sv_type, sv_type.upper())}",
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
    subfamily = meta.get("subfamily")
    if subfamily:
        parts.append(f"ME_SUBFAMILY={subfamily}")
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
