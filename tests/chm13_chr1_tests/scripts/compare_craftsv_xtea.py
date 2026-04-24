#!/usr/bin/env python3
"""
craftSV vs xTEA comparison script.
Matches inserted SVs by position and compares structural hallmarks.

Usage:
    python compare_craftsv_xtea.py \
        --craftsv craftsv_output.json \
        --xtea classified_results.txt.Combined.txt \
        --wiggle 50 \
        --out comparison_report.tsv
"""

import json
import csv
import argparse
import re


# ── Constants ─────────────────────────────────────────────────────────────────

# Maps craftSV subfamily prefix → expected xTEA te_type string.
# xTEA uses family-level labels, not subfamily.
SUBFAMILY_PREFIX_TO_XTEA = {
    "SVA": "SVA",    # SVA_A–F  → SVA
    "ALU": "ALU",    # AluYa5, AluYb8, etc. → ALU
    "L1":  "LINE1",  # L1HS, L1PA3, etc. → LINE1
}


def expected_xtea_type(craftsv_subfamily):
    """Return the expected xTEA te_type for a craftSV subfamily name."""
    upper = craftsv_subfamily.upper()
    for prefix, xtea_type in SUBFAMILY_PREFIX_TO_XTEA.items():
        if upper.startswith(prefix):
            return xtea_type
    return None


# ── Helpers ───────────────────────────────────────────────────────────────────

def parse_cns_range(col5):
    """
    Parse xTEA col5: 'start:end:strand' within the TE consensus.
    Returns (cns_start, cns_end, cns_strand, cns_length, coverage_fraction).
    cns_length = end - start (bases of consensus recovered).
    coverage_fraction = cns_length / end  (approximation using end as proxy
    for full consensus length, since xTEA reports 0-based coordinates into a
    fixed-length consensus).
    Returns all None if parsing fails.
    """
    if not col5 or col5.strip().lower() in ("none", ".", ""):
        return None, None, None, None, None
    m = re.match(r'(\d+):(\d+):([+\-])', col5.strip())
    if not m:
        return None, None, None, None, None
    start, end, strand = int(m.group(1)), int(m.group(2)), m.group(3)
    cns_len = end - start
    cov_frac = cns_len / end if end > 0 else None
    return start, end, strand, cns_len, cov_frac


def extract_poly_a_from_seq(seq):
    """
    Detect poly-A (sense) or poly-T (antisense) run length from assembled seq.
    Returns (length, tail_type).
    """
    seq = seq.upper()
    trailing_a = re.search(r'A+$', seq)
    leading_t  = re.search(r'^T+', seq)
    len_a = len(trailing_a.group()) if trailing_a else 0
    len_t = len(leading_t.group())  if leading_t  else 0
    if len_a >= len_t:
        return len_a, 'poly-A (sense)'
    else:
        return len_t, 'poly-T (antisense)'


def match_position(craftsv_pos, xtea_pos, wiggle):
    return abs(craftsv_pos - xtea_pos) <= wiggle


# ── Loaders ───────────────────────────────────────────────────────────────────

def load_craftsv(path):
    with open(path) as f:
        data = json.load(f)
    placed = [sv for sv in data["svs"] if sv["status"] == "placed"]
    failed = [sv for sv in data["svs"] if sv["status"] != "placed"]
    return placed, failed


def load_xtea(path, te_type_filter=None):
    """
    Load xTEA Combined.txt (tab-separated, no header).
    Columns: chrom, pos, te_type, structure_type, cns_range, region2, tsd,
             transd1, transd2, ins_seq, transd_seq, ?, polya_flag

    te_type_filter: if given (e.g. "SVA", "ALU", "LINE1"), only rows whose
    te_type matches (case-insensitive) are returned.  Use this when the
    Combined.txt contains multiple TE families (e.g. from a -y 7 run) but
    the craftSV JSON contains only one family, to avoid inflating FP counts.
    """
    rows = []
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 13:
                parts += [''] * (13 - len(parts))
            te_type = parts[2]
            if te_type_filter and te_type.upper() != te_type_filter.upper():
                continue
            rows.append({
                "chrom":          parts[0],
                "pos":            int(parts[1]),
                "te_type":        te_type,
                "structure_type": parts[3],
                "cns_range":      parts[4],
                "tsd":            parts[6],   # None when xTEA could not detect TSD
                "transduct1":     parts[7],
                "transduct2":     parts[8],
                "ins_seq":        parts[9],
                "polya_flag":     parts[12],
            })
    return rows


# ── Main comparison ───────────────────────────────────────────────────────────

def run_comparison(craftsv_path, xtea_path, wiggle, out_path, te_type_filter=None):
    craftsv_svs, failed_svs = load_craftsv(craftsv_path)
    xtea_rows = load_xtea(xtea_path, te_type_filter)

    print(f"craftSV: {len(craftsv_svs)} placed, {len(failed_svs)} failed")
    print(f"xTEA:    {len(xtea_rows)} calls")
    print()

    results      = []
    matched_xtea = set()

    for sv in craftsv_svs:
        chrom           = sv["chrom"]
        pos             = sv["position"]
        meta            = sv["metadata"]
        sv_id           = sv["id"]
        hap             = sv["haplotype"]
        orientation     = meta.get("orientation", "unknown")
        craftsv_poly_a  = meta.get("poly_a_length", 0)
        craftsv_subfam  = meta.get("subfamily", "")
        craftsv_trunc   = meta.get("truncation", None)
        craftsv_ret_len = meta.get("truncated_length", None)
        craftsv_full    = meta.get("full_length", None)
        craftsv_ret_frac = (
            craftsv_ret_len / craftsv_full
            if craftsv_trunc and craftsv_full and craftsv_full > 0
            else 1.0
        )

        match = None
        for i, row in enumerate(xtea_rows):
            if i in matched_xtea:
                continue
            if row["chrom"] != chrom:
                continue
            if match_position(pos, row["pos"], wiggle):
                match = (i, row)
                break

        rec = {
            "craftsv_id":          sv_id,
            "haplotype":           hap,
            "orientation":         orientation,
            "chrom":               chrom,
            "craftsv_pos":         pos,
            "xtea_pos":            None,
            "pos_offset":          None,
            "matched":             match is not None,
            "craftsv_subfamily":   craftsv_subfam,
            "xtea_te_type":        None,
            "type_match":          None,
            "craftsv_truncated":   craftsv_trunc,
            "craftsv_ret_frac":    round(craftsv_ret_frac, 3),
            "xtea_cns_start":      None,
            "xtea_cns_end":        None,
            "xtea_cns_strand":     None,
            "xtea_cns_len":        None,
            "xtea_cov_frac":       None,
            "craftsv_poly_a":      craftsv_poly_a,
            "xtea_tsd":            None,
            "xtea_tsd_detected":   None,
            "xtea_structure_type": None,
            "xtea_polya_flag":     None,
            "xtea_polya_len":      None,
            "polya_detected":      None,
            "xtea_transduction":   None,
        }

        if match is not None:
            idx, row = match
            matched_xtea.add(idx)

            cns_start, cns_end, cns_strand, cns_len, cov_frac = \
                parse_cns_range(row["cns_range"])
            xtea_polya_flag = row["polya_flag"].strip()
            xtea_polya_len, _ = extract_poly_a_from_seq(row["ins_seq"])
            exp_type = expected_xtea_type(craftsv_subfam)
            type_ok  = (exp_type is not None and
                        row["te_type"].upper() == exp_type)

            rec.update({
                "xtea_pos":        row["pos"],
                "pos_offset":      abs(pos - row["pos"]),
                "xtea_te_type":    row["te_type"],
                "type_match":      type_ok,
                "xtea_cns_start":  cns_start,
                "xtea_cns_end":    cns_end,
                "xtea_cns_strand": cns_strand,
                "xtea_cns_len":    cns_len,
                "xtea_cov_frac":   round(cov_frac, 3) if cov_frac is not None else None,
                "xtea_tsd":            row["tsd"] if row["tsd"] not in ("None", "", None) else None,
                "xtea_tsd_detected":   row["tsd"] not in ("None", "", None),
                "xtea_structure_type": row["structure_type"],
                "xtea_polya_flag":     xtea_polya_flag,
                "xtea_polya_len":      xtea_polya_len,
                "polya_detected":      (xtea_polya_flag == "with_polyA"),
                "xtea_transduction":   row["transduct1"],
            })

        results.append(rec)

    unmatched_xtea = [
        row for i, row in enumerate(xtea_rows) if i not in matched_xtea
    ]

    # ── Summary ───────────────────────────────────────────────────────────────
    matched  = [r for r in results if r["matched"]]
    missed   = [r for r in results if not r["matched"]]
    n_matched = len(matched)

    print("=" * 65)
    print("SUMMARY")
    print("=" * 65)
    print(f"  craftSV placed SVs:       {len(craftsv_svs)}")
    print(f"  Detected by xTEA:         {n_matched}  "
          f"({100*n_matched/max(len(craftsv_svs),1):.0f}%)")
    print(f"  Missed by xTEA:           {len(missed)}")
    print(f"  Unmatched xTEA calls:     {len(unmatched_xtea)}")
    print()

    if matched:
        type_ok    = sum(1 for r in matched if r["type_match"])
        tsd_ok     = sum(1 for r in matched if r["xtea_tsd_detected"])
        polya_ok   = sum(1 for r in matched if r["polya_detected"])

        # Truncation breakdown: detected vs missed
        det_ret    = [r["craftsv_ret_frac"] for r in matched
                      if r["craftsv_ret_frac"] is not None]
        miss_ret   = [r["craftsv_ret_frac"] for r in missed
                      if r["craftsv_ret_frac"] is not None]
        det_mean   = sum(det_ret)  / len(det_ret)  if det_ret  else float('nan')
        miss_mean  = sum(miss_ret) / len(miss_ret) if miss_ret else float('nan')

        print("HALLMARK SUMMARY (matched SVs)")
        print("-" * 65)
        print(f"  TE type match   : {type_ok}/{n_matched}")
        print(f"  TSD detected    : {tsd_ok}/{n_matched}")
        print(f"  Poly-A detected : {polya_ok}/{n_matched}")
        print()
        print("TRUNCATION (craftSV retained fraction)")
        print("-" * 65)
        print(f"  Detected mean   : {det_mean:.3f}  (n={len(det_ret)})")
        print(f"  Missed mean     : {miss_mean:.3f}  (n={len(miss_ret)})")
        print()

        # Per-subfamily breakdown
        subfams = sorted(set(r["craftsv_subfamily"] for r in results))
        print("PER-SUBFAMILY DETECTION")
        print("-" * 65)
        for sf in subfams:
            sf_all = [r for r in results if r["craftsv_subfamily"] == sf]
            sf_det = [r for r in sf_all if r["matched"]]
            print(f"  {sf:10s}  {len(sf_det)}/{len(sf_all)}")
        print()

    if missed:
        print("MISSED SVs")
        print("-" * 65)
        for r in missed:
            print(f"  {r['craftsv_id']}  pos={r['craftsv_pos']}  "
                  f"hap={r['haplotype']}  orient={r['orientation']}  "
                  f"ret_frac={r['craftsv_ret_frac']:.3f}")
        print()

    if unmatched_xtea:
        print("UNMATCHED xTEA CALLS (not in craftSV truth)")
        print("-" * 65)
        for row in unmatched_xtea:
            print(f"  {row['chrom']}:{row['pos']}  {row['te_type']}  "
                  f"polya={row['polya_flag']}")
        print()

    # ── TSV output ────────────────────────────────────────────────────────────
    fields = list(results[0].keys()) if results else []
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(results)
    print(f"Full results written to: {out_path}")


# ── Entry point ───────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Compare craftSV truth vs xTEA calls")
    ap.add_argument("--craftsv", required=True, help="craftSV output JSON")
    ap.add_argument("--xtea",    required=True,
                    help="xTEA classified_results.txt.Combined.txt")
    ap.add_argument("--wiggle",  type=int, default=50,
                    help="position matching wiggle in bp (default 50)")
    ap.add_argument("--type",    default=None,
                    help="filter xTEA calls to this TE type (SVA/ALU/LINE1); "
                         "required when Combined.txt contains multiple families")
    ap.add_argument("--out",     required=True, help="output TSV path")
    args = ap.parse_args()
    run_comparison(args.craftsv, args.xtea, args.wiggle, args.out, args.type)


if __name__ == "__main__":
    main()
