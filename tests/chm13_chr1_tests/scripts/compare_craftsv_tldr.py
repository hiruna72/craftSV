#!/usr/bin/env python3
"""
craftSV vs tldr comparison script.
Matches inserted SVs by position and compares structural hallmarks.

Usage:
    python compare_craftsv_tldr.py \
        --craftsv craftsv_output.json \
        --tldr sample.table.txt \
        --wiggle 50 \
        --out comparison_report.tsv
"""

import json
import csv
import argparse
import re


# ── Constants ─────────────────────────────────────────────────────────────────

MAX_BELIEVABLE_TSD = 30   # bp; longer tldr TSDs are likely bleed-in artefacts

# Synonym map: craftSV subfamily name → canonical name shared with TLDR.
# TLDR uses its own naming conventions that differ from DFAM/RepBase.
# Each entry maps the craftSV name to the equivalent TLDR Subfamily value.
SUBFAMILY_SYNONYMS = {
    # L1
    "L1HS":  "L1Ta",    # L1HS (DFAM/RepBase) == L1Ta (TLDR) — youngest active L1
    "L1PA2": "L1preTa", # L1PA2 ~ L1preTa; slightly older than L1HS
}


# ── Helpers ───────────────────────────────────────────────────────────────────

def extract_tsd_from_tldr(tsd_col):
    """
    TSD column encoding is inconsistent:
      - all lowercase:  'atagacataataaattt'
      - mixed:          'AATATGCctacttttC'  (lowercase = TSD)
      - all uppercase:  'AAAAATCCA'
    If a lowercase run exists, extract it. Otherwise use the full field.
    Always uppercase the result for comparison.
    Flag as bleed-in if result exceeds MAX_BELIEVABLE_TSD.
    """
    tsd_raw = tsd_col.strip()
    if tsd_raw.upper() in ("NA", "N/A", ".", ""):
        return "", False   # TLDR did not report a TSD for this call
    lower_match = re.search(r'[a-z]+', tsd_raw)
    tsd = lower_match.group().upper() if lower_match else tsd_raw.upper()
    bleed = len(tsd) > MAX_BELIEVABLE_TSD
    return tsd, bleed


def extract_poly_tail(ins_seq):
    """
    Detect poly-A (sense) or poly-T (antisense) tail from the inserted
    sequence. tldr Strand is genomic strand, not element orientation,
    so we check both ends and take the longer match.
    Returns (tail_length, tail_type).
    """
    seq = ins_seq.upper()
    trailing_a = re.search(r'A+$', seq)
    leading_t  = re.search(r'^T+', seq)
    len_a = len(trailing_a.group()) if trailing_a else 0
    len_t = len(leading_t.group())  if leading_t  else 0
    if len_a >= len_t:
        return len_a, 'poly-A (sense)'
    else:
        return len_t, 'poly-T (antisense)'


def extract_insertion_from_consensus(consensus):
    """
    Consensus: UPPERCASE = reference flanks, lowercase = insertion.
    Returns (insertion_seq_upper, poly_tail_len, tail_type).
    """
    lower_match = re.search(r'[a-z]+', consensus)
    if not lower_match:
        return None, 0, None
    ins_seq = lower_match.group()
    poly_len, tail_type = extract_poly_tail(ins_seq)
    return ins_seq.upper(), poly_len, tail_type


def match_position(craftsv_pos, tldr_start, tldr_end, wiggle):
    return (abs(craftsv_pos - tldr_start) <= wiggle or
            abs(craftsv_pos - tldr_end)   <= wiggle)


def compare_tsd(craftsv_tsd, tldr_tsd, bleed):
    """
    Bleed-in cases are tldr artefacts — warn and skip (return None).
    Empty tldr TSD means TLDR did not report one — skip (return None).
    For normal cases, substring matches within 1-2 bp are acceptable.
    """
    if bleed:
        return None, (f"SKIPPED: tldr tsd_boundary_bleed "
                      f"({len(tldr_tsd)}bp > {MAX_BELIEVABLE_TSD}bp, tldr artefact)")
    if not tldr_tsd:
        return None, "SKIPPED: tldr no TSD reported"
    a, b = craftsv_tsd.upper(), tldr_tsd.upper()
    if a == b:
        return True, "exact"
    if a in b or b in a:
        return True, f"substring (craftsv={len(a)}bp tldr={len(b)}bp)"
    return False, f"mismatch (craftsv={a} tldr={b})"


def compare_poly_a(craftsv_len, tldr_len):
    """Allow ±3 bp tolerance — poly-A boundaries are inherently fuzzy."""
    diff = abs(craftsv_len - tldr_len)
    if diff == 0:
        return True, "exact"
    if diff <= 3:
        return True, f"within_tolerance (diff={diff})"
    return False, f"mismatch (craftsv={craftsv_len} tldr={tldr_len})"


# ── Loaders ───────────────────────────────────────────────────────────────────

def load_craftsv(path):
    with open(path) as f:
        data = json.load(f)
    placed = [sv for sv in data["svs"] if sv["status"] == "placed"]
    failed = [sv for sv in data["svs"] if sv["status"] != "placed"]
    return placed, failed


def load_tldr(path):
    rows = []
    with open(path) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            rows.append(row)
    return rows


# ── Main comparison ───────────────────────────────────────────────────────────

def run_comparison(craftsv_path, tldr_path, wiggle, out_path):
    craftsv_svs, failed_svs = load_craftsv(craftsv_path)
    tldr_rows = load_tldr(tldr_path)

    print(f"craftSV: {len(craftsv_svs)} placed, {len(failed_svs)} failed")
    print(f"tldr:    {len(tldr_rows)} calls")
    print()

    results      = []
    matched_tldr = set()

    for sv in craftsv_svs:
        chrom             = sv["chrom"]
        pos               = sv["position"]
        meta              = sv["metadata"]
        sv_id             = sv["id"]
        hap               = sv["haplotype"]
        orientation       = meta.get("orientation", "unknown")
        craftsv_tsd       = meta.get("tsd_sequence", "")
        craftsv_tsd_len   = meta.get("tsd_length", 0)
        craftsv_poly_a    = meta.get("poly_a_length", 0)
        craftsv_subfamily = meta.get("subfamily", "")

        match = None
        for i, row in enumerate(tldr_rows):
            if i in matched_tldr:
                continue
            if row["Chrom"] != chrom:
                continue
            if match_position(pos, int(row["Start"]), int(row["End"]), wiggle):
                match = (i, row)
                break

        rec = {
            "craftsv_id":         sv_id,
            "haplotype":          hap,
            "orientation":        orientation,
            "chrom":              chrom,
            "craftsv_pos":        pos,
            "tldr_start":         None,
            "tldr_end":           None,
            "matched":            match is not None,
            "craftsv_subfamily":  craftsv_subfamily,
            "tldr_subfamily":     None,
            "subfamily_match":    None,
            "craftsv_tsd":        craftsv_tsd,
            "craftsv_tsd_len":    craftsv_tsd_len,
            "tldr_tsd":           None,
            "tldr_tsd_len":       None,
            "tsd_bleed":          None,
            "tsd_match":          None,
            "tsd_note":           None,
            "craftsv_poly_a":     craftsv_poly_a,
            "tldr_poly_a":        None,
            "tldr_tail_type":     None,
            "polya_detected":     None,   # binary: tldr_poly_a > 0
            "poly_a_match":       None,   # length comparison within ±3 bp
            "poly_a_note":        None,
            "tldr_te_match":      None,
            "tldr_span_reads":    None,
            "tldr_filter":        None,
        }

        if match is not None:
            idx, row = match
            matched_tldr.add(idx)

            tldr_tsd, bleed          = extract_tsd_from_tldr(row["TSD"])
            _, tldr_poly, tail_type  = extract_insertion_from_consensus(row["Consensus"])
            tldr_poly                = tldr_poly or 0

            tsd_ok,  tsd_note  = compare_tsd(craftsv_tsd, tldr_tsd, bleed)
            poly_ok, poly_note = compare_poly_a(craftsv_poly_a, tldr_poly)
            canonical          = SUBFAMILY_SYNONYMS.get(craftsv_subfamily, craftsv_subfamily)
            subfamily_ok       = (canonical == row["Subfamily"])

            rec.update({
                "tldr_start":      int(row["Start"]),
                "tldr_end":        int(row["End"]),
                "tldr_subfamily":  row["Subfamily"],
                "subfamily_match": subfamily_ok,
                "tldr_tsd":        tldr_tsd,
                "tldr_tsd_len":    len(tldr_tsd),
                "tsd_bleed":       bleed,
                "tsd_match":       tsd_ok,
                "tsd_note":        tsd_note,
                "tldr_poly_a":     tldr_poly,
                "tldr_tail_type":  tail_type,
                "polya_detected":  (tldr_poly > 0),
                "poly_a_match":    poly_ok,
                "poly_a_note":     poly_note,
                "tldr_te_match":   float(row["TEMatch"]),
                "tldr_span_reads": int(row["SpanReads"]),
                "tldr_filter":     row["Filter"],
            })

        results.append(rec)

    unmatched_tldr = [
        row for i, row in enumerate(tldr_rows) if i not in matched_tldr
    ]

    # ── Summary ───────────────────────────────────────────────────────────────
    matched  = [r for r in results if r["matched"]]
    missed   = [r for r in results if not r["matched"]]
    n_matched = len(matched)

    print("=" * 65)
    print("SUMMARY")
    print("=" * 65)
    print(f"  craftSV placed SVs:       {len(craftsv_svs)}")
    print(f"  Detected by tldr:         {n_matched}  "
          f"({100*n_matched/max(len(craftsv_svs),1):.0f}%)")
    print(f"  Missed by tldr:           {len(missed)}")
    print(f"  Unmatched tldr calls:     {len(unmatched_tldr)}")
    print()

    if matched:
        subfam_ok        = sum(1 for r in matched if r["subfamily_match"])
        tsd_bleed_count  = sum(1 for r in matched if r["tsd_bleed"])
        tsd_no_rep_count = sum(1 for r in matched
                               if not r["tsd_bleed"] and r["tsd_match"] is None)
        tsd_eligible     = [r for r in matched if r["tsd_match"] is not None]
        tsd_ok           = sum(1 for r in tsd_eligible if r["tsd_match"])
        polya_detected   = sum(1 for r in matched if r["polya_detected"])
        polya_ok         = sum(1 for r in matched if r["poly_a_match"])

        print("HALLMARK SUMMARY (matched SVs)")
        print("-" * 65)
        print(f"  Subfamily match : {subfam_ok}/{n_matched}")
        print(f"  TSD match       : {tsd_ok}/{len(tsd_eligible)}  "
              f"(skipped {tsd_bleed_count} bleed-in, {tsd_no_rep_count} no TSD reported)")
        print(f"  Poly-A detected : {polya_detected}/{n_matched}  (any poly-A reported)")
        print(f"  Poly-A match    : {polya_ok}/{n_matched}  (length within ±3 bp)")
        print()

        print("HALLMARK DETAIL")
        print("-" * 65)
        for r in matched:
            if r["tsd_bleed"]:
                tsd_display = f"[bleed-in {r['tldr_tsd_len']}bp — skipped]"
                tsd_status  = "SKIPPED"
            elif r["tsd_match"] is None:
                tsd_display = "[no TSD reported by tldr — skipped]"
                tsd_status  = "SKIPPED"
            else:
                tsd_display = (f"{r['tldr_tsd'][:30]}"
                               f"{'...' if len(r['tldr_tsd']) > 30 else ''} "
                               f"({r['tldr_tsd_len']}bp)")
                tsd_status  = "OK" if r["tsd_match"] else "MISMATCH"

            print(f"  {r['craftsv_id']}  pos={r['craftsv_pos']}  "
                  f"hap={r['haplotype']}  orient={r['orientation']}")
            print(f"    Subfamily : craftsv={r['craftsv_subfamily']}  "
                  f"tldr={r['tldr_subfamily']}  "
                  f"{'OK' if r['subfamily_match'] else 'MISMATCH'}")
            print(f"    TSD       : craftsv={r['craftsv_tsd']} ({r['craftsv_tsd_len']}bp)  "
                  f"tldr={tsd_display}  {tsd_status}  [{r['tsd_note']}]")
            print(f"    Poly-A    : craftsv={r['craftsv_poly_a']}bp  "
                  f"tldr={r['tldr_poly_a']}bp ({r['tldr_tail_type']})  "
                  f"{'OK' if r['poly_a_match'] else 'MISMATCH'}  [{r['poly_a_note']}]")
            print(f"    TEMatch   : {r['tldr_te_match']:.2f}%  "
                  f"SpanReads={r['tldr_span_reads']}  "
                  f"Filter={r['tldr_filter']}")
            print()

    if missed:
        print("MISSED SVs")
        print("-" * 65)
        for r in missed:
            print(f"  {r['craftsv_id']}  pos={r['craftsv_pos']}  "
                  f"hap={r['haplotype']}  orient={r['orientation']}")
        print()

    if unmatched_tldr:
        print("UNMATCHED TLDR CALLS (not in craftSV truth)")
        print("-" * 65)
        for row in unmatched_tldr:
            print(f"  {row['Chrom']}:{row['Start']}-{row['End']}  "
                  f"{row['Family']}:{row['Subfamily']}  "
                  f"Filter={row['Filter']}")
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
        description="Compare craftSV truth vs tldr calls")
    ap.add_argument("--craftsv", required=True, help="craftSV output JSON")
    ap.add_argument("--tldr",    required=True, help="tldr *.table.txt")
    ap.add_argument("--wiggle",  type=int, default=50,
                    help="position matching wiggle in bp (default 50)")
    ap.add_argument("--out",     required=True, help="output TSV path")
    args = ap.parse_args()
    run_comparison(args.craftsv, args.tldr, args.wiggle, args.out)


if __name__ == "__main__":
    main()