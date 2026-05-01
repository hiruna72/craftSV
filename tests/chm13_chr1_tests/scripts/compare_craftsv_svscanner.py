#!/usr/bin/env python3
"""
craftSV vs SVscanner annotation concordance.

Reads Truvari bench output (tp-base, tp-comp, fn, fp VCFs) and builds
a variant-to-variant table mapping craftSV mechanism labels to SVscanner
FINAL_CLASSIFICATION annotations.

Usage:
    python compare_craftsv_svscanner.py \
        --bench  validation_output/sv_comp/bench_sniffles_svscanner \
        --out    concordance.tsv
"""

import argparse
import collections
import csv
import gzip
from pathlib import Path


# ── Constants ─────────────────────────────────────────────────────────────────

# Substring expected in SVscanner FINAL_CLASSIFICATION for each mechanism.
MECHANISM_EXPECTED = {
    "retrotransposition_alu":    "SINE",
    "retrotransposition_l1":     "LINE",
    "retrotransposition_sva":    "Retroposon",
    "tandem_repeat_expansion":   "Tandem",
    "tandem_repeat_contraction": "Tandem",
}


# ── VCF helpers ───────────────────────────────────────────────────────────────

def _parse_info(info_str):
    out = {}
    for field in info_str.split(";"):
        if "=" in field:
            k, v = field.split("=", 1)
            out[k] = v
        else:
            out[field] = True
    return out


def _read_vcf(path):
    """Yield one dict per data line in a (bg)zipped or plain VCF."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            yield {
                "chrom": c[0],
                "pos":   int(c[1]),
                "id":    c[2],
                "ref":   c[3],
                "alt":   c[4],
                "info":  _parse_info(c[7]),
            }


# ── Loaders ───────────────────────────────────────────────────────────────────

def load_tp_base(path):
    """Returns list of matched truth records in positional order."""
    return list(_read_vcf(path))


def load_tp_comp(path):
    """
    Returns list of comp records in positional order.
    Truvari writes tp-base and tp-comp in matching positional order (both
    sorted by genomic coordinate) so zip(tp_base, tp_comp) gives correct pairs.
    """
    return list(_read_vcf(path))


def load_fn(path):
    return list(_read_vcf(path))


def load_fp(path):
    return list(_read_vcf(path))


# ── Classification ────────────────────────────────────────────────────────────

def classify_concordance(mechanism, final_class):
    """
    Return 'correct', 'ambiguous', or 'wrong'.

    correct   — FINAL_CLASSIFICATION contains the expected family keyword
    ambiguous — mixed (TRF+RM competed) or no-subtype mobile/tandem calls;
                SVscanner detected repetitive content but couldn't resolve to
                the right family
    wrong     — clearly incorrect family, or NON_REPETITIVE
    """
    if final_class == "NON_REPETITIVE":
        return "wrong"
    expected = MECHANISM_EXPECTED.get(mechanism, "")
    if expected and expected in final_class:
        return "correct"
    if "Mixed" in final_class:
        return "ambiguous"
    if final_class in ("Repetitive/Mobile", "Repetitive/Tandem"):
        return "ambiguous"
    return "wrong"


# ── Main comparison ───────────────────────────────────────────────────────────

def run_comparison(bench_dir, out_path):
    bench = Path(bench_dir)

    base_records = load_tp_base(bench / "tp-base.vcf.gz")
    comp_records = load_tp_comp(bench / "tp-comp.vcf.gz")
    fn_records   = load_fn(bench / "fn.vcf.gz")
    fp_records   = load_fp(bench / "fp.vcf.gz")

    if len(base_records) != len(comp_records):
        print(f"[warn] tp-base ({len(base_records)}) and tp-comp "
              f"({len(comp_records)}) have different record counts")

    # ── Build matched-pair rows ───────────────────────────────────────────────
    rows = []
    for base, comp in zip(base_records, comp_records):

        mech   = base["info"].get("MECHANISM", ".")
        subfam = base["info"].get("ME_SUBFAMILY", ".")
        svtype = base["info"].get("SVTYPE", ".")
        svlen  = base["info"].get("SVLEN", ".")

        fclass  = comp["info"].get("FINAL_CLASSIFICATION", ".")
        rm_cls  = comp["info"].get("RM_CLASSIFICATION", ".")
        rm_rec  = comp["info"].get("RM_RECIPROCAL", ".")
        rm_cov  = comp["info"].get("RM_TOTAL_SV_COVERAGE", ".")
        trf_cls = comp["info"].get("TRF_CLASSIFICATION", ".")
        trf_per = comp["info"].get("TRF_PERIOD_SIZE", ".")
        trf_cn  = comp["info"].get("TRF_COPY_NUMBER", ".")
        trf_cov = comp["info"].get("TRF_TOTAL_SV_COVERAGE", ".")

        rows.append({
            "craftsv_id":           base["id"],
            "chrom":                base["chrom"],
            "craftsv_pos":          base["pos"],
            "svtype":               svtype,
            "svlen":                svlen,
            "mechanism":            mech,
            "me_subfamily":         subfam,
            "svscanner_id":         comp["id"],
            "svscanner_pos":        comp["pos"],
            "final_classification": fclass,
            "rm_classification":    rm_cls,
            "rm_reciprocal":        rm_rec,
            "rm_sv_coverage":       rm_cov,
            "trf_classification":   trf_cls,
            "trf_period_size":      trf_per,
            "trf_copy_number":      trf_cn,
            "trf_sv_coverage":      trf_cov,
            "concordance":          classify_concordance(mech, fclass),
        })

    fn_rows = [
        {
            "craftsv_id":   r["id"],
            "chrom":        r["chrom"],
            "craftsv_pos":  r["pos"],
            "svtype":       r["info"].get("SVTYPE", "."),
            "svlen":        r["info"].get("SVLEN", "."),
            "mechanism":    r["info"].get("MECHANISM", "."),
            "me_subfamily": r["info"].get("ME_SUBFAMILY", "."),
        }
        for r in fn_records
    ]

    # ── Summary ───────────────────────────────────────────────────────────────
    n_tp   = len(rows)
    n_fn   = len(fn_rows)
    n_fp   = len(fp_records)
    n_base = n_tp + n_fn

    print("=" * 70)
    print("craftSV vs SVscanner — annotation concordance")
    print("=" * 70)
    print(f"  Truth variants : {n_base}")
    print(f"  Detected (TP)  : {n_tp}  ({100*n_tp/n_base:.1f}%)")
    print(f"  Missed   (FN)  : {n_fn}  ({100*n_fn/n_base:.1f}%)")
    print(f"  Spurious (FP)  : {n_fp}")
    print()

    # Per-mechanism detection
    mech_tp = collections.Counter(r["mechanism"] for r in rows)
    mech_fn = collections.Counter(r["mechanism"] for r in fn_rows)
    all_mechs = sorted(set(list(mech_tp) + list(mech_fn)))

    print("DETECTION BY MECHANISM")
    print("-" * 70)
    print(f"  {'Mechanism':<35} {'Truth':>6} {'TP':>6} {'FN':>6} {'Recall':>8}")
    for mech in all_mechs:
        tp    = mech_tp[mech]
        fn    = mech_fn[mech]
        total = tp + fn
        print(f"  {mech:<35} {total:>6} {tp:>6} {fn:>6} {tp/total:>8.3f}")
    print()

    # Per-mechanism SVscanner concordance
    print("SVSCANNER CONCORDANCE (matched variants only)")
    print("-" * 70)
    for mech in all_mechs:
        mech_rows = [r for r in rows if r["mechanism"] == mech]
        if not mech_rows:
            continue
        n         = len(mech_rows)
        correct   = sum(1 for r in mech_rows if r["concordance"] == "correct")
        ambiguous = sum(1 for r in mech_rows if r["concordance"] == "ambiguous")
        wrong     = sum(1 for r in mech_rows if r["concordance"] == "wrong")
        expected  = MECHANISM_EXPECTED.get(mech, "?")
        print(f"  {mech}  (n={n}, expected → {expected})")
        print(f"    correct={correct} ({100*correct/n:.0f}%)  "
              f"ambiguous={ambiguous} ({100*ambiguous/n:.0f}%)  "
              f"wrong={wrong} ({100*wrong/n:.0f}%)")
        fc_counts = collections.Counter(r["final_classification"] for r in mech_rows)
        for fc, cnt in fc_counts.most_common():
            marker = "✓" if classify_concordance(mech, fc) == "correct" else \
                     "~" if classify_concordance(mech, fc) == "ambiguous" else "✗"
            print(f"    {cnt:>4}  {marker}  {fc}")
        print()

    # Full concordance matrix
    print("CONCORDANCE MATRIX (count  mechanism → FINAL_CLASSIFICATION)")
    print("-" * 70)
    matrix = collections.Counter(
        (r["mechanism"], r["final_classification"]) for r in rows
    )
    for (mech, fc), cnt in sorted(matrix.items()):
        concordance = classify_concordance(mech, fc)
        marker = "✓" if concordance == "correct" else \
                 "~" if concordance == "ambiguous" else "✗"
        print(f"  {cnt:>4}  {marker}  {mech:<35} {fc}")
    print()

    # FN detail
    if fn_rows:
        print("FALSE NEGATIVES (missed by Sniffles2)")
        print("-" * 70)
        fn_by_mech = collections.defaultdict(list)
        for r in fn_rows:
            fn_by_mech[r["mechanism"]].append(r)
        for mech in all_mechs:
            fns = fn_by_mech.get(mech, [])
            if not fns:
                continue
            print(f"  {mech}: {len(fns)}")
            for r in sorted(fns, key=lambda x: int(x["svlen"].lstrip("-"))
                            if x["svlen"] not in (".", "") else 0, reverse=True):
                print(f"    {r['craftsv_id']}  {r['chrom']}:{r['craftsv_pos']}"
                      f"  SVLEN={r['svlen']}  subfamily={r['me_subfamily']}")
        print()

    # FP detail
    if fp_records:
        print("FALSE POSITIVES (spurious Sniffles2 calls)")
        print("-" * 70)
        for r in fp_records:
            fclass = r["info"].get("FINAL_CLASSIFICATION", ".")
            svlen  = r["info"].get("SVLEN", ".")
            svtype = r["info"].get("SVTYPE", ".")
            print(f"  {r['chrom']}:{r['pos']}  SVTYPE={svtype}  SVLEN={svlen}  {fclass}")
        print()

    # ── TSV output ────────────────────────────────────────────────────────────
    fields = [
        "craftsv_id", "chrom", "craftsv_pos", "svtype", "svlen",
        "mechanism", "me_subfamily", "svscanner_id", "svscanner_pos",
        "final_classification", "rm_classification", "rm_reciprocal",
        "rm_sv_coverage", "trf_classification", "trf_period_size",
        "trf_copy_number", "trf_sv_coverage", "concordance",
    ]
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"Variant-to-variant table → {out_path}")


# ── Entry point ───────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="craftSV vs SVscanner annotation concordance")
    ap.add_argument("--bench", required=True,
                    help="Truvari bench output directory")
    ap.add_argument("--out",   required=True,
                    help="Output TSV for per-variant concordance table")
    args = ap.parse_args()
    run_comparison(args.bench, args.out)


if __name__ == "__main__":
    main()
