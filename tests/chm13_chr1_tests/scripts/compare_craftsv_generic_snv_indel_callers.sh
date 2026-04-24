#!/bin/bash
# Compare craftSV truth VCF against one or more SNV/indel callers using RTG vcfeval.
#
# Usage:
#   bash compare_craftsv_generic_snv_indel_callers.sh \
#       --truth   /path/to/truth.vcf.gz \
#       --sdf     /path/to/ref.sdf \
#       --outdir  /path/to/bench_output \
#       --caller  dipcall:/path/to/dipcall.vcf.gz \
#       --caller  clair3:/path/to/clair3.vcf.gz \
#       [--regions /path/to/confident.bed] \
#       [--squash-ploidy] \
#       [--ref-overlap]
#
# Notes:
#   - --sdf is the reference in RTG SDF format. Build once with:
#       rtg format -o ref.sdf ref.fa
#   - --regions restricts evaluation to a confident-call BED (optional but
#     recommended if you have one; craftSV truth covers the whole genome so
#     omitting it is fine for simulation benchmarks)
#   - --squash-ploidy treats haploid calls as diploid; useful when the comp
#     VCF uses 1/1 for haplotype-phased calls (e.g. dipcall output)
#   - --ref-overlap allows truth variants that overlap the reference allele
#     of a comp variant to still be counted as TP; sometimes needed for
#     complex indels at tandem repeats

set -euo pipefail

die()  { echo -e "ERROR: $1" >&2; exit 1; }
info() { echo -e "$1" >&2; }
step() { echo -e "==> $1" >&2; }

RTG_ACTIVATE="/install/rtg/bin/rtg"   # adjust if rtg is on PATH directly

# ── Defaults ──────────────────────────────────────────────────────────────────
TRUTH=""
SDF=""
OUTDIR=""
REGIONS_ARG=""
SQUASH=""
REF_OVERLAP=""
declare -a CALLER_LABELS=()
declare -a CALLER_VCFS=()

# ── Argument parsing ──────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        --truth)        TRUTH="$2";                         shift 2 ;;
        --sdf)          SDF="$2";                           shift 2 ;;
        --outdir)       OUTDIR="$2";                        shift 2 ;;
        --regions)      REGIONS_ARG="--evaluation-regions $2"; shift 2 ;;
        --squash-ploidy) SQUASH="--squash-ploidy";          shift ;;
        --ref-overlap)  REF_OVERLAP="--ref-overlap";        shift ;;
        --caller)
            IFS=':' read -r label vcf <<< "$2"
            CALLER_LABELS+=("$label")
            CALLER_VCFS+=("$vcf")
            shift 2
            ;;
        *) die "Unknown argument: $1" ;;
    esac
done

[[ -z "$TRUTH"  ]] && die "--truth is required"
[[ -z "$SDF"    ]] && die "--sdf is required (build with: rtg format -o ref.sdf ref.fa)"
[[ -z "$OUTDIR" ]] && die "--outdir is required"
[[ ${#CALLER_LABELS[@]} -eq 0 ]] && die "At least one --caller LABEL:VCF is required"
[[ -f "$TRUTH"  ]] || die "Truth VCF not found: $TRUTH"
[[ -d "$SDF"    ]] || die "SDF directory not found: $SDF"

mkdir -p "$OUTDIR"

# ── Function: ensure VCF is bgzipped + tabixed, return .vcf.gz path ───────────
prepare_vcf() {
    local vcf="$1"
    local gz tbi sorted

    if [[ "$vcf" == *.vcf.gz ]]; then
        gz="$vcf"
        tbi="${vcf}.tbi"
        if [[ ! -f "$tbi" ]]; then
            info "  Sorting + indexing $(basename "$gz")"
            sorted=$(mktemp --suffix=.vcf)
            bcftools sort -o "$sorted" -O v <(zcat "$gz")
            bgzip -f "$sorted"
            mv "${sorted}.gz" "$gz"
            tabix -p vcf "$gz"
        fi
    elif [[ "$vcf" == *.vcf ]]; then
        gz="${vcf}.gz"
        tbi="${gz}.tbi"
        if [[ ! -f "$gz" ]] || [[ "$vcf" -nt "$gz" ]]; then
            info "  Sorting + compressing $(basename "$vcf")"
            sorted=$(mktemp --suffix=.vcf)
            bcftools sort -o "$sorted" -O v "$vcf"
            bgzip -f "$sorted"
            mv "${sorted}.gz" "$gz"
        fi
        if [[ ! -f "$tbi" ]] || [[ "$gz" -nt "$tbi" ]]; then
            info "  Indexing $(basename "$gz") with tabix"
            tabix -p vcf "$gz"
        fi
    else
        die "Unrecognized VCF extension: $vcf"
    fi

    echo "$gz"
}

# ── Prepare truth VCF ─────────────────────────────────────────────────────────
step "Preparing truth VCF"
TRUTH_GZ=$(prepare_vcf "$TRUTH")
info "  Truth: $TRUTH_GZ"

# ── Run rtg vcfeval for each caller ───────────────────────────────────────────
step "Running rtg vcfeval"
declare -a DONE_LABELS=()
declare -a DONE_DIRS=()

for i in "${!CALLER_LABELS[@]}"; do
    label="${CALLER_LABELS[$i]}"
    vcf="${CALLER_VCFS[$i]}"

    info ""
    info "  Caller: $label  ($vcf)"

    if [[ ! -f "$vcf" ]]; then
        info "  WARNING: $vcf not found — skipping"
        continue
    fi

    comp_gz=$(prepare_vcf "$vcf")
    out_dir="${OUTDIR}/vcfeval_${label}"

    # rtg vcfeval refuses to overwrite an existing output dir
    [[ -d "$out_dir" ]] && rm -rf "$out_dir"

    rtg vcfeval \
        -b "$TRUTH_GZ" \
        -c "$comp_gz" \
        -t "$SDF" \
        -o "$out_dir" \
        ${REGIONS_ARG} \
        ${SQUASH} \
        ${REF_OVERLAP}

    DONE_LABELS+=("$label")
    DONE_DIRS+=("$out_dir")
done

[[ ${#DONE_LABELS[@]} -eq 0 ]] && die "No callers were processed successfully."

# ── Print summary table via inline Python ─────────────────────────────────────
step "Results"
python3 - "${DONE_LABELS[@]}" <<PYEOF
import sys, os

labels = sys.argv[1:]
dirs   = """${DONE_DIRS[*]}""".split()

header = f"{'Caller':<16} {'TP-base':>8} {'TP-comp':>8} {'FP':>6} {'FN':>6} {'Recall':>8} {'Prec':>8} {'F1':>8}"
sep = "-" * len(header)
print()
print("=" * len(header))
print("SUMMARY — craftSV truth vs. SNV/indel callers (rtg vcfeval)")
print("=" * len(header))
print(header)
print(sep)

def parse_summary(path):
    """Parse rtg vcfeval summary.txt — tab-separated, last data line is 'None' threshold."""
    with open(path) as f:
        lines = [l.rstrip() for l in f if l.strip() and not l.startswith("#")]
    # Header line is first, data lines follow; last line = None threshold (all calls)
    data = lines[-1].split()
    # Columns: Threshold  True-pos-baseline  True-pos-call  False-pos
    #          False-neg  Precision  Sensitivity  F-measure
    return {
        "tp_base": int(data[1]),
        "tp_comp": int(data[2]),
        "fp":      int(data[3]),
        "fn":      int(data[4]),
        "prec":    float(data[5]),
        "recall":  float(data[6]),
        "f1":      float(data[7]),
    }

for label, d in zip(labels, dirs):
    summary_path = os.path.join(d, "summary.txt")
    try:
        s = parse_summary(summary_path)
        rec_str = f"{s['recall']:>8.3f}"
        prc_str = f"{s['prec']:>8.3f}"
        f1_str  = f"{s['f1']:>8.3f}"
        print(f"{label:<16} {s['tp_base']:>8} {s['tp_comp']:>8} {s['fp']:>6} {s['fn']:>6} {rec_str} {prc_str} {f1_str}")
    except Exception as e:
        print(f"{label:<16}  ERROR reading {summary_path}: {e}")

print(sep)
print()
print("Note: metrics are at the 'None' threshold (all calls included).")
print("      Per-caller ROC curves and per-variant VCFs are in the vcfeval_<caller>/ subdirs.")
print()
PYEOF

# ── Write combined summary JSON ───────────────────────────────────────────────
python3 - "${DONE_LABELS[@]}" <<PYEOF2
import sys, os, json

labels = sys.argv[1:]
dirs   = """${DONE_DIRS[*]}""".split()
outdir = "${OUTDIR}"

def parse_summary(path):
    with open(path) as f:
        lines = [l.rstrip() for l in f if l.strip() and not l.startswith("#")]
    data = lines[-1].split()
    return {
        "threshold": data[0],
        "tp_base":   int(data[1]),
        "tp_comp":   int(data[2]),
        "fp":        int(data[3]),
        "fn":        int(data[4]),
        "precision": float(data[5]),
        "recall":    float(data[6]),
        "f1":        float(data[7]),
    }

combined = []
for label, d in zip(labels, dirs):
    try:
        s = parse_summary(os.path.join(d, "summary.txt"))
        combined.append({"caller": label, "summary": s})
    except Exception as e:
        combined.append({"caller": label, "error": str(e)})

out_path = os.path.join(outdir, "combined_summary.json")
with open(out_path, "w") as f:
    json.dump(combined, f, indent=2)
print(f"Combined JSON summary         : {out_path}")
PYEOF2

info "Per-caller vcfeval outputs    : ${OUTDIR}/vcfeval_<caller>/"
info "  Each subdir contains: summary.txt, tp-baseline.vcf.gz,"
info "  tp-call.vcf.gz, fp.vcf.gz, fn.vcf.gz, weighted_roc.tsv.gz"
