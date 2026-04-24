#!/bin/bash
# Compare craftSV truth VCF against one or more generic SV callers using truvari.
#
# Usage:
#   bash compare_craftsv_generic_callers.sh \
#       --truth   /path/to/truth.vcf \
#       --ref     /path/to/chr1.fa \
#       --outdir  /path/to/bench_output \
#       --caller  sniffles:/path/to/sniffles.vcf.gz \
#       --caller  cutesv:/path/to/cutesv.vcf \
#       [--passonly] \
#       [--refdist 500] \
#       [--pctseq 0.7] \
#       [--pctsize 0.7]

set -euo pipefail

die()  { echo -e "ERROR: $1" >&2; exit 1; }
info() { echo -e "$1" >&2; }
step() { echo -e "==> $1" >&2; }

TRUVARI_ACTIVATE="/install/truvari_540/bin/activate"

# ── Defaults ──────────────────────────────────────────────────────────────────
TRUTH=""
REF=""
OUTDIR=""
PASSONLY=""
REFDIST=500
PCTSEQ=0.7
PCTSIZE=0.7
declare -a CALLER_LABELS=()
declare -a CALLER_VCFS=()

# ── Argument parsing ──────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        --truth)    TRUTH="$2";    shift 2 ;;
        --ref)      REF="$2";      shift 2 ;;
        --outdir)   OUTDIR="$2";   shift 2 ;;
        --passonly) PASSONLY="--passonly"; shift ;;
        --refdist)  REFDIST="$2";  shift 2 ;;
        --pctseq)   PCTSEQ="$2";   shift 2 ;;
        --pctsize)  PCTSIZE="$2";  shift 2 ;;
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
[[ -z "$REF"    ]] && die "--ref is required"
[[ -z "$OUTDIR" ]] && die "--outdir is required"
[[ ${#CALLER_LABELS[@]} -eq 0 ]] && die "At least one --caller LABEL:VCF is required"
[[ -f "$TRUTH"  ]] || die "Truth VCF not found: $TRUTH"
[[ -f "$REF"    ]] || die "Reference FASTA not found: $REF"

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

# ── Run truvari for each caller ───────────────────────────────────────────────
step "Running truvari bench"
declare -a DONE_LABELS=()
declare -a DONE_JSONS=()

for i in "${!CALLER_LABELS[@]}"; do
    label="${CALLER_LABELS[$i]}"
    vcf="${CALLER_VCFS[$i]}"

    info ""
    info "  Caller: $label  ($vcf)"

    if [[ ! -f "$vcf" ]]; then
        echo "  WARNING: $vcf not found — skipping" >&2
        continue
    fi

    comp_gz=$(prepare_vcf "$vcf")
    bench_dir="${OUTDIR}/bench_${label}"

    # Remove previous run so truvari doesn't complain output dir exists
    [[ -d "$bench_dir" ]] && rm -rf "$bench_dir"

    # shellcheck disable=SC1090
    source "$TRUVARI_ACTIVATE"
    truvari bench \
        -b "$TRUTH_GZ" \
        -c "$comp_gz" \
        -o "$bench_dir" \
        -f "$REF" \
        -r "$REFDIST" \
        -p "$PCTSEQ" \
        -P "$PCTSIZE" \
        --no-ref a \
        $PASSONLY
    deactivate 2>/dev/null || true

    DONE_LABELS+=("$label")
    DONE_JSONS+=("${bench_dir}/summary.json")
done

[[ ${#DONE_LABELS[@]} -eq 0 ]] && die "No callers were processed successfully."

# ── Print summary table via inline Python ─────────────────────────────────────
step "Results"
python3 - "${DONE_LABELS[@]}" <<PYEOF
import json, sys

labels = sys.argv[1:]
jsons  = """${DONE_JSONS[*]}""".split()

header = f"{'Caller':<16} {'TP-base':>8} {'TP-comp':>8} {'FP':>6} {'FN':>6} {'Recall':>8} {'Prec':>8} {'F1':>8} {'GT-conc':>9}"
sep = "-" * len(header)
print()
print("=" * len(header))
print("SUMMARY — craftSV truth vs. generic SV callers")
print("=" * len(header))
print(header)
print(sep)

for label, path in zip(labels, jsons):
    with open(path) as f:
        s = json.load(f)
    tp_base = s.get("TP-base",  s.get("tp-base",  0))
    tp_comp = s.get("TP-comp",  s.get("tp-comp",  0))
    fp      = s.get("FP",       s.get("fp",       0))
    fn      = s.get("FN",       s.get("fn",       0))
    recall  = s.get("recall",   None)
    prec    = s.get("precision", None)
    f1      = s.get("f1",       None)
    gt      = s.get("gt_concordance", s.get("genotype concordance", None))
    rec_str = f"{recall:>8.3f}" if recall is not None else f"{'N/A':>8}"
    prc_str = f"{prec:>8.3f}"   if prec   is not None else f"{'N/A':>8}"
    f1_str  = f"{f1:>8.3f}"     if f1     is not None else f"{'N/A':>8}"
    gt_str  = f"{gt:>9.3f}"     if gt     is not None else f"{'N/A':>9}"
    print(f"{label:<16} {tp_base:>8} {tp_comp:>8} {fp:>6} {fn:>6} {rec_str} {prc_str} {f1_str} {gt_str}")

print(sep)
print()
PYEOF

# ── Write combined summary JSON ───────────────────────────────────────────────
python3 - "${DONE_LABELS[@]}" <<PYEOF2
import json, sys

labels = sys.argv[1:]
jsons  = """${DONE_JSONS[*]}""".split()
outdir = "${OUTDIR}"

combined = []
for label, path in zip(labels, jsons):
    with open(path) as f:
        combined.append({"caller": label, "summary": json.load(f)})

out_path = f"{outdir}/combined_summary.json"
with open(out_path, "w") as f:
    json.dump(combined, f, indent=2)
print(f"Combined JSON summary      : {out_path}")
PYEOF2

info "Per-caller truvari outputs : ${OUTDIR}/bench_<caller>/"
