#!/bin/bash
# Build a random_regions_bed for T2T-CHM13 v2.0: the genome minus every
# annotated repeat, so random_insertion / random_deletion controls land in
# (and delete only) non-repetitive sequence.
#
# Masked (all from the T2T annotation set, https://github.com/marbl/CHM13):
#   RepeatMasker 4.1.2 (every class: SINE/LINE/LTR/DNA/SVA, simple repeats,
#   low complexity, satellites, RNA), CenSat v2.1, segmental duplications,
#   composite repeats, new satellites, telomeres.
#   Optionally also the craftSV TR catalog (--tr-catalog), so random SVs never
#   touch a locus the TR mechanisms or a TR annotator would consider.
#
# Steps: concatenate masks -> pad by PAD bp each side -> merge -> complement
# against the genome -> drop intervals shorter than MIN_LEN.
#
# Usage:
#   make_random_regions_bed.sh -g chm13v2.0.fa.fai -o out.bed
#       [-d download_dir] [-p pad] [-m min_len] [-t tr_catalog.bed.gz]

set -e
RED='\033[0;31m' ; GREEN='\033[0;32m' ; NC='\033[0m'
die() { echo -e "${RED}$1${NC}" >&2 ; exit 1 ; }
info() { echo -e "${GREEN}$1${NC}" >&2 ; }

URL_BASE="https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation"
ANNOTATIONS=(
    chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed
    chm13v2.0_censat_v2.1.bed
    chm13v2.0_SD.bed
    chm13v2.0_composite-repeats_2022DEC.bed
    chm13v2.0_new-satellites_2022DEC.bed
    chm13v2.0_telomere.bed
)

FAI=""
OUT=""
DL_DIR="./chm13_annotation"
PAD=50          # keep breakpoints this far from any repeat
MIN_LEN=100     # drop intervals shorter than this (>= random_deletion size min)
TR_CATALOG=""

while getopts "g:o:d:p:m:t:" opt; do
    case ${opt} in
        g) FAI=${OPTARG} ;;
        o) OUT=${OPTARG} ;;
        d) DL_DIR=${OPTARG} ;;
        p) PAD=${OPTARG} ;;
        m) MIN_LEN=${OPTARG} ;;
        t) TR_CATALOG=${OPTARG} ;;
        *) die "Usage: $0 -g genome.fa.fai -o out.bed [-d dir] [-p pad] [-m min_len] [-t tr_catalog]" ;;
    esac
done
[ -n "${FAI}" ] && [ -n "${OUT}" ] || die "Usage: $0 -g genome.fa.fai -o out.bed [-d dir] [-p pad] [-m min_len] [-t tr_catalog]"
[ -f "${FAI}" ] || die "Genome index not found: ${FAI}"
[ -z "${TR_CATALOG}" ] || [ -f "${TR_CATALOG}" ] || die "TR catalog not found: ${TR_CATALOG}"
command -v bedtools > /dev/null || die "bedtools not in PATH"

# ── Download ─────────────────────────────────────────────────────────────────
mkdir -p "${DL_DIR}"
for f in "${ANNOTATIONS[@]}"; do
    if [ ! -s "${DL_DIR}/${f}" ]; then
        info "Downloading ${f}..."
        curl -fsSL -o "${DL_DIR}/${f}.part" "${URL_BASE}/${f}" || die "download failed: ${f}"
        mv "${DL_DIR}/${f}.part" "${DL_DIR}/${f}"
    fi
done

# ── Build ────────────────────────────────────────────────────────────────────
TMP=$(mktemp -d)
trap 'rm -rf "${TMP}"' EXIT

GENOME="${TMP}/genome.txt"
cut -f1,2 "${FAI}" > "${GENOME}"

info "Merging masks (pad ${PAD} bp)..."
{
    for f in "${ANNOTATIONS[@]}"; do
        grep -v -E '^(track|browser|#)' "${DL_DIR}/${f}" | cut -f1-3
    done
    if [ -n "${TR_CATALOG}" ]; then
        if [[ "${TR_CATALOG}" == *.gz ]]; then zcat "${TR_CATALOG}"; else cat "${TR_CATALOG}"; fi \
            | grep -v -E '^(track|browser|#)' | cut -f1-3
    fi
} | awk 'NR == FNR { keep[$1] = 1; next } ($1 in keep)' "${GENOME}" - \
  | bedtools sort -g "${GENOME}" -i - \
  | bedtools slop -b "${PAD}" -g "${GENOME}" -i - \
  | bedtools merge -i - > "${TMP}/mask.bed"

info "Complementing and filtering (min ${MIN_LEN} bp)..."
bedtools complement -i "${TMP}/mask.bed" -g "${GENOME}" \
    | awk -v m="${MIN_LEN}" '$3 - $2 >= m' > "${OUT}"

# ── Summary ──────────────────────────────────────────────────────────────────
awk -v g="$(awk '{s += $2} END {print s}' "${GENOME}")" '
    { l = $3 - $2; n++; s += l; if (l >= 1000) a += l; if (l >= 5000) b += l; if (l >= 10000) c += l }
    END {
        printf "intervals: %d\nbases: %d (%.1f%% of genome)\n", n, s, 100 * s / g
        printf "bases in intervals >= 1 kb: %.1f%%, >= 5 kb: %.1f%%, >= 10 kb: %.1f%%\n",
               100 * a / s, 100 * b / s, 100 * c / s
    }' "${OUT}" >&2
info "Done: ${OUT}"
