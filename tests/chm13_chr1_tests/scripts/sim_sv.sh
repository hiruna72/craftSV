#!/bin/bash
# craftSV config → truth BEDs → VISOR HACk → squigulator reads → minimap2 → Sniffles2
#
# Usage: sim_sv.sh <config.yaml>
#   The run directory is taken from the config's output_dir (its parent);
#   craftSV writes truth files to output_dir, and everything downstream goes
#   to <parent>/validation_output.

set -e
RED='\033[0;31m' ; GREEN='\033[0;32m' ; NC='\033[0m'
die() { echo -e "${RED}$1${NC}" >&2 ; exit 1 ; }
info() { echo -e "${GREEN}$1${NC}" >&2 ; }
info "$(date)"

[ $# -eq 1 ] || die "Usage: $0 <config.yaml>"
CONFIG=$(realpath "$1")

# ── Paths ────────────────────────────────────────────────────────────────────
REF="/home/hirsam/genome/chr1.fa"
CRAFTSV_VENV_PATH="/home/hirsam/craftSV/.venv"

CRAFTSV_OUT=$(grep -E '^output_dir:' "${CONFIG}" | awk '{print $2}')
[ -n "${CRAFTSV_OUT}" ] || die "output_dir not found in ${CONFIG}"
OUTPUT_DIR="$(dirname "${CRAFTSV_OUT}")/validation_output"
BED_H1="${CRAFTSV_OUT}/truth.h1.bed"
BED_H2="${CRAFTSV_OUT}/truth.h2.bed"

VISOR_VENV_PATH="/home/hirsam/install/visor_dev"
# VISOR HACk needs bedtools in PATH (static v2.31.0; v2.31.1 has no static release)
export PATH="/home/hirsam/install/bedtools-2.31.0:${PATH}"
SNIFFLES_VENV_PATH="/home/hirsam/install/sniffles_281"
SQUIGULATOR="/home/hirsam/install/squigulator-v0.5.0/squigulator"
TLDR_REF="/data/hirsam/tldr/ref/teref.human.fa"
TLDR_NONREF="/data/hirsam/tldr/ref/nonref.collection.hg38.chr.bed.gz"

SEED=42
READ_DEPTH=30         # total over both haplotypes (~15x each, as in the earlier pbsim3 runs)
HIFI_READ_LEN=15000   # mean read length, typical PacBio HiFi
PROCS=16

# ── Output files ─────────────────────────────────────────────────────────────
SV_REF_H1="${OUTPUT_DIR}/sv_ref_h1.fa"
SV_REF_H2="${OUTPUT_DIR}/sv_ref_h2.fa"
BOTH_REF="${OUTPUT_DIR}/both_ref.fa"
SIM_READS="${OUTPUT_DIR}/sim_reads.fa"   # squigulator -q output (FASTA, error-free)
CRAM="${OUTPUT_DIR}/mapped.cram"   # reference-compressed; decoding needs ${REF}
VCF="${OUTPUT_DIR}/sniffles.vcf"

# ─────────────────────────────────────────────────────────────────────────────

run_craftsv() {
    info "Running craftSV..."
    source "${CRAFTSV_VENV_PATH}/bin/activate"
    craftsv run "${CONFIG}" || die "craftsv run failed"
    deactivate
    test -f "${BED_H1}" -a -f "${BED_H2}" || die "craftSV truth BEDs not found in ${CRAFTSV_OUT}"
}

create_output_dir() {
    info "Creating output directory..."
    test -d "${OUTPUT_DIR}" && rm -rf "${OUTPUT_DIR}"
    mkdir -p "${OUTPUT_DIR}"
}

simulate_sv_visor() {
    info "Running VISOR HACk..."
    source "${VISOR_VENV_PATH}/bin/activate"

    VISOR HACk --seed ${SEED} \
        -b "${BED_H1}" \
        -g "${REF}" \
        -o "${OUTPUT_DIR}/visor_h1" || die "VISOR HACk haplotype 1 failed"

    VISOR HACk --seed ${SEED} \
        -b "${BED_H2}" \
        -g "${REF}" \
        -o "${OUTPUT_DIR}/visor_h2" || die "VISOR HACk haplotype 2 failed"

    deactivate

    # Flatten to single-line FASTA and rename sequences
    awk '/^>/ {if (seq) print seq; print; seq=""; next} {seq=seq $0} END {if (seq) print seq}' \
        "${OUTPUT_DIR}/visor_h1/h1.fa" > "${SV_REF_H1}" || die "awk h1 failed"
    awk '/^>/ {if (seq) print seq; print; seq=""; next} {seq=seq $0} END {if (seq) print seq}' \
        "${OUTPUT_DIR}/visor_h2/h1.fa" > "${SV_REF_H2}" || die "awk h2 failed"

    sed -i "1s/.*/\>h1/" "${SV_REF_H1}"
    sed -i "1s/.*/\>h2/" "${SV_REF_H2}"
    rm -r "${OUTPUT_DIR}/visor_h1" "${OUTPUT_DIR}/visor_h2"   # duplicates of SV_REF_H1/H2
}

# pbsim3 + ccs is overkill for perfect reads; squigulator samples error-free reads
# (-q) as a by-product of signal simulation. Only the read length distribution and
# depth matter here; the profile (-x) only affects the discarded signal. --ideal
# skips signal noise generation and --dwell-mean 1 emits one sample per base
# (~3.7x faster than the default 9). The signal goes to /dev/null as uncompressed
# ASCII SLOW5 (squigulator has no option to disable blow5 compression), since a
# genome-scale blow5 would be hundreds of GB.
simulate_reads_squigulator() {
    info "Simulating reads with squigulator..."
    cat "${SV_REF_H1}" "${SV_REF_H2}" > "${BOTH_REF}"

    ln -sf /dev/null "${OUTPUT_DIR}/squigulator.slow5"
    ${SQUIGULATOR} "${BOTH_REF}" \
        -x dna-r10-prom \
        -f ${READ_DEPTH} \
        -r ${HIFI_READ_LEN} \
        --seed ${SEED} \
        --ideal \
        --dwell-mean 1 \
        -t ${PROCS} \
        -o "${OUTPUT_DIR}/squigulator.slow5" \
        -q "${SIM_READS}" || die "squigulator failed"
    rm "${OUTPUT_DIR}/squigulator.slow5" "${BOTH_REF}"   # BOTH_REF = SV_REF_H1 + SV_REF_H2
}

align_reads() {
    info "Aligning reads with minimap2..."
    minimap2 -ax map-hifi -Y "${REF}" -t ${PROCS} --secondary=no "${SIM_READS}" \
        | samtools sort -@ 4 -O cram --reference "${REF}" -o "${CRAM}" || die "minimap2 failed"
    samtools index "${CRAM}" || die "samtools index failed"
    rm "${SIM_READS}"   # ~15 GB; the CRAM holds the same reads
}

variant_call_sniffles() {
    info "Running Sniffles2..."
    source "${SNIFFLES_VENV_PATH}/bin/activate"
    sniffles \
        --reference "${REF}" \
        --input "${CRAM}" \
        --vcf "${VCF}" \
        --minsvlen 49 \
        --allow-overwrite \
        --output-rnames || die "Sniffles2 failed"
    deactivate
    rm -f "${VCF}.gz" "${VCF}.gz.tbi"
    bgzip -c "${VCF}" > "${VCF}.gz"
    tabix -p vcf "${VCF}.gz"
}

run_tldr() {
    info "Running tldr..."
    conda run -n tldr_env tldr \
        -b "${CRAM}" \
        -e "${TLDR_REF}" \
        -r "${REF}" \
        -n "${TLDR_NONREF}" \
        -p ${PROCS} \
        --detail_output \
        -o "${OUTPUT_DIR}/tldr" || die "tldr failed"
}

# ── Main ─────────────────────────────────────────────────────────────────────
run_craftsv
create_output_dir
simulate_sv_visor
simulate_reads_squigulator
align_reads
variant_call_sniffles
# run_tldr

info "Done. Outputs in ${OUTPUT_DIR}"
info "  Sniffles2 VCF: ${VCF}.gz"
