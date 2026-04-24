#!/bin/bash

set -e
RED='\033[0;31m' ; GREEN='\033[0;32m' ; NC='\033[0m'
die() { echo -e "${RED}$1${NC}" >&2 ; exit 1 ; }
info() { echo -e "${GREEN}$1${NC}" >&2 ; }
info "$(date)"

# ── Paths ────────────────────────────────────────────────────────────────────
REF="/data/hirsam/data_craftsv/T2Tchm13/chr1.fa"

OUTPUT_DIR="/data/hirsam/data_craftsv/chr1_tr_pass15/validation_output"     # TODO: set this
BED_H1="/data/hirsam/data_craftsv/chr1_tr_pass15/output_craftsv/truth.h1.bed"
BED_H2="/data/hirsam/data_craftsv/chr1_tr_pass15/output_craftsv/truth.h2.bed"

VISOR_VENV_PATH="/install/VISOR/visor_env"
SNIFFLES_VENV_PATH="/data/install/sniffles_275"
PACBIO_CCS="/data/install/ccs_v6.4.0/ccs"
PBSIM3="/data/install/pbsim3-3.0.5/src/pbsim"
PBSIM3_DATA="/data/install/pbsim3-3.0.5/data"
TLDR_REF="/data/hirsam/tldr/ref/teref.human.fa"
TLDR_NONREF="/data/hirsam/tldr/ref/nonref.collection.hg38.chr.bed.gz"

SEED=42
READ_DEPTH=15
PASS_NUM=15 #3 #20
PROCS=8

# ── Output files ─────────────────────────────────────────────────────────────
SV_REF_H1="${OUTPUT_DIR}/sv_ref_h1.fa"
SV_REF_H2="${OUTPUT_DIR}/sv_ref_h2.fa"
BOTH_REF="${OUTPUT_DIR}/both_ref.fa"
SIM_READS="${OUTPUT_DIR}/sim_reads.fq.gz"
BAM="${OUTPUT_DIR}/mapped.bam"
VCF="${OUTPUT_DIR}/sniffles.vcf"

# ─────────────────────────────────────────────────────────────────────────────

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
}

simulate_reads_pbsim3() {
    info "Simulating reads with PBSIM3..."
    cat "${SV_REF_H1}" "${SV_REF_H2}" > "${BOTH_REF}"

    ${PBSIM3} --strategy wgs \
        --method qshmm \
        --qshmm "${PBSIM3_DATA}/QSHMM-RSII.model" \
        --depth ${READ_DEPTH} \
        --genome "${BOTH_REF}" \
        --seed ${SEED} \
        --pass-num ${PASS_NUM} \
        --accuracy-mean 1 \
        --accuracy-min 1 \
        --difference-ratio 0:0:0 \
        --prefix "${OUTPUT_DIR}/simulated_reads" || die "PBSIM3 failed"

    # ${PBSIM3} --strategy wgs \
    #     --method qshmm \
    #     --qshmm "${PBSIM3_DATA}/QSHMM-SEQUEL2.model" \
    #     --depth ${READ_DEPTH} \
    #     --genome "${BOTH_REF}" \
    #     --seed ${SEED} \
    #     --pass-num 15 \
    #     --accuracy-mean 0.999 \
    #     --accuracy-min 0.99 \
    #     --difference-ratio 22:45:33 \
    #     --prefix "${OUTPUT_DIR}/simulated_reads" || die "PBSIM3 failed"
        
    samtools merge "${OUTPUT_DIR}/merged_sim_reads.bam" \
        "${OUTPUT_DIR}"/simulated_reads_*.bam || die "samtools merge failed"
    rm "${OUTPUT_DIR}"/simulated_reads_*.bam*

    ${PACBIO_CCS} "${OUTPUT_DIR}/merged_sim_reads.bam" "${SIM_READS}" || die "CCS failed"
    rm "${OUTPUT_DIR}/merged_sim_reads.bam"
}

align_reads() {
    info "Aligning reads with minimap2..."
    minimap2 -ax map-hifi -Y "${REF}" -t ${PROCS} --secondary=no "${SIM_READS}" \
        | samtools sort -o "${BAM}" || die "minimap2 failed"
    samtools index "${BAM}" || die "samtools index failed"
}

variant_call_sniffles() {
    info "Running Sniffles2..."
    source "${SNIFFLES_VENV_PATH}/bin/activate"
    sniffles \
        --reference "${REF}" \
        --input "${BAM}" \
        --vcf "${VCF}" \
        --minsvlen 49 \
        --allow-overwrite \
        --output-rnames || die "Sniffles2 failed"
    deactivate
    bgzip -c "${VCF}" > "${VCF}.gz"
    tabix -p vcf "${VCF}.gz"
}

run_tldr() {
    info "Running tldr..."
    conda run -n tldr_env tldr \
        -b "${BAM}" \
        -e "${TLDR_REF}" \
        -r "${REF}" \
        -n "${TLDR_NONREF}" \
        -p ${PROCS} \
        --detail_output \
        -o "${OUTPUT_DIR}/tldr" || die "tldr failed"
}

# ── Main ─────────────────────────────────────────────────────────────────────
create_output_dir
simulate_sv_visor
simulate_reads_pbsim3
align_reads
# variant_call_sniffles
# run_tldr

info "Done. Outputs in ${OUTPUT_DIR}"
info "  Sniffles2 VCF: ${VCF}.gz"
info "  tldr table:    ${OUTPUT_DIR}/tldr*.table.txt"
