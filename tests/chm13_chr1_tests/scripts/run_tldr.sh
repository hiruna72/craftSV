#!/bin/bash

set -e
RED='\033[0;31m' ; GREEN='\033[0;32m' ; NC='\033[0m'
die() { echo -e "${RED}$1${NC}" >&2 ; exit 1 ; }
info() { echo -e "${GREEN}$1${NC}" >&2 ; }
info "$(date)"

# ── Paths ────────────────────────────────────────────────────────────────────
REF="/genome/hs1.fa"

OUTPUT_DIR="/data/hirsam/data_craftsv/MEI_HG002_HS1"     # TODO: set this

TLDR_REF="/data/hirsam/tldr/ref/teref.human.fa"
TLDR_NONREF="/data/hirsam/tldr/ref/nonref.collection.hg38.chr.bed.gz"
PROCS=8

BAM="/data/hirsam/data_craftsv/MEI_HG002_HS1/HG002_ont.hs1.minimap2.whatshap.sorted.haplotagged.bam"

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
# measure time taken by tldr
start_time=$(date +%s)
run_tldr
end_time=$(date +%s)
elapsed=$((end_time - start_time))
info "tldr finished in ${elapsed} seconds"

