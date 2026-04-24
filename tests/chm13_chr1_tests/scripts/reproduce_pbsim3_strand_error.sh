#!/bin/bash
# Minimal reproducer for strand-specific homopolymer errors in PBSIM3
# when using --difference-ratio 0:0:0 --accuracy-mean 1 --accuracy-min 1
#
# Expected: zero mismatches/indels in aligned reads (perfect simulation)
# Observed: systematic indels in reverse-strand reads at poly-A/poly-T runs
#
# Requirements: pbsim3, ccs, minimap2, samtools
# Usage: bash reproduce_pbsim3_strand_error.sh

set -euo pipefail

OUTDIR="pbsim3_strand_error_repro2"
PACBIO_CCS="/data/install/ccs_v6.4.0/ccs"
PBSIM3="/data/install/pbsim3-3.0.5/src/pbsim"
PBSIM3_DATA="/data/install/pbsim3-3.0.5/data"

mkdir -p "$OUTDIR"

# ── Step 1: create a minimal synthetic reference with a poly-A run ────────────
# 200 bp ACGT repeat + 30 bp poly-A + 200 bp TGCA repeat
# Generated with python3 to avoid heredoc whitespace/encoding issues
python3 -c "
seq    = 'ACGT' * 50
polya  = 'T' * 30
flank2 = 'TGCA' * 50
full   = seq + polya + flank2
print('>chr_test')
for i in range(0, len(full), 60):
    print(full[i:i+60])
" > "$OUTDIR/ref.fa"

samtools faidx "$OUTDIR/ref.fa"
echo "Reference created: $(grep -v '^>' $OUTDIR/ref.fa | tr -d '\n' | wc -c) bp"
echo "  poly-A run at positions 201-230"

# ── Step 2: simulate with perfect accuracy and zero errors ────────────────────
echo ""
echo "Running PBSIM3 with --difference-ratio 0:0:0 --accuracy-mean 1..."
"$PBSIM3" \
    --strategy wgs \
    --method qshmm \
    --qshmm "${PBSIM3_DATA}/QSHMM-RSII.model" \
    --depth 30 \
    --genome "$OUTDIR/ref.fa" \
    --seed 42 \
    --pass-num 15 \
    --accuracy-mean 1 \
    --accuracy-min 1 \
    --difference-ratio 0:0:0 \
    --prefix "$OUTDIR/sim"

# ── Step 3: run CCS ───────────────────────────────────────────────────────────
echo "Running CCS..."
samtools merge -f "$OUTDIR/merged.bam" "$OUTDIR"/sim_*.bam
rm -f "$OUTDIR"/sim_*.bam "$OUTDIR"/sim_*.ref "$OUTDIR"/sim_*.maf.gz

"${PACBIO_CCS}" "$OUTDIR/merged.bam" "$OUTDIR/reads.fastq.gz"
rm -f "$OUTDIR/merged.bam"

# ── Step 4: align ─────────────────────────────────────────────────────────────
echo "Aligning with minimap2..."
minimap2 -ax map-hifi -Y "$OUTDIR/ref.fa" "$OUTDIR/reads.fastq.gz" \
    | samtools sort -o "$OUTDIR/mapped.bam"
samtools index "$OUTDIR/mapped.bam"

# ── Step 5: count mismatches/indels by strand ─────────────────────────────────
echo ""
echo "=== Mismatch/indel summary by strand ==="
echo "(Expected: 0 on both strands with --difference-ratio 0:0:0 --accuracy-mean 1)"
echo ""

FWD_INDELS=$(samtools view -F 16 "$OUTDIR/mapped.bam" \
    | awk '{for(i=12;i<=NF;i++) if($i~/^NM:i:/) print $i}' \
    | awk -F: '{sum+=$3} END {print sum+0}')

REV_INDELS=$(samtools view -f 16 "$OUTDIR/mapped.bam" \
    | awk '{for(i=12;i<=NF;i++) if($i~/^NM:i:/) print $i}' \
    | awk -F: '{sum+=$3} END {print sum+0}')

FWD_READS=$(samtools view -c -F 16 "$OUTDIR/mapped.bam")
REV_READS=$(samtools view -c -f 16 "$OUTDIR/mapped.bam")

echo "Forward reads : ${FWD_READS} reads, total NM = ${FWD_INDELS}"
echo "Reverse reads : ${REV_READS} reads, total NM = ${REV_INDELS}"
echo ""

if [ "$REV_INDELS" -gt "$FWD_INDELS" ]; then
    echo "REPRODUCED: reverse-strand reads have excess mismatches/indels"
    echo "            despite --difference-ratio 0:0:0 --accuracy-mean 1"
else
    echo "Could not reproduce: NM counts are symmetric"
fi

echo ""
echo "Outputs for IGV:"
echo "  Reference : $OUTDIR/ref.fa"
echo "  BAM       : $OUTDIR/mapped.bam"
echo ""
echo "In IGV: load ref.fa as genome, load mapped.bam,"
echo "  navigate to chr_test:195-240 (the poly-A run),"
echo "  colour alignments by strand — indels should appear only in reverse reads."