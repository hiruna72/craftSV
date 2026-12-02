#!/bin/bash

#PBS -P <PROJECT>
#PBS -l storage=gdata/<PROJECT>+scratch/<PROJECT>+gdata/if89
#PBS -q gpuvolta
#PBS -l ncpus=12
#PBS -l ngpus=1
#PBS -l mem=64gb
#PBS -l walltime=01:00:00
#PBS -l wd
#PBS -l jobfs=10gb

die() {
    echo "[VEP SV: $(date +'%Y-%m-%d %H:%M:%S')]" "$1" >&2
    exit 1
}

module use -a /g/data/if89/apps/modulefiles
module load deepvariant-gpu/1.10.0


BAM="/g/data/<PROJECT>/<USER>/data_craftsv/chr1_tr/validation_output/mapped.bam"
REF="/g/data/<PROJECT>/<USER>/data_craftsv/T2Tchm13/chr1.fa"
OUTPUT_DIR="/g/data/<PROJECT>/<USER>/data_craftsv/chr1_tr/deepvariant_out_run0"


run_deepvariant \
  --model_type=PACBIO \
  --ref="${REF}" \
  --reads="${BAM}" \
  --output_vcf="${OUTPUT_DIR}/chr1_l1_deepvariant.vcf.gz" \
  --output_gvcf="${OUTPUT_DIR}/chr1_l1_deepvariant.g.vcf.gz" \
  --regions=chr1 \
  --num_shards=1 || die "DeepVariant failed"
