#!/bin/bash

#PBS -P <PROJECT>
#PBS -l storage=gdata/<PROJECT>+scratch/<PROJECT>+gdata/if89
#PBS -q normal
#PBS -l ncpus=16
#PBS -l mem=64gb
#PBS -l walltime=01:00:00
#PBS -l wd

module use -a /g/data/if89/shpcroot/modules
module load singularity
module load quay.io/biocontainers/clair3

BAM="/g/data/<PROJECT>/<USER>/data_craftsv/chr1_tr/validation_output/mapped.bam"
REF="/g/data/<PROJECT>/<USER>/data_craftsv/T2Tchm13/chr1.fa"
MODEL_DIR="/g/data/<PROJECT>/<USER>/clair3/models/hifi_sequel2"
OUTPUT_DIR="/g/data/<PROJECT>/<USER>/data_craftsv/chr1_tr/clair3_out_run0"


run_clair3.sh -b "${BAM}" -f "${REF}" -m "${MODEL_DIR}" -t 16 -p hifi -o "${OUTPUT_DIR}" --ctg_name chr1 --sample_name chr1_tr
