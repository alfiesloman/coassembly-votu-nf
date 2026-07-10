#!/bin/bash
# ============================================================
# make_samplesheet.sh — build samplesheet.csv (raw reads only)
#
# QC (fastp) now runs inside the pipeline, so only raw reads are needed.
#
# Columns: sample_id,raw_r1,raw_r2
#
# Usage: bash make_samplesheet.sh <raw_dir> > samplesheet.csv
# ============================================================
set -euo pipefail

RAW=${1:?Usage: make_samplesheet.sh <raw_dir> > samplesheet.csv}

echo "sample_id,raw_r1,raw_r2"

for R1 in "${RAW}"/*_R1_001.fastq.gz; do
    SAMPLE=$(basename "$R1" _R1_001.fastq.gz)
    RAW_R1="${RAW}/${SAMPLE}_R1_001.fastq.gz"
    RAW_R2="${RAW}/${SAMPLE}_R2_001.fastq.gz"

    [ -f "$RAW_R2" ] || echo "WARNING: missing $RAW_R2" >&2

    echo "${SAMPLE},${RAW_R1},${RAW_R2}"
done