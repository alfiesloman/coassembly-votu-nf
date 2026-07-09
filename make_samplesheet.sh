#!/bin/bash
# ============================================================
# make_samplesheet.sh — build samplesheet.csv for the pipeline
#
# Columns: sample_id,raw_r1,raw_r2,trimmed_r1,trimmed_r2
#   raw_*     → used for subsampling → mapping
#   trimmed_* → pooled for co-assembly
#
# Usage: bash make_samplesheet.sh > samplesheet.csv
# ============================================================
set -euo pipefail

RAW=/mnt/scratch/users/as3243/glucose_viromes/raw
TRIMMED=/mnt/scratch/users/as3243/glucose_viromes/data/trimmed

echo "sample_id,raw_r1,raw_r2,trimmed_r1,trimmed_r2"

for R1 in "${RAW}"/*_R1_001.fastq.gz; do
    SAMPLE=$(basename "$R1" _R1_001.fastq.gz)
    RAW_R1="${RAW}/${SAMPLE}_R1_001.fastq.gz"
    RAW_R2="${RAW}/${SAMPLE}_R2_001.fastq.gz"
    TRIM_R1="${TRIMMED}/${SAMPLE}_R1_trimmed.fastq.gz"
    TRIM_R2="${TRIMMED}/${SAMPLE}_R2_trimmed.fastq.gz"

    # sanity: warn to stderr if a trimmed file is missing
    for f in "$RAW_R2" "$TRIM_R1" "$TRIM_R2"; do
        [ -f "$f" ] || echo "WARNING: missing $f" >&2
    done

    echo "${SAMPLE},${RAW_R1},${RAW_R2},${TRIM_R1},${TRIM_R2}"
done
