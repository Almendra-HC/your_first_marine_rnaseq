#!/bin/bash

# ==========================================
# STEP 01: Quality control and trimming
# ==========================================

# Input and output directories
INPUT="/workspaces/your_first_marine_rnaseq/data/rna_seq"
OUTPUT="/workspaces/your_first_marine_rnaseq/results/step01_fastp"

# Parameters
THREADS=2
PHRED=20
TRIM_FRONT=5

# Create output directory
mkdir -p "$OUTPUT"

# Run fastp
echo "Running fastp..."

for FILE in "$INPUT"/*.fastq.gz; do

    SAMPLE=$(basename "$FILE" .fastq.gz)

    fastp \
        -i "$FILE" \
        -o "$OUTPUT/${SAMPLE}_trimmed.fastq.gz" \
        --trim_front1 "$TRIM_FRONT" \
        --qualified_quality_phred "$PHRED" \
        -w "$THREADS" \
        -h "$OUTPUT/${SAMPLE}_fastp.html" \
        -j "$OUTPUT/${SAMPLE}_fastp.json"

done

# Finish
echo "--------------------------------------"
echo "fastp analysis completed!"
echo "Results are available in: $OUTPUT"
echo "--------------------------------------"
