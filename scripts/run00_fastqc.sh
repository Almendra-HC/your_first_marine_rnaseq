#!/bin/bash

# ==========================================
# STEP 00: Quality control with FastQC
# ==========================================

# Paths
INPUT="/workspaces/your_first_marine_rnaseq/data/rna_seq"
OUTPUT="/workspaces/your_first_marine_rnaseq/results/step00_fastqc"

# Number of threads
THREADS=2

# Create output directory
mkdir -p "$OUTPUT"

# Run FastQC
echo "Running FastQC..."

fastqc "$INPUT"/*.fastq.gz \
    -o "$OUTPUT" \
    -t "$THREADS"

# Finish
echo "--------------------------------------"
echo "FastQC analysis completed!"
echo "Results are available in: $OUTPUT"
echo "--------------------------------------"
