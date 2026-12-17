#!/bin/bash

# ==========================================
# STEP 02: Mapping with HISAT2
# ==========================================

# Input files
INPUT_REF_GENOME="/workspaces/your_first_marine_rnaseq/data/reference_genome/MagGiga_genomic.fna"
INPUT_READS_TRIMMED="/workspaces/your_first_marine_rnaseq/results/step01_fastp"

# Output directory
OUTPUT="/workspaces/your_first_marine_rnaseq/results/step02_hisat2"

# Parameters
THREADS=2

# Create output directory
mkdir -p "$OUTPUT"

# Build HISAT2 index
echo "Checking HISAT2 index..."

if [[ -s "$OUTPUT/genome_index.1.ht2" || \
      -s "$OUTPUT/genome_index.1.ht2l" ]]; then

    echo "HISAT2 index already exists. Skipping..."

else

    echo "Building genome index..."

    hisat2-build \
        -p "$THREADS" \
        "$INPUT_REF_GENOME" \
        "$OUTPUT/genome_index"

fi

# Mapping
echo "Running HISAT2..."

for FILE in "$INPUT_READS_TRIMMED"/*_trimmed.fastq.gz; do

    SAMPLE=$(basename "$FILE" _trimmed.fastq.gz)

    # Skip completed samples
    if [[ -s "$OUTPUT/${SAMPLE}.sorted.bam" && \
          -s "$OUTPUT/${SAMPLE}.sorted.bam.bai" ]]; then
        echo "$SAMPLE already completed. Skipping..."
        continue
    fi

    echo "Processing $SAMPLE..."

    hisat2 \
        -p "$THREADS" \
        -x "$OUTPUT/genome_index" \
        -U "$FILE" \
        2> "$OUTPUT/${SAMPLE}_summary.txt" | \
    samtools sort \
        -@ "$THREADS" \
        -o "$OUTPUT/${SAMPLE}.sorted.bam"

    samtools index "$OUTPUT/${SAMPLE}.sorted.bam"

done

# Finish
echo "--------------------------------------"
echo "HISAT2 mapping completed!"
echo "Results are available in: $OUTPUT"
echo "--------------------------------------"
