#!/bin/bash

set -Eeuo pipefail

# ============================================================
# 1. INPUT FILES
# ============================================================

INPUT_ANNOTATION="/workspaces/your_first_marine_rnaseq/data/reference_genome/genomic.gff"

BAM_DIR="/workspaces/your_first_marine_rnaseq/results/step02_hisat2"

# ============================================================
# 2. PARAMETERS
# ============================================================

THREADS=2

# ============================================================
# 3. OUTPUT DIRECTORIES
# ============================================================

OUTPUT_DIR="/workspaces/your_first_marine_rnaseq/results/step03_stringtie"

LOG_DIR="${OUTPUT_DIR}/logs"

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

LOG_FILE="${LOG_DIR}/stringtie_$(date +%Y%m%d_%H%M%S).log"

# Save console output and errors in the main log
exec > >(tee -a "$LOG_FILE") 2>&1

# ============================================================
# 4. CHECK REQUIREMENTS
# ============================================================

echo "============================================================"
echo "STRINGTIE ASSEMBLY"
echo "Started: $(date)"
echo "============================================================"

if ! command -v stringtie &> /dev/null; then
    echo "ERROR: StringTie is not installed."
    exit 1
fi

if [[ ! -s "$INPUT_ANNOTATION" ]]; then
    echo "ERROR: Reference annotation not found."
    exit 1
fi

if [[ ! -d "$BAM_DIR" ]]; then
    echo "ERROR: BAM directory not found."
    exit 1
fi

echo "StringTie version:"
stringtie --version

# ============================================================
# 5. IDENTIFY BAM FILES
# ============================================================

shopt -s nullglob

INPUT_BAM=("$BAM_DIR"/*sorted.bam)

if [[ ${#INPUT_BAM[@]} -eq 0 ]]; then
    echo "ERROR: No BAM files found."
    exit 1
fi

echo ""
echo "BAM files found: ${#INPUT_BAM[@]}"
echo ""

# ============================================================
# 6. PROCESS SAMPLES
# ============================================================

PROCESSED=0
SKIPPED=0
FAILED=0

for bam in "${INPUT_BAM[@]}"; do

    base=$(basename "$bam" .sorted.bam)

    OUTPUT_GTF="${OUTPUT_DIR}/${base}.gtf"

    TEMP_GTF="${OUTPUT_DIR}/${base}.tmp.gtf"

    SAMPLE_LOG="${LOG_DIR}/${base}.log"

    echo "------------------------------------------------------------"
    echo "Sample: ${base}"
    echo "------------------------------------------------------------"

    # Check BAM file
    if [[ ! -s "$bam" ]]; then
        echo "ERROR: BAM file is empty: $bam"
        FAILED=$((FAILED + 1))
        continue
    fi

    # Check BAM integrity if samtools is available
    if command -v samtools &> /dev/null; then

        if ! samtools quickcheck -v "$bam"; then
            echo "ERROR: BAM integrity check failed."
            FAILED=$((FAILED + 1))
            continue
        fi

    fi

    # Resume: skip completed samples
    if [[ -s "$OUTPUT_GTF" ]]; then

        echo "Already completed. Skipping sample."
        SKIPPED=$((SKIPPED + 1))
        continue

    fi

    # Remove incomplete temporary output from previous run
    rm -f "$TEMP_GTF"

    echo "Running StringTie..."
    echo "Threads: $THREADS"

    # Run StringTie
    if stringtie "$bam" \
        -p "$THREADS" \
        -G "$INPUT_ANNOTATION" \
        -l "$base" \
        -o "$TEMP_GTF" \
        > "$SAMPLE_LOG" 2>&1; then

        # Check output
        if [[ -s "$TEMP_GTF" ]]; then

            # Move completed GTF to final destination
            mv "$TEMP_GTF" "$OUTPUT_GTF"

            echo "SUCCESS: ${base}"
            echo "Output: $OUTPUT_GTF"

            PROCESSED=$((PROCESSED + 1))

        else

            echo "ERROR: StringTie generated an empty GTF."
            FAILED=$((FAILED + 1))

        fi

    else

        echo "ERROR: StringTie failed for ${base}."
        echo "Check log: $SAMPLE_LOG"

        FAILED=$((FAILED + 1))

        cat "$SAMPLE_LOG"

        # Stop here. Restarting the script will resume
        # from the first sample without a completed GTF.
        exit 1

    fi

done

# ============================================================
# 7. FINAL SUMMARY
# ============================================================

echo ""
echo "============================================================"
echo "STRINGTIE ASSEMBLY SUMMARY"
echo "============================================================"

echo "Samples found:     ${#INPUT_BAM[@]}"
echo "Newly processed:   $PROCESSED"
echo "Previously done:   $SKIPPED"
echo "Failed:            $FAILED"

echo ""
echo "Output directory:"
echo "$OUTPUT_DIR"

echo ""
echo "Log file:"
echo "$LOG_FILE"

echo ""
echo "Finished: $(date)"

if [[ "$FAILED" -gt 0 ]]; then
    echo "WARNING: Some samples failed."
    exit 1
else
    echo "All samples completed successfully!"
fi

echo "============================================================"
