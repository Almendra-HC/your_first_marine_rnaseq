#!/bin/bash

set -Eeuo pipefail

# ============================================================
# 1. INPUT FILES
# ============================================================

PROJECT_DIR="/workspaces/your_first_marine_rnaseq"

ASSEMBLY_DIR="${PROJECT_DIR}/results/step03_stringtie"

INPUT_ANNOTATION="${PROJECT_DIR}/data/reference_genome/genomic.gff"

# ============================================================
# 2. PARAMETERS
# ============================================================

THREADS=2

# ============================================================
# 3. OUTPUT DIRECTORIES
# ============================================================

OUTPUT_DIR="${PROJECT_DIR}/results/step03_stringtie"

LOG_DIR="${OUTPUT_DIR}/logs"

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

OUTPUT_GTF="${OUTPUT_DIR}/MagGiga_merged.gtf"

TEMP_GTF="${OUTPUT_DIR}/MagGiga_merged.tmp.gtf"

GTF_LIST="${OUTPUT_DIR}/gtf_list.txt"

LOG_FILE="${LOG_DIR}/stringtie_merge.log"

# ============================================================
# 4. LOGGING
# ============================================================

exec > >(tee -a "$LOG_FILE") 2>&1

echo "============================================================"
echo "STRINGTIE MERGE"
echo "Started: $(date)"
echo "============================================================"

# ============================================================
# 5. CHECK REQUIREMENTS
# ============================================================

if ! command -v stringtie &> /dev/null; then
    echo "ERROR: StringTie is not installed."
    exit 1
fi

if [[ ! -s "$INPUT_ANNOTATION" ]]; then
    echo "ERROR: Reference GFF not found."
    exit 1
fi

if [[ ! -d "$ASSEMBLY_DIR" ]]; then
    echo "ERROR: Assembly directory not found."
    exit 1
fi

echo "StringTie version:"
stringtie --version

# ============================================================
# 6. IDENTIFY INDIVIDUAL GTF FILES
# ============================================================

shopt -s nullglob

INPUT_GTF=("$ASSEMBLY_DIR"/*.gtf)

if [[ ${#INPUT_GTF[@]} -ne 6 ]]; then
    echo "ERROR: Expected 6 individual GTF files."
    echo "Found: ${#INPUT_GTF[@]}"
    exit 1
fi

for gtf in "${INPUT_GTF[@]}"; do

    if [[ ! -s "$gtf" ]]; then
        echo "ERROR: Empty GTF file: $gtf"
        exit 1
    fi

done

echo ""
echo "Input GTF files: ${#INPUT_GTF[@]}"

printf "%s\n" "${INPUT_GTF[@]}" > "$GTF_LIST"

cat "$GTF_LIST"

# ============================================================
# 7. RESUME CHECK
# ============================================================

if [[ -s "$OUTPUT_GTF" ]]; then

    echo ""
    echo "Merged GTF already exists."
    echo "Skipping merge."
    echo "Output: $OUTPUT_GTF"

    exit 0

fi

# Remove incomplete output from previous execution
rm -f "$TEMP_GTF"

# ============================================================
# 8. STRINGTIE MERGE
# ============================================================

echo ""
echo "Running StringTie merge..."
echo "Threads: $THREADS"

if stringtie --merge \
    -p "$THREADS" \
    -G "$INPUT_ANNOTATION" \
    -l MagGiga \
    -o "$TEMP_GTF" \
    "$GTF_LIST"; then

    if [[ -s "$TEMP_GTF" ]]; then

        mv "$TEMP_GTF" "$OUTPUT_GTF"

        echo ""
        echo "MERGE COMPLETED SUCCESSFULLY!"

    else

        echo "ERROR: Merge generated an empty GTF."
        exit 1

    fi

else

    echo "ERROR: StringTie merge failed."
    rm -f "$TEMP_GTF"
    exit 1

fi

# ============================================================
# 9. SUMMARY
# ============================================================

echo ""
echo "============================================================"
echo "FINAL SUMMARY"
echo "============================================================"

echo "Input assemblies: ${#INPUT_GTF[@]}"
echo "Output GTF: $OUTPUT_GTF"

TRANSCRIPTS=$(awk -F '\t' '$3=="transcript"{n++} END{print n+0}' "$OUTPUT_GTF")

GENES=$(awk -F '\t' '$3=="transcript"{
    if (match($9,/gene_id "[^"]+"/)) {
        id=substr($9,RSTART,RLENGTH)
        genes[id]=1
    }
}
END {
    for (id in genes) n++
    print n+0
}' "$OUTPUT_GTF")

echo "Genes: $GENES"
echo "Transcripts: $TRANSCRIPTS"

echo ""
echo "Finished: $(date)"
echo "============================================================"
