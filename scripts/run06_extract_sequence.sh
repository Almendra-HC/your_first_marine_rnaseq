#!/bin/bash

# ============================================================
# EXTRACCION DE SECUENCIAS FASTA A PARTIR DE UN GEN
# Busca el gen en el GFF y extrae sus secuencias desde el FASTA
# ============================================================

set -euo pipefail

# 1. RUTAS
INPUT_REF_GENOME="/workspaces/your_first_marine_rnaseq/data/reference_genome/MagGiga_genomic.fna"

INPUT_ANNOTATION="/workspaces/your_first_marine_rnaseq/data/reference_genome/genomic.gff"

OUTPUT_DIR="/workspaces/your_first_marine_rnaseq/results/step05_final"

# 2. COMPROBAR HERRAMIENTAS
if ! command -v bedtools &> /dev/null; then
    echo "ERROR: bedtools no esta instalado."
    exit 1
fi

# 3. COMPROBAR ARCHIVOS
if [[ ! -s "$INPUT_REF_GENOME" ]]; then
    echo "ERROR: No se encuentra el genoma FASTA."
    exit 1
fi

if [[ ! -s "$INPUT_ANNOTATION" ]]; then
    echo "ERROR: No se encuentra el archivo GFF."
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

# 4. INGRESAR IDENTIFICADOR DEL GEN
echo "============================================"
echo "       EXTRACCION DE SECUENCIA GENICA"
echo "============================================"

read -rp "Ingrese el ID del gen (ej. LOC109618020): " GENE_ID

if [[ -z "$GENE_ID" ]]; then
    echo "ERROR: No ingreso un identificador."
    exit 1
fi

# 5. CREAR ARCHIVOS TEMPORALES
TMP_DIR=$(mktemp -d)
trap 'rm -rf "$TMP_DIR"' EXIT

GENE_BED="$TMP_DIR/gene.bed"
EXON_BED="$TMP_DIR/exons.bed"

# 6. BUSCAR GEN EN EL GFF Y GENERAR BED
awk -F'\t' -v gene="$GENE_ID" '
BEGIN { OFS="\t" }
$3 == "gene" {
    if ($9 ~ ("(^|;)ID=gene-" gene "(;|$)")) {
        print $1, $4-1, $5, gene, 0, $7
        found=1
    }
}
END {
    if (!found) exit 1
}
' "$INPUT_ANNOTATION" > "$GENE_BED"

if [[ ! -s "$GENE_BED" ]]; then
    echo "ERROR: Gen $GENE_ID no encontrado en el GFF."
    exit 1
fi

# 7. EXTRAER SECUENCIA GENOMICA
bedtools getfasta \
    -fi "$INPUT_REF_GENOME" \
    -bed "$GENE_BED" \
    -s \
    -name \
    -fo "$OUTPUT_DIR/${GENE_ID}_genomic.fa"

# 8. BUSCAR EXONES DEL GEN
awk -F'\t' -v gene="$GENE_ID" '
BEGIN { OFS="\t" }
$3 == "exon" && $9 ~ ("(^|;)gene=" gene "(;|$)") {
    print $1, $4-1, $5, gene, 0, $7
}
' "$INPUT_ANNOTATION" > "$EXON_BED"

if [[ ! -s "$EXON_BED" ]]; then
    echo "ADVERTENCIA: No se encontraron exones para $GENE_ID."
    echo "Se extrajo solamente la secuencia genómica."
    exit 0
fi

# 9. ORDENAR EXONES SEGUN ORIENTACION DEL TRANSCRITO
STRAND=$(awk 'NR==1 {print $6}' "$GENE_BED")

if [[ "$STRAND" == "+" ]]; then
    sort -k2,2n "$EXON_BED" > "$TMP_DIR/exons_sorted.bed"
else
    sort -k2,2nr "$EXON_BED" > "$TMP_DIR/exons_sorted.bed"
fi

# 10. EXTRAER SECUENCIAS DE LOS EXONES
bedtools getfasta \
    -fi "$INPUT_REF_GENOME" \
    -bed "$TMP_DIR/exons_sorted.bed" \
    -s \
    -name \
    -fo "$TMP_DIR/exons.fa"

# 11. UNIR EXONES EN UN UNICO TRANSCRITO FASTA
awk -v gene="$GENE_ID" '
/^>/ { next }
{
    gsub(/[ \t\r]/, "")
    sequence = sequence $0
}
END {
    print ">" gene "_transcript"
    for (i=1; i<=length(sequence); i+=60)
        print substr(sequence, i, 60)
}
' "$TMP_DIR/exons.fa" > "$OUTPUT_DIR/${GENE_ID}_transcript.fa"

# 12. RESUMEN
echo ""
echo "============================================"
echo "           EXTRACCION FINALIZADA"
echo "============================================"

echo "Gen: $GENE_ID"
echo "Orientacion: $STRAND"
echo "Numero de exones: $(wc -l < "$EXON_BED")"

echo ""
echo "Archivos generados:"

echo "${GENE_ID}_genomic.fa"
echo "${GENE_ID}_transcript.fa"

echo ""
echo "Directorio de salida: $OUTPUT_DIR"

echo "============================================"
