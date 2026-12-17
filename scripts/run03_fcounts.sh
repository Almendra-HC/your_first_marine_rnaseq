#!/bin/bash

# ============================================================
# FEATURECOUNTS - CUANTIFICACION DE GENES
# Proyecto: your_first_marine_rnaseq
#
# Entrada: BAM de HISAT2
# Anotacion: GFF3 original de NCBI
# Bibliotecas: single-end
# Strandness: unstranded
# Conteo: exones agrupados por gen
# ============================================================

set -Eeuo pipefail

# ------------------------------------------------------------
# 1. RUTAS DEL PROYECTO
# ------------------------------------------------------------

PROJECT="/workspaces/your_first_marine_rnaseq"

# BAMs de HISAT2
BAM_DIR="${PROJECT}/results/step02_hisat2"

# Anotacion original GFF3
INPUT_GFF="${PROJECT}/data/reference_genome/genomic.gff"

# Directorio de resultados
OUT_DIR="${PROJECT}/results/step03_featurecounts"
LOG_DIR="${OUT_DIR}/logs"

# ------------------------------------------------------------
# 2. PARAMETROS DE FEATURECOUNTS
# ------------------------------------------------------------

THREADS=2

# 0 = unstranded
# 1 = stranded
# 2 = reversely stranded
STRANDNESS=0

# Tipo de característica que se contará
FEATURE_TYPE="exon"

# Atributo que identifica los genes en el GFF3
GENE_ID_ATTRIBUTE="gene"

# Formato de anotación:
# GTF incluye formatos GFF compatibles
ANNOTATION_FORMAT="GFF"

# ------------------------------------------------------------
# 3. ARCHIVOS DE SALIDA
# ------------------------------------------------------------

OUTPUT_COUNTS="${OUT_DIR}/MagGiga_gene_counts.txt"
TEMP_COUNTS="${OUTPUT_COUNTS}.tmp"

LOG_FILE="${LOG_DIR}/featurecounts.log"

# ------------------------------------------------------------
# 4. PREPARAR DIRECTORIOS
# ------------------------------------------------------------

mkdir -p "$OUT_DIR" "$LOG_DIR"

# ------------------------------------------------------------
# 5. COMPROBAR HERRAMIENTAS
# ------------------------------------------------------------

for TOOL in featureCounts samtools; do

    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: No se encuentra la herramienta: $TOOL"
        exit 1
    fi

done

# ------------------------------------------------------------
# 6. COMPROBAR ANOTACION
# ------------------------------------------------------------

if [[ ! -s "$INPUT_GFF" ]]; then
    echo "ERROR: No se encuentra el GFF:"
    echo "$INPUT_GFF"
    exit 1
fi

# ------------------------------------------------------------
# 7. DETECTAR BAMs
# ------------------------------------------------------------

shopt -s nullglob

BAMS=("${BAM_DIR}"/*.bam)

if [[ ${#BAMS[@]} -eq 0 ]]; then
    echo "ERROR: No se encontraron BAMs en:"
    echo "$BAM_DIR"
    exit 1
fi

echo "BAMs detectados: ${#BAMS[@]}"

# Comprobar integridad de BAMs
for BAM in "${BAMS[@]}"; do

    echo "Comprobando $(basename "$BAM") ..."

    if [[ ! -s "$BAM" ]]; then
        echo "ERROR: BAM vacío: $BAM"
        exit 1
    fi

    if ! samtools quickcheck "$BAM"; then
        echo "ERROR: BAM con problemas: $BAM"
        exit 1
    fi

done

# ------------------------------------------------------------
# 8. COMPROBAR ATRIBUTOS DEL GFF3
# ------------------------------------------------------------

echo ""
echo "Comprobando atributos de los exones..."

awk -F '\t' '
$3=="exon" {
    total++

    if ($9 ~ /(^|;)gene=[^;]+/) {
        with_gene++
    } else {
        without_gene++
        if (without_gene <= 5) print "Exon sin gene:", $0
    }
}
END {
    print "Total de exones:", total
    print "Exones con gene:", with_gene
    print "Exones sin gene:", without_gene+0

    if (total == 0 || without_gene > 0) {
        exit 1
    }
}' "$INPUT_GFF" || {
    echo "ERROR: Hay exones sin el atributo gene."
    echo "Revisar la anotación antes de continuar."
    exit 1
}

# ------------------------------------------------------------
# 9. INFORMACION INICIAL
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo "INICIO DE FEATURECOUNTS"
echo "============================================================"

featureCounts -v

echo ""
echo "Anotación: $INPUT_GFF"
echo "Formato: $ANNOTATION_FORMAT"
echo "Número de muestras: ${#BAMS[@]}"
echo "Threads: $THREADS"
echo "Strandness: $STRANDNESS"
echo "Feature type: $FEATURE_TYPE"
echo "Gene ID attribute: $GENE_ID_ATTRIBUTE"
echo "Bibliotecas: single-end"
echo ""

# ------------------------------------------------------------
# 10. EJECUTAR FEATURECOUNTS
# ------------------------------------------------------------

echo "Procesando muestras..."

rm -f "$TEMP_COUNTS" "${TEMP_COUNTS}.summary"

featureCounts \
    -T "$THREADS" \
    -F "$ANNOTATION_FORMAT" \
    -s "$STRANDNESS" \
    -t "$FEATURE_TYPE" \
    -g "$GENE_ID_ATTRIBUTE" \
    -a "$INPUT_GFF" \
    -o "$TEMP_COUNTS" \
    "${BAMS[@]}" \
    2>&1 | tee "$LOG_FILE"

# ------------------------------------------------------------
# 11. VALIDAR RESULTADOS
# ------------------------------------------------------------

if [[ ! -s "$TEMP_COUNTS" ]]; then
    echo "ERROR: No se generó la matriz de conteos."
    exit 1
fi

mv "$TEMP_COUNTS" "$OUTPUT_COUNTS"

if [[ -s "${TEMP_COUNTS}.summary" ]]; then
    mv "${TEMP_COUNTS}.summary" "${OUTPUT_COUNTS}.summary"
else
    echo "ADVERTENCIA: No se encontró el resumen."
fi

# ------------------------------------------------------------
# 12. RESUMEN FINAL
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo "FEATURECOUNTS FINALIZADO"
echo "============================================================"

echo ""
echo "Matriz de conteos:"
echo "$OUTPUT_COUNTS"

echo ""
echo "Resumen de asignación:"
echo "${OUTPUT_COUNTS}.summary"

echo ""
echo "Número de genes cuantificados:"

awk -F '\t' '
!/^#/ && NR>2 {n++}
END {print n+0}
' "$OUTPUT_COUNTS"

echo ""
echo "Archivos generados:"
ls -lh "$OUTPUT_COUNTS"

if [[ -s "${OUTPUT_COUNTS}.summary" ]]; then
    ls -lh "${OUTPUT_COUNTS}.summary"
fi

echo ""
echo "Log:"
echo "$LOG_FILE"

echo ""
echo "Proceso terminado correctamente."
