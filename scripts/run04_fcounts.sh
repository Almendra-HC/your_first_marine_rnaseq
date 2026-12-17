#!/bin/bash

# ============================================================
# FEATURECOUNTS - CUANTIFICACION DE GENES
# Proyecto: your_first_marine_rnaseq
#
# Bibliotecas: single-end
# Strandness: unstranded
# Unidad de conteo: exones agrupados por gene_id
# ============================================================

set -Eeuo pipefail

# ------------------------------------------------------------
# 1. RUTAS DEL PROYECTO
# ------------------------------------------------------------

PROJECT="/workspaces/your_first_marine_rnaseq"

# Directorio de BAMs
BAM_DIR="${PROJECT}/results/step02_hisat2"

# Anotación combinada de StringTie
INPUT_GTF="${PROJECT}/results/step03_stringtie/MagGiga_merged.gtf"

# Directorio de resultados
OUT_DIR="${PROJECT}/results/step05_featurecounts"
LOG_DIR="${OUT_DIR}/logs"

# ------------------------------------------------------------
# 2. PARAMETROS DE FEATURECOUNTS
# ------------------------------------------------------------

THREADS=2

# Orientación de la biblioteca:
# 0 = unstranded
# 1 = stranded
# 2 = reversely stranded

STRANDNESS=0

# Tipo de característica que se contará
FEATURE_TYPE="exon"

# Atributo que identifica los genes en el GTF
# Ejemplo: gene_id "MagGiga.1";
GENE_ID_ATTRIBUTE="gene_id"

# ------------------------------------------------------------
# 3. ARCHIVOS DE SALIDA
# ------------------------------------------------------------

OUTPUT_COUNTS="${OUT_DIR}/MagGiga_gene_counts.txt"
TEMP_COUNTS="${OUTPUT_COUNTS}.tmp"

LOG_FILE="${LOG_DIR}/featurecounts.log"

# ------------------------------------------------------------
# 4. MUESTRAS
# ------------------------------------------------------------

BAMS=(
    "${BAM_DIR}/SRR11364037_12hpe.sorted.bam"
    "${BAM_DIR}/SRR11364038_6hpe.sorted.bam"
    "${BAM_DIR}/SRR11364039_3hpe.sorted.bam"
    "${BAM_DIR}/SRR11364041_control1.sorted.bam"
    "${BAM_DIR}/SRR11364042_control2.sorted.bam"
    "${BAM_DIR}/SRR11364043_control3.sorted.bam"
)

# ------------------------------------------------------------
# 5. PREPARAR DIRECTORIOS
# ------------------------------------------------------------

mkdir -p "$OUT_DIR" "$LOG_DIR"

# ------------------------------------------------------------
# 6. COMPROBAR HERRAMIENTAS
# ------------------------------------------------------------

for TOOL in featureCounts samtools; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: No se encuentra la herramienta: $TOOL"
        exit 1
    fi
done

# ------------------------------------------------------------
# 7. COMPROBAR ANOTACION
# ------------------------------------------------------------

if [[ ! -s "$INPUT_GTF" ]]; then
    echo "ERROR: GTF inexistente o vacío:"
    echo "$INPUT_GTF"
    exit 1
fi

# ------------------------------------------------------------
# 8. COMPROBAR BAMs
# ------------------------------------------------------------

for BAM in "${BAMS[@]}"; do

    if [[ ! -s "$BAM" ]]; then
        echo "ERROR: BAM inexistente o vacío:"
        echo "$BAM"
        exit 1
    fi

    if ! samtools quickcheck "$BAM"; then
        echo "ERROR: BAM con problemas:"
        echo "$BAM"
        exit 1
    fi

done

# ------------------------------------------------------------
# 9. INFORMACION INICIAL
# ------------------------------------------------------------

echo "============================================================"
echo "INICIO DE FEATURECOUNTS"
echo "============================================================"

featureCounts -v

echo ""
echo "Proyecto: $PROJECT"
echo "Anotación: $INPUT_GTF"
echo "Número de muestras: ${#BAMS[@]}"
echo "Threads: $THREADS"
echo "Strandness: $STRANDNESS"
echo "Feature type: $FEATURE_TYPE"
echo "Gene ID attribute: $GENE_ID_ATTRIBUTE"
echo "Tipo de biblioteca: single-end"
echo ""

# ------------------------------------------------------------
# 10. EJECUTAR FEATURECOUNTS
# ------------------------------------------------------------

echo "Procesando muestras..."

# Eliminar archivos temporales de ejecuciones anteriores
rm -f "$TEMP_COUNTS" "${TEMP_COUNTS}.summary"

featureCounts \
    -T "$THREADS" \
    -s "$STRANDNESS" \
    -t "$FEATURE_TYPE" \
    -g "$GENE_ID_ATTRIBUTE" \
    -a "$INPUT_GTF" \
    -o "$TEMP_COUNTS" \
    "${BAMS[@]}" \
    2>&1 | tee "$LOG_FILE"

# ------------------------------------------------------------
# 11. VALIDAR RESULTADOS
# ------------------------------------------------------------

if [[ ! -s "$TEMP_COUNTS" ]]; then
    echo "ERROR: featureCounts no generó una matriz válida."
    exit 1
fi

# Mover matriz temporal a su nombre definitivo
mv "$TEMP_COUNTS" "$OUTPUT_COUNTS"

# Mover resumen de asignación
if [[ -s "${TEMP_COUNTS}.summary" ]]; then
    mv "${TEMP_COUNTS}.summary" "${OUTPUT_COUNTS}.summary"
else
    echo "ADVERTENCIA: No se encontró el archivo summary."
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

awk 'BEGIN {FS="\t"} !/^#/ && NR>2 {n++} END {print n+0}' \
    "$OUTPUT_COUNTS"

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
