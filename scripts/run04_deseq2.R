#!/usr/bin/env Rscript

# ============================================================
# ANALISIS DE EXPRESION DIFERENCIAL CON DESeq2
# Comparacion: Control vs Epinefrina (Epi)
# ============================================================

# 1. RUTAS
INPUT_COUNT <- "/workspaces/your_first_marine_rnaseq/results/step03_featurecounts/MagGiga_gene_counts.txt"
INPUT_META  <- "/workspaces/your_first_marine_rnaseq/data/rna_seq/metadata.csv"
OUTPUT_DIR  <- "/workspaces/your_first_marine_rnaseq/results/step04_deseq2"

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Directorio para listas de genes
LIST_DIR <- file.path(OUTPUT_DIR, "gene_lists")
dir.create(LIST_DIR, showWarnings = FALSE)

# 2. CARGAR PAQUETES Y DATOS
library(DESeq2)

counts <- read.delim(
    INPUT_COUNT,
    comment.char = "#",
    check.names = FALSE
)

metadata <- read.csv(
    INPUT_META,
    sep = ";",
    stringsAsFactors = FALSE
)

# 3. PREPARAR MATRIZ DE CONTEOS
rownames(counts) <- counts$Geneid

count_matrix <- as.matrix(counts[, 7:ncol(counts)])

# Simplificar nombres de muestras
colnames(count_matrix) <- sub(
    "\\.sorted\\.bam$", "",
    basename(colnames(count_matrix))
)

# 4. ORDENAR METADATA
rownames(metadata) <- metadata$sample

metadata <- metadata[colnames(count_matrix), , drop = FALSE]

metadata$condition <- factor(
    metadata$condition,
    levels = c("control", "epi")
)

stopifnot(identical(rownames(metadata), colnames(count_matrix)))

# 5. CREAR OBJETO DE DESEQ2
dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = metadata,
    design = ~ condition
)

# Filtrar genes con muy baja expresion
dds <- dds[rowSums(counts(dds)) >= 10, ]

# 6. ANALISIS DE EXPRESION DIFERENCIAL
dds <- DESeq(dds)

# 7. EXTRAER RESULTADOS
res <- results(
    dds,
    contrast = c("condition", "epi", "control"),
    alpha = 0.05
)

res <- res[order(res$padj), ]

# Guardar resultados completos
write.csv(
    as.data.frame(res),
    file = file.path(OUTPUT_DIR, "DEG_Epi_vs_Control.csv")
)

# 8. FILTRAR GENES SIGNIFICATIVOS
res_df <- as.data.frame(res)

res_sig <- res_df[
    !is.na(res_df$padj) & res_df$padj < 0.05,
]

write.csv(
    res_sig,
    file = file.path(OUTPUT_DIR, "DEG_significant.csv")
)

# 9. CLASIFICAR GENES UP Y DOWN
# log2FoldChange positivo = mayor expresion en Epi
# log2FoldChange negativo = mayor expresion en Control

up_epi <- rownames(res_sig)[res_sig$log2FoldChange > 0]

down_epi <- rownames(res_sig)[res_sig$log2FoldChange < 0]

up_control <- down_epi
down_control <- up_epi

# 10. GUARDAR LISTAS DE GENES

write.table(
    up_epi,
    file = file.path(LIST_DIR, "up_epi.txt"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
)

write.table(
    down_epi,
    file = file.path(LIST_DIR, "down_epi.txt"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
)

write.table(
    up_control,
    file = file.path(LIST_DIR, "up_control.txt"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
)

write.table(
    down_control,
    file = file.path(LIST_DIR, "down_control.txt"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
)

# 11. TOP 10 GENES CON MAYOR CAMBIO DE EXPRESION

# Top 10 genes UP en Epi
top10_epi <- res_sig[
    order(res_sig$log2FoldChange, decreasing = TRUE),
][1:min(10, nrow(res_sig)), ]

# Top 10 genes UP en Control
top10_control <- res_sig[
    order(res_sig$log2FoldChange, decreasing = FALSE),
][1:min(10, nrow(res_sig)), ]

# Guardar resultados
write.csv(
    top10_epi,
    file = file.path(LIST_DIR, "top10_up_epi.csv")
)

write.csv(
    top10_control,
    file = file.path(LIST_DIR, "top10_up_control.csv")
)

# Mostrar resultados en pantalla
cat("\n========== TOP 10 GENES UP EN EPI ==========\n")
print(top10_epi[, c("log2FoldChange", "padj")])

cat("\n========== TOP 10 GENES UP EN CONTROL ==========\n")
print(top10_control[, c("log2FoldChange", "padj")])

# 12. RESUMEN
cat("\n========== RESULTADOS DE DESEQ2 ==========\n")

cat("Genes significativos:", nrow(res_sig), "\n")
cat("UP en Epi:", length(up_epi), "\n")
cat("DOWN en Epi:", length(down_epi), "\n")
cat("UP en Control:", length(up_control), "\n")
cat("DOWN en Control:", length(down_control), "\n")

cat("\nResultados guardados en:", OUTPUT_DIR, "\n")
cat("Listas de genes guardadas en:", LIST_DIR, "\n")

cat("\nAnalisis finalizado.\n")
