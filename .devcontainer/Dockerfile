
FROM mcr.microsoft.com/devcontainers/base:ubuntu-24.04

# Evitar preguntas durante la instalación
ENV DEBIAN_FRONTEND=noninteractive

# Herramientas de RNA-seq
RUN apt-get update && apt-get install -y \
    fastqc \
    fastp \
    hisat2 \
    samtools \
    stringtie \
    subread \
    r-base \
    r-bioc-deseq2 \
    wget \
    curl \
    unzip \
    gzip \
    pigz \
    nano \
    less \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# Volver a la configuración habitual
ENV DEBIAN_FRONTEND=dialog
