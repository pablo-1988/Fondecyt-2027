#!/usr/bin/env bash
# QC + alignment pipeline for Illumina reads (run via Snakemake in production).
# Standalone script for single-sample testing.
# Usage: bash illumina_qc_alignment.sh <sample_id> <r1.fastq.gz> <r2.fastq.gz> <reference.fa> <out_dir>

set -euo pipefail

SAMPLE="${1:?Usage: $0 <sample_id> <r1> <r2> <ref> <out_dir>}"
R1="${2:?}"
R2="${3:?}"
REF="${4:?}"
OUT="${5:?}"
THREADS="${6:-8}"

mkdir -p "$OUT/qc" "$OUT/trimmed" "$OUT/bam"

echo "=== FastQC ==="
fastqc --threads "$THREADS" --outdir "$OUT/qc" "$R1" "$R2"

echo "=== Trimmomatic ==="
trimmomatic PE -threads "$THREADS" \
    "$R1" "$R2" \
    "$OUT/trimmed/${SAMPLE}_R1_paired.fastq.gz" "$OUT/trimmed/${SAMPLE}_R1_unpaired.fastq.gz" \
    "$OUT/trimmed/${SAMPLE}_R2_paired.fastq.gz" "$OUT/trimmed/${SAMPLE}_R2_unpaired.fastq.gz" \
    ILLUMINACLIP:TruSeq3-PE.fa:2:30:10:8:true LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

echo "=== BWA-MEM alignment ==="
bwa mem -t "$THREADS" \
    -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
    "$REF" \
    "$OUT/trimmed/${SAMPLE}_R1_paired.fastq.gz" \
    "$OUT/trimmed/${SAMPLE}_R2_paired.fastq.gz" \
    | samtools sort -@ "$THREADS" -o "$OUT/bam/${SAMPLE}.sorted.bam"

samtools index "$OUT/bam/${SAMPLE}.sorted.bam"

echo "=== Picard MarkDuplicates ==="
picard MarkDuplicates \
    I="$OUT/bam/${SAMPLE}.sorted.bam" \
    O="$OUT/bam/${SAMPLE}.markdup.bam" \
    M="$OUT/bam/${SAMPLE}.markdup_metrics.txt" \
    REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=LENIENT

samtools index "$OUT/bam/${SAMPLE}.markdup.bam"
samtools flagstat "$OUT/bam/${SAMPLE}.markdup.bam" > "$OUT/bam/${SAMPLE}.flagstat.txt"

echo "Done: $SAMPLE → $OUT/bam/${SAMPLE}.markdup.bam"
