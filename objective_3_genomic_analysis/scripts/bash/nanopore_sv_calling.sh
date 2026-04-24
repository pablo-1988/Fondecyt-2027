#!/usr/bin/env bash
# Oxford Nanopore SV calling: minimap2 alignment → Sniffles2.
# Assumes reads are already basecalled with Dorado (HAC mode).
# Usage: bash nanopore_sv_calling.sh <sample_id> <reads.fastq.gz> <reference.fa> <out_dir>

set -euo pipefail

SAMPLE="${1:?Usage: $0 <sample_id> <reads.fastq.gz> <ref.fa> <out_dir>}"
READS="${2:?}"
REF="${3:?}"
OUT="${4:?}"
THREADS="${5:-8}"

mkdir -p "$OUT/bam/ont" "$OUT/sv"

echo "=== minimap2 ONT alignment ==="
minimap2 -ax map-ont -t "$THREADS" \
    -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ONT" \
    "$REF" "$READS" \
    | samtools sort -@ "$THREADS" -o "$OUT/bam/ont/${SAMPLE}_ont.sorted.bam"

samtools index "$OUT/bam/ont/${SAMPLE}_ont.sorted.bam"

echo "=== Coverage check ==="
COV=$(samtools depth -a "$OUT/bam/ont/${SAMPLE}_ont.sorted.bam" | awk '{sum+=$3} END {print sum/NR}')
echo "  Mean coverage: ${COV}x"

echo "=== Sniffles2 SV calling ==="
sniffles \
    --input "$OUT/bam/ont/${SAMPLE}_ont.sorted.bam" \
    --reference "$REF" \
    --vcf "$OUT/sv/${SAMPLE}_sv.vcf.gz" \
    --snf "$OUT/sv/${SAMPLE}.snf" \
    --minsvlen 50 \
    --mapq 20 \
    --threads "$THREADS"

echo "Done: SVs → $OUT/sv/${SAMPLE}_sv.vcf.gz"
N_SV=$(bcftools stats "$OUT/sv/${SAMPLE}_sv.vcf.gz" | grep "^SN.*number of records" | cut -f4)
echo "  Total SVs called: $N_SV"
