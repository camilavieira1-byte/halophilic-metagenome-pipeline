#!/bin/bash
#SBATCH --job-name=mag_map
#SBATCH --output=/ibex/project/c2233/phages_camila/logs/magmap_%A_%a.out
#SBATCH --error=/ibex/project/c2233/phages_camila/logs/magmap_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --partition=batch
set -eo pipefail
module load samtools bwa coverm

BASE=/ibex/project/c2233/phages_camila
REF=/ibex/project/c2233/phages_camila/derep_catalog.fna
OUT_DIR="$BASE/mag_coverm_mean"
mkdir -p "$OUT_DIR" "$BASE/logs"

mapfile -t BAMS < <(ls "$BASE"/mapping_bams/*.bam | sort)
BAM_FILE="${BAMS[$((SLURM_ARRAY_TASK_ID-1))]}"
SAMPLE=$(basename "${BAM_FILE}" .bam)
OUT="$OUT_DIR/${SAMPLE}.tsv"
[ -s "$OUT" ] && { echo "already done: $SAMPLE"; exit 0; }

SCRATCH="${TMPDIR:-/tmp}/magmap_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$SCRATCH"; export TMPDIR="$SCRATCH"
trap 'rm -rf "$SCRATCH"' EXIT

samtools collate -u -O -@ 2 "${BAM_FILE}" | \
  samtools fastq -@ 2 -n - | \
  bwa mem -p -t 16 "${REF}" - 2> "$SCRATCH/bwa.log" | \
  samtools sort -@ 4 -m 2G -o "$SCRATCH/${SAMPLE}.bam" -
samtools index "$SCRATCH/${SAMPLE}.bam"

coverm genome \
  -b "$SCRATCH/${SAMPLE}.bam" \
  --separator '|' \
  -m mean trimmed_mean relative_abundance covered_fraction \
  --min-read-percent-identity 0.95 \
  --min-read-aligned-percent 0.75 \
  --min-covered-fraction 0 \
  --threads 16 \
  -o "$OUT"

echo "done: $SAMPLE"
