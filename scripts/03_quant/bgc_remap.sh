#!/bin/bash
#SBATCH --job-name=bgc_map
#SBATCH --output=/ibex/project/c2233/phages_camila/logs/bgcmap_%A_%a.out
#SBATCH --error=/ibex/project/c2233/phages_camila/logs/bgcmap_%A_%a.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=batch
set -eo pipefail
module load samtools bwa coverm

BASE=/ibex/project/c2233/phages_camila
BAM_DIR="$BASE/mapping_bams"
OUT_DIR="$BASE/bgc_coverm_mean"
KEEP_DIR="$BASE/bgc_bams"
REF="$BASE/bgc_reps.fna"
mkdir -p "$OUT_DIR" "$KEEP_DIR" "$BASE/logs"

mapfile -t BAMS < <(ls "${BAM_DIR}"/*.bam | sort)
BAM_FILE="${BAMS[$((SLURM_ARRAY_TASK_ID-1))]}"
SAMPLE=$(basename "${BAM_FILE}" .bam)
OUT="$OUT_DIR/${SAMPLE}.tsv"
[ -s "$OUT" ] && { echo "already done: $SAMPLE"; exit 0; }

SCRATCH="${TMPDIR:-/tmp}/bgcmap_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$SCRATCH"; export TMPDIR="$SCRATCH"
trap 'rm -rf "$SCRATCH"' EXIT

samtools collate -u -O -@ 2 "${BAM_FILE}" | \
  samtools fastq -@ 2 -n - | \
  bwa mem -p -t 8 "${REF}" - 2> "$SCRATCH/bwa.log" | \
  samtools sort -@ 4 -o "$SCRATCH/${SAMPLE}.bam" -
samtools index "$SCRATCH/${SAMPLE}.bam"

coverm contig \
  -b "$SCRATCH/${SAMPLE}.bam" \
  -m mean trimmed_mean tpm covered_fraction \
  --min-read-percent-identity 0.95 \
  --min-read-aligned-percent 0.75 \
  --min-covered-fraction 0 \
  --threads 8 \
  -o "$OUT"

# keep primary mapped alignments only, so future metrics need no remapping
samtools view -b -F 0x904 -@ 4 "$SCRATCH/${SAMPLE}.bam" > "$KEEP_DIR/${SAMPLE}.bam"
samtools index "$KEEP_DIR/${SAMPLE}.bam"
echo "done: $SAMPLE"
