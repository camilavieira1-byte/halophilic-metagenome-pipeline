#!/bin/bash
#SBATCH --job-name=rarefy
#SBATCH --output=/ibex/project/c2233/phages_camila/logs/rare_%A_%a.out
#SBATCH --error=/ibex/project/c2233/phages_camila/logs/rare_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
set -eo pipefail
module load samtools coverm
BASE=/ibex/project/c2233/phages_camila
WHICH="$1"
case "$WHICH" in
  votu) SRC="$BASE/remapped_bams"; SUF="_vs_vOTU" ;;
  gcf)  SRC="$BASE/bgc_bams";      SUF="" ;;
  *) echo "usage: rarefy_cov.sh votu|gcf"; exit 1 ;;
esac
OUT_DIR="$BASE/${WHICH}_rarefied"; mkdir -p "$OUT_DIR"

mapfile -t ROWS < <(tail -n +2 "$BASE/run_subsample.tsv")
ROW="${ROWS[$((SLURM_ARRAY_TASK_ID-1))]}"
RUN=$(echo "$ROW" | cut -f1); FRAC=$(echo "$ROW" | cut -f2)
B="$SRC/${RUN}${SUF}.bam"
OUT="$OUT_DIR/${RUN}.tsv"
[ -s "$OUT" ] && exit 0
[ -f "$B" ] || { echo "missing $B"; exit 1; }

SCRATCH="${TMPDIR:-/tmp}/rare_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$SCRATCH"; export TMPDIR="$SCRATCH"
trap 'rm -rf "$SCRATCH"' EXIT

FR=$(printf '%.4f' "$FRAC")
samtools view -b -s "42${FR#0}" -@ 2 "$B" > "$SCRATCH/s.bam"
samtools index "$SCRATCH/s.bam"
coverm contig -b "$SCRATCH/s.bam" -m mean covered_fraction \
  --min-read-percent-identity 0.95 --min-read-aligned-percent 0.75 \
  --min-covered-fraction 0 --threads 4 -o "$OUT"
