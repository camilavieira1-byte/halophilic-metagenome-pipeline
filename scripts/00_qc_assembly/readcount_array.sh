#!/bin/bash
#SBATCH --job-name=readcnt
#SBATCH --output=/ibex/project/c2233/phages_camila/logs/readcnt_%A_%a.out
#SBATCH --error=/ibex/project/c2233/phages_camila/logs/readcnt_%A_%a.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
set -eo pipefail
module load samtools
BASE=/ibex/project/c2233/phages_camila
OUT_DIR="$BASE/readcounts"; mkdir -p "$OUT_DIR"
mapfile -t BAMS < <(ls "$BASE"/mapping_bams/*.bam | sort)
B="${BAMS[$((SLURM_ARRAY_TASK_ID-1))]}"
S=$(basename "$B" .bam)
OUT="$OUT_DIR/${S}.txt"
[ -s "$OUT" ] && exit 0
read -r m u <<< "$(samtools idxstats "$B" | awk '{m+=$3; u+=$4} END {print m, u}')"
printf '%s\t%s\t%s\n' "$S" "$((m+u))" "$m" > "$OUT"
