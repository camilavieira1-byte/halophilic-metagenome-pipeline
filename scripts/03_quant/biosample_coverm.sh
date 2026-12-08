#!/bin/bash
#SBATCH --job-name=bs_coverm
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=bs_coverm_%j.out
#SBATCH --error=bs_coverm_%j.err

module load coverm
which samtools coverm && coverm --version

set -eo pipefail
cd /ibex/project/c2233/phages_camila
mkdir -p biosample_bams

tail -n +2 biosample_runs.tsv | while IFS=$'\t' read -r BS N RUNS; do
  OUT="biosample_bams/${BS}.bam"
  [ -s "$OUT" ] && continue
  LIST=()
  for R in ${RUNS//;/ }; do
    for B in remapped_bams/${R}_vs_vOTU.bam; do [ -e "$B" ] && LIST+=("$B"); done
  done
  if   [ ${#LIST[@]} -eq 0 ]; then echo "WARNING no bam for $BS ($RUNS)"; continue
  elif [ ${#LIST[@]} -eq 1 ]; then ln -sf "../${LIST[0]}" "$OUT"
  else echo "merging $BS : ${#LIST[@]} bams"; samtools merge -@ 16 -f "$OUT" "${LIST[@]}"
  fi
done

ls biosample_bams/*.bam | wc -l

coverm contig \
  --bam-files biosample_bams/*.bam \
  --methods trimmed_mean covered_fraction \
  --min-covered-fraction 0 \
  --threads 16 \
  --output-file vOTU_biosample_breadth.tsv
