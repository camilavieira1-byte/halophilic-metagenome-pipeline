#!/bin/bash
#SBATCH --job-name=readcount
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH -o ${SALINE_BASE}/logs/readcount_%j.out
#SBATCH -e ${SALINE_BASE}/logs/readcount_%j.err
set -eo pipefail
module load samtools
cd ${SALINE_BASE}
echo -e "Run_ID\ttotal_reads\tmapped_reads" > run_read_counts.tsv
for b in mapping_bams/*.bam; do
  s=$(basename "$b" .bam)
  read -r m u <<< "$(samtools idxstats "$b" | awk '{m+=$3; u+=$4} END {print m, u}')"
  echo -e "${s}\t$((m+u))\t${m}" >> run_read_counts.tsv
done
wc -l run_read_counts.tsv
