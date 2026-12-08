#!/bin/bash
#SBATCH --job-name=checkm_lineage_wf
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --time=3-00:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail
module load checkm/1.2.2

d="$1"
cd "$d" || exit 1

bins_dir="bins/dastool/dastool_DASTool_bins"
out_dir="bins/dastool/checkm_out"

# roda workflow completo (tree + lineage_set + analyze + qa)
checkm lineage_wf "$bins_dir" "$out_dir" -x fa --threads 8 --pplacer_threads 8

echo "CheckM lineage_wf concluído em $d → outputs em $out_dir"
