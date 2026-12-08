#!/bin/bash
#SBATCH --job-name=checkm_qa
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail
module load checkm/1.2.2   # usa a versão estável

d="$1"
cd "$d" || exit 1

out_dir="bins/dastool/checkm_out"
tree_dir="$out_dir/storage/tree"

# gera relatório tabular de completude e contaminação
checkm qa "$tree_dir" "$out_dir" -o 2 -f "$out_dir/checkm_qa.tsv"

echo "CheckM QA concluído em $d → $out_dir/checkm_qa.tsv"
