#!/bin/bash
#SBATCH --job-name=concoct
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
set -euo pipefail
module load concoct/1.1.0

d="$1"
cd "$d"
mkdir -p bins/concoct

# Cobertura no formato que o CONCOCT espera
cut -f1,3- mapping/depth.txt > mapping/concoct_coverage.tsv

# Rodar CONCOCT
concoct --composition_file eukrep_prok.fa \
        --coverage_file mapping/concoct_coverage.tsv \
        -b bins/concoct/ \
        --threads 8

# Exportar FASTAs dos bins (se clustering_gt1000.csv estiver gerado)
if [ -f bins/concoct/clustering_gt1000.csv ]; then
  extract_bins.py --composition_file eukrep_prok.fa \
                  --clusters_file bins/concoct/clustering_gt1000.csv \
                  --output_path bins/concoct/bins
fi
