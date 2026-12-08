#!/bin/bash
#SBATCH --job-name=convert_concoct
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail

d="$1"
cd "$d"

if [ -f bins/concoct/clustering_gt1000.csv ]; then
    tr ',' '\t' < bins/concoct/clustering_gt1000.csv > bins/concoct/concoct.tsv
    echo "Convertido: $d/bins/concoct/concoct.tsv"
else
    echo "Nenhum clustering_gt1000.csv encontrado em $d"
fi
