#!/bin/bash
#SBATCH --job-name=dastool
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4-00:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail
source /home/vieiracd/miniconda3/etc/profile.d/conda.sh
conda activate dastool

d="$1"
cd "$d"
mkdir -p bins/dastool

inputs=()
labels=()

# MetaBAT2
if [ -f bins/metabat/metabat.tsv ]; then
  inputs+=("bins/metabat/metabat.tsv")
  labels+=("metabat")
fi

# MaxBin2
if [ -f bins/maxbin/maxbin.tsv ]; then
  inputs+=("bins/maxbin/maxbin.tsv")
  labels+=("maxbin")
fi

# CONCOCT
if [ -f bins/concoct/clustering_gt1000.csv ]; then
  inputs+=("bins/concoct/clustering_gt1000.csv")
  labels+=("concoct")
fi

input_str=$(IFS=,; echo "${inputs[*]}")
label_str=$(IFS=,; echo "${labels[*]}")

if [ -n "$input_str" ]; then
  DAS_Tool -i "$input_str" \
           -l "$label_str" \
           -c eukrep_prok.fa \
           -o bins/dastool/dastool \
           --threads 8 \
           --write_bins
else
  echo "Nenhum arquivo contig2bin encontrado em $d, pulando..."
fi
