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
if ls bins/metabat/*.fa 1> /dev/null 2>&1; then
  inputs+=($(ls bins/metabat/*.fa))
  labels+=("metabat")
fi

# MaxBin2
if ls bins/maxbin/*.fasta 1> /dev/null 2>&1; then
  inputs+=($(ls bins/maxbin/*.fasta))
  labels+=("maxbin")
fi

# CONCOCT
if ls bins/concoct/bins/*.fa 1> /dev/null 2>&1; then
  inputs+=($(ls bins/concoct/bins/*.fa))
  labels+=("concoct")
fi

input_str=$(IFS=,; echo "${inputs[*]}")
label_str=$(IFS=,; echo "${labels[*]}")

if [ -n "$input_str" ]; then
  DAS_Tool -i "$input_str" \
           -l "$label_str" \
           -c eukrep_prok.fa \
           -o bins/dastool/dastool \
           --threads 8
else
  echo "Nenhum bin encontrado em $d, pulando..."
fi
