#!/bin/bash
#SBATCH --job-name=metabat
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
set -euo pipefail
module load metabat/2.15

d="$1"
cd "$d"
mkdir -p bins/metabat

metabat2 -i eukrep_prok.fa \
         -a mapping/depth.txt \
         -o bins/metabat/bin \
         -t 8
