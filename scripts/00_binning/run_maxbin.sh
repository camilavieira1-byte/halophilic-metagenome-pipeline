#!/bin/bash
#SBATCH --job-name=maxbin
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
set -euo pipefail
module load maxbin/2.2.7

d="$1"
cd "$d"
mkdir -p bins/maxbin

run_MaxBin.pl -contig eukrep_prok.fa \
              -abund mapping/depth.txt \
              -out bins/maxbin/bin \
              -thread 8 \
              -min_contig_length 1000
