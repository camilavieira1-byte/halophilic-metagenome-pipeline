#!/bin/bash
#SBATCH --job-name=cov_jgi
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail

module load metabat/2.15   # necessário para jgi_summarize_bam_contig_depths

d="$1"   # coassembly directory: coassembly_*
cd "$d"

ref="eukrep_prok.fa"
[ -f "$ref" ] || { echo "Missing $ref in $d"; exit 1; }

mkdir -p mapping

# Gera matriz de cobertura
jgi_summarize_bam_contig_depths --outputDepth mapping/depth.txt mapping/*.bam
