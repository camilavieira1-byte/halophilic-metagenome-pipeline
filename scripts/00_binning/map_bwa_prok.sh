#!/bin/bash
#SBATCH --job-name=map_bwa_prok
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail

module load bwa
module load samtools

d="$1"   # coassembly directory: coassembly_*

ref="$d/eukrep_prok.fa"
[ -f "$ref" ] || { echo "Missing $ref in $d"; exit 0; }

# Build BWA index once
[ -e "${ref}.bwt" ] || bwa index "$ref"

mkdir -p "$d/mapping"

# Loop through global manifest
while read sample r1 r2; do
  # Só processa linhas que pertencem a este coassembly
  case "$r1" in
    $d/*)
      [ -f "$r1" ] || { echo "Missing $r1"; continue; }
      [ -f "$r2" ] || { echo "Missing $r2"; continue; }

      bwa mem -t 8 "$ref" "$r1" "$r2" \
        | samtools sort -@ 8 -o "$d/mapping/${sample}.bam"
      samtools index "$d/mapping/${sample}.bam"
      samtools flagstat "$d/mapping/${sample}.bam" > "$d/mapping/${sample}.flagstat.txt"
      ;;
  esac
done < mapping_manifest.tsv
