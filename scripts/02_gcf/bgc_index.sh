#!/bin/bash
#SBATCH --job-name=bgc_index
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH -o ${SALINE_BASE}/logs/bgc_index_%j.out
#SBATCH -e ${SALINE_BASE}/logs/bgc_index_%j.err
set -eo pipefail
module load bwa samtools
cd ${SALINE_BASE}
bwa index bgc_reps.fna
samtools faidx bgc_reps.fna
ls -lh bgc_reps.fna*
