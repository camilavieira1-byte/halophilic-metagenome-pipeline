#!/bin/bash
#SBATCH --job-name=bgc_index
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH -o /ibex/project/c2233/phages_camila/logs/bgc_index_%j.out
#SBATCH -e /ibex/project/c2233/phages_camila/logs/bgc_index_%j.err
set -eo pipefail
module load bwa samtools
cd /ibex/project/c2233/phages_camila
bwa index bgc_reps.fna
samtools faidx bgc_reps.fna
ls -lh bgc_reps.fna*
