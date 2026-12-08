#!/bin/bash
#SBATCH --job-name=megahit_SRRbatch133136143_part3
#SBATCH --output=megahit_SRRbatch133136143_part3_%j.out
#SBATCH --error=megahit_SRRbatch133136143_part3_%j.err
#SBATCH --time=10-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=512G
#SBATCH --partition=largemem

module load megahit

ERR_DIR=/ibex/project/c2233/halophiles_fastq/fastq/trimmed/SRR_batch133136143/SRR_batch133136143_part3
OUT=/ibex/project/c2233/halophiles_fastq/coassembly_SRRbatch133136143_part3_${SLURM_JOB_ID}_$(date +%Y%m%d_%H%M%S)
TMP=/ibex/project/c2233/halophiles_fastq/tmp/megahit_SRRbatch133136143_part3_${SLURM_JOB_ID}
mkdir -p "$TMP"

PE1=$(ls $ERR_DIR/*_1.trimmed.fastq.gz | sort | tr '\n' ',' | sed 's/,$//')
PE2=$(ls $ERR_DIR/*_2.trimmed.fastq.gz | sort | tr '\n' ',' | sed 's/,$//')

megahit -1 "$PE1" -2 "$PE2" -o "$OUT" --tmp-dir "$TMP" \
  --num-cpu-threads $SLURM_CPUS_PER_TASK \
  --min-contig-len 1000 

echo "Coassembly finished. Output in: $OUT"
