#!/bin/bash
#SBATCH --job-name=megahit_SRRbatch205254256263265281
#SBATCH --output=megahit_SRRbatch205254256263265281_%j.out
#SBATCH --error=megahit_SRRbatch205254256263265281_%j.err
#SBATCH --time=10-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=512G
#SBATCH --partition=largemem

module load megahit

# Directory containing SRR205*, SRR254*, SRR256*, SRR263*, SRR265*, SRR281* files
ERR_DIR=/ibex/project/c2233/halophiles_fastq/fastq/trimmed/SRR_batch205254256263265281

# Output directory
OUT=/ibex/project/c2233/halophiles_fastq/coassembly_SRRbatch205254256263265281_${SLURM_JOB_ID}_$(date +%Y%m%d_%H%M%S)

# Temporary directory
TMP=/ibex/project/c2233/halophiles_fastq/tmp/megahit_SRRbatch205254256263265281_${SLURM_JOB_ID}
mkdir -p "$TMP"

# Build comma-separated lists of R1 and R2 files
PE1=$(ls $ERR_DIR/*_1.trimmed.fastq.gz | sort | tr '\n' ',' | sed 's/,$//')
PE2=$(ls $ERR_DIR/*_2.trimmed.fastq.gz | sort | tr '\n' ',' | sed 's/,$//')

# Run MEGAHIT
megahit \
  -1 "$PE1" \
  -2 "$PE2" \
  -o "$OUT" \
  --tmp-dir "$TMP" \
  --num-cpu-threads $SLURM_CPUS_PER_TASK \
  --min-contig-len 1000 \

echo "Coassembly finished. Output in: $OUT"
