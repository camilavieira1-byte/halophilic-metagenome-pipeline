#!/bin/bash
#SBATCH --job-name=megahit_ERRbatch030405
#SBATCH --output=megahit_ERRbatch030405_%j.out
#SBATCH --error=megahit_ERRbatch030405_%j.err
#SBATCH --time=10-00:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=512G
#SBATCH --partition=batch

module load megahit

# Directory containing merged batches 03, 04, and 05
ERR_DIR=/ibex/project/c2233/halophiles_fastq/ERR_trimmed_all/ERR_batch030405

# Output directory
OUT=/ibex/project/c2233/halophiles_fastq/coassembly_ERRbatch030405_${SLURM_JOB_ID}_$(date +%Y%m%d_%H%M%S)

# Temporary directory
TMP=/ibex/project/c2233/halophiles_fastq/tmp/megahit_ERRbatch030405_${SLURM_JOB_ID}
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
  --min-contig-len 1000 

echo "Coassembly finished. Output in: $OUT"
