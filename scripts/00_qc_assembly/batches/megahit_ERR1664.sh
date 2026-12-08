#!/bin/bash
#SBATCH --job-name=megahit_coassembly_ERR1664
#SBATCH --output=megahit_ERR1664_%j.out
#SBATCH --error=megahit_ERR1664_%j.err
#SBATCH --time=10-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=340G
#SBATCH --partition=batch

module load megahit

# Folder containing only ERR1664 trimmed files
ERR_DIR=/ibex/project/c2233/halophiles_fastq/ERR_trimmed_all/ERR1664_all

# Output directory (unique per job)
OUT=/ibex/project/c2233/halophiles_fastq/coassembly_ERR1664_${SLURM_JOB_ID}_$(date +%Y%m%d_%H%M%S)

# Temporary directory (unique per job)
TMP=/ibex/project/c2233/halophiles_fastq/tmp/megahit_ERR1664_${SLURM_JOB_ID}
mkdir -p "$TMP"

# Build comma-separated lists of R1 and R2 files (sorted to align pairs)
PE1=$(ls $ERR_DIR/*_1.trimmed.fastq.gz | sort | tr '\n' ',' | sed 's/,$//')
PE2=$(ls $ERR_DIR/*_2.trimmed.fastq.gz | sort | tr '\n' ',' | sed 's/,$//')

# Run MEGAHIT
megahit \
  -1 "$PE1" \
  -2 "$PE2" \
  -o "$OUT" \
  --tmp-dir "$TMP" \
  --num-cpu-threads $SLURM_CPUS_PER_TASK \
  --memory 340000 \
  --min-contig-len 1000

echo "Coassembly finished. Output in: $OUT"
