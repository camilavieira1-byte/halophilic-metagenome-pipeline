#!/bin/bash
# ============================================================================
# fastp_array_missing.sh -- re-run of fastp for samples the first array missed
#
# Identical settings to fastp_array.slurm (fastp 0.23.2, defaults, -w 8); the
# only difference is that samples come from missing_samples.txt rather than a
# directory listing, and the line may be either a base name or a full R1
# filename.
#
# No --array directive: set it at submission to the line count of
# missing_samples.txt, e.g.
#   sbatch --array=1-$(wc -l < missing_samples.txt) fastp_array_missing.sh
# ============================================================================
#SBATCH --job-name=fastp_missing
#SBATCH --output=logs/fastp_missing_%A_%a.out
#SBATCH --error=logs/fastp_missing_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --account=YOUR_SLURM_ACCOUNT

module load fastp

mkdir -p logs

RAW_DIR=${READS_BASE}/fastq

line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" missing_samples.txt)

# Accept either a base name or a full R1 filename on each line
if [[ $line == *_1.fastq.gz ]]; then
    base=$(basename "$line" _1.fastq.gz)
    r1=${RAW_DIR}/$line
    r2=${RAW_DIR}/${base}_2.fastq.gz
else
    base=$line
    r1=${RAW_DIR}/${base}_1.fastq.gz
    r2=${RAW_DIR}/${base}_2.fastq.gz
fi

echo "Processing sample: $base"

if [[ -f $r2 ]]; then
    fastp -i $r1 -I $r2 \
          -o trimmed/${base}_1.trimmed.fastq.gz \
          -O trimmed/${base}_2.trimmed.fastq.gz \
          -h trimmed/${base}.html \
          -j trimmed/${base}.json \
          -w 8
else
    fastp -i $r1 \
          -o trimmed/${base}.trimmed.fastq.gz \
          -h trimmed/${base}.html \
          -j trimmed/${base}.json \
          -w 8
fi
