#!/bin/bash
# ============================================================================
# fastp_array.slurm -- read quality and adapter trimming
#
# fastp 0.23.2, default settings throughout: minimum Phred 15 with at most 40%
# low-quality bases, at most five ambiguous bases, a minimum retained length of
# 15 bp, and automatic adapter detection for paired-end reads. Only the thread
# count is set.
#
# Run from the directory holding the raw FASTQ files; outputs go to trimmed/
# alongside per-sample HTML and JSON reports.
#
# Submit with --array sized to the number of *_1.fastq.gz files present.
# ============================================================================
#SBATCH --job-name=fastp_array
#SBATCH --output=fastp_%A_%a.out
#SBATCH --error=fastp_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=1-1000           # adjust to the number of samples
#SBATCH --account=YOUR_SLURM_ACCOUNT

module load fastp

cd ${READS_BASE}/fastq
mkdir -p trimmed

# One line per R1 file; the array index selects the sample
ls *_1.fastq.gz > r1_list.txt

r1=$(sed -n "${SLURM_ARRAY_TASK_ID}p" r1_list.txt)
base=$(basename "$r1" _1.fastq.gz)
r2=${base}_2.fastq.gz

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
