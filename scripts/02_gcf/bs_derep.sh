#!/bin/bash
#SBATCH --job-name=bs_derep
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH -o ${SALINE_BASE}/logs/bs_derep_%j.out
#SBATCH -e ${SALINE_BASE}/logs/bs_derep_%j.err
set -eo pipefail
BASE="${SALINE_BASE:?export SALINE_BASE to the data directory}"
source "$BASE/miniconda3/etc/profile.d/conda.sh"
conda activate bigscape
cd "$BASE"
export TMPDIR="$BASE/tmp_bigscape/job_${SLURM_JOB_ID}"
mkdir -p "$TMPDIR" logs bigscape_derep

bigscape dereplicate \
  -i "$BASE/bgc_gbk" \
  -o "$BASE/bigscape_derep" \
  --input-mode flat \
  --include-gbk region \
  --cutoff 0.98 \
  -c 32 \
  -l salinederep \
  -v

rm -rf "$TMPDIR"
