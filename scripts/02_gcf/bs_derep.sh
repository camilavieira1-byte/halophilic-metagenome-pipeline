#!/bin/bash
#SBATCH --job-name=bs_derep
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH -o /ibex/project/c2233/phages_camila/logs/bs_derep_%j.out
#SBATCH -e /ibex/project/c2233/phages_camila/logs/bs_derep_%j.err
set -eo pipefail
BASE=/ibex/project/c2233/phages_camila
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
