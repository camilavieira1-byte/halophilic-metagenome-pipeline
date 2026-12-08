#!/bin/bash
#SBATCH --job-name=bs_clust
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem=400G
#SBATCH -o /ibex/project/c2233/phages_camila/logs/bs_clust_%j.out
#SBATCH -e /ibex/project/c2233/phages_camila/logs/bs_clust_%j.err
set -eo pipefail
BASE=/ibex/project/c2233/phages_camila
source "$BASE/miniconda3/etc/profile.d/conda.sh"
conda activate bigscape
cd "$BASE"
export TMPDIR="$BASE/tmp_bigscape/clust_${SLURM_JOB_ID}"
mkdir -p "$TMPDIR" logs bigscape_cluster

bigscape cluster \
  -i "$BASE/bigscape_derep/representative_clusters" \
  -o "$BASE/bigscape_cluster" \
  --input-mode flat \
  -p "$BASE/pfam/Pfam-A.hmm" \
  -db "$BASE/bigscape_cluster/saline.db" \
  -m 4.0 \
  --classify category \
  --alignment-mode glocal \
  --gcf-cutoffs 0.3,0.5,0.7 \
  --include-singletons \
  --no-trees \
  -c 64 \
  -l saline \
  -v

rm -rf "$TMPDIR"
