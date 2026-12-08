#!/bin/bash
#SBATCH --job-name=as95
#SBATCH --array=1-20%10
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=200G
#SBATCH --output=logs/as95_%A_%a.out
#SBATCH --error=logs/as95_%A_%a.err

module load antismash/8.0.4
set -eo pipefail
cd /ibex/project/c2233/phages_camila
export TMPDIR=/ibex/project/c2233/phages_camila/tmp_antismash
mkdir -p "$TMPDIR"

P=$(printf "%03d" "$SLURM_ARRAY_TASK_ID")
FA=split95/filtered.part_${P}.fa
OUT=antismash_outputs/coassembly_SRRbatch93394_42652834_20251125_132209_eukrep_prok_part${P}
[ -s "$OUT/index.html" ] && { echo "done part $P"; exit 0; }

antismash --genefinding-tool prodigal-m --minlength 5000 --cpus 16 \
  --output-dir "$OUT" --output-basename "part${P}" "$FA"
