#!/bin/bash
#SBATCH --job-name=as95m13
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=200G
#SBATCH -o ${SALINE_BASE}/logs/as95min_%j.out
#SBATCH -e ${SALINE_BASE}/logs/as95min_%j.err
set -eo pipefail
module load antismash/8.0.4
BASE="${SALINE_BASE:?export SALINE_BASE to the data directory}"
cd "$BASE"
export TMPDIR="$BASE/tmp_antismash"
mkdir -p "$TMPDIR" logs
ASM=coassembly_SRRbatch93394_42652834_20251125_132209
IN="$BASE/split95/filtered.part_013.fa"
OUT="$BASE/antismash_outputs/${ASM}_eukrep_prok_part013"
rm -rf "$OUT"
antismash --minimal --genefinding-tool prodigal-m --minlength 5000 --cpus 16 \
          --output-dir "$OUT" "$IN"
