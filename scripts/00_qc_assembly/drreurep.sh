#!/bin/bash
#SBATCH --job-name=eukrep_DRR
#SBATCH --output=eukrep_%j.out
#SBATCH --error=eukrep_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=batch

# Activate your conda environment with EukRep
# seqkit must be on PATH eukrep

# Input assembly (DRR contigs)
ASSEMBLY=${READS_BASE}/coassembly_DRR_42369899_20251117_101947_894925190/final.contigs.fa

# Output directory
OUTDIR=${READS_BASE}/eukrep_DRR_${SLURM_JOB_ID}
mkdir -p "$OUTDIR"

# Run EukRep
EukRep -i "$ASSEMBLY" -o "$OUTDIR/euk_contigs.fa" --prokarya "$OUTDIR/prok_contigs.fa" --min 1000 -m balanced -ff

echo "Eukaryotic contigs: $OUTDIR/euk_contigs.fa"
echo "Prokaryotic contigs: $OUTDIR/prok_contigs.fa"
