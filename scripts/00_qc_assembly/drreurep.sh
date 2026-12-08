#!/bin/bash
#SBATCH --job-name=eukrep_DRR
#SBATCH --output=eukrep_%j.out
#SBATCH --error=eukrep_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=batch

# Activate your conda environment with EukRep
source /ibex/sw/rl9c/seqkit/2.10.1/rl9.4_conda3/Miniconda3/bin/activate eukrep

# Input assembly (DRR contigs)
ASSEMBLY=/ibex/project/c2233/halophiles_fastq/coassembly_DRR_42369899_20251117_101947_894925190/final.contigs.fa

# Output directory
OUTDIR=/ibex/project/c2233/halophiles_fastq/eukrep_DRR_${SLURM_JOB_ID}
mkdir -p "$OUTDIR"

# Run EukRep
EukRep -i "$ASSEMBLY" -o "$OUTDIR/euk_contigs.fa" --prokarya "$OUTDIR/prok_contigs.fa" --min 1000 -m balanced -ff

echo "Eukaryotic contigs: $OUTDIR/euk_contigs.fa"
echo "Prokaryotic contigs: $OUTDIR/prok_contigs.fa"
