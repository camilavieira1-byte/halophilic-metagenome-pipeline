#!/bin/bash
#SBATCH --job-name=eukrep_ERR1662
#SBATCH --output=eukrep_ERR1662_%j.out
#SBATCH --error=eukrep_ERR1662_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=batch

# Activate your conda environment with EukRep
source /ibex/sw/rl9c/seqkit/2.10.1/rl9.4_conda3/Miniconda3/bin/activate eukrep

# Input assembly (ERR1662 contigs)
ASSEMBLY=/ibex/project/c2233/halophiles_fastq/coassembly_ERR1662_42407364_20251118_142315/final.contigs.fa

# Output directory
OUTDIR=/ibex/project/c2233/halophiles_fastq/eukrep_ERR1662_${SLURM_JOB_ID}
mkdir -p "$OUTDIR"

# Run EukRep
EukRep -i "$ASSEMBLY" -o "$OUTDIR/euk_contigs.fa" --prokarya "$OUTDIR/prok_contigs.fa" --min 1000 -m balanced -ff

echo "Eukaryotic contigs: $OUTDIR/euk_contigs.fa"
echo "Prokaryotic contigs: $OUTDIR/prok_contigs.fa"
