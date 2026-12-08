#!/bin/bash
#SBATCH --job-name=eukrep_batch
#SBATCH --time=2-00:00:00
#SBATCH -N 1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=eukrep_batch.out
#SBATCH --error=eukrep_batch.err
#SBATCH --chdir=/ibex/project/c2233/halophiles_fastq/coassemblies_all

module purge
unset LD_LIBRARY_PATH

source /home/vieiracd/miniforge3/etc/profile.d/conda.sh
conda activate eukrep

for d in coassembly_*; do
  if [[ -f "$d/final.contigs.fa" ]]; then
    echo "Running EukRep on $d/final.contigs.fa ..."
    EukRep -i "$d/final.contigs.fa" \
           -o "$d/eukrep_euk.fa" \
           --prokarya "$d/eukrep_prok.fa" \
           -m balanced \
           --min 3000
  fi
done

conda deactivate
