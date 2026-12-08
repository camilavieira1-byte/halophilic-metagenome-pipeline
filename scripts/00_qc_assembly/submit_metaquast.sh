#!/bin/bash
cd ${READS_BASE}/coassemblies_all

module purge
module load quast/5.2.0

for d in coassembly_*; do
  fasta="$d/eukrep_prok.fa"
  [[ -f "$fasta" ]] || continue

  sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=metaquast_$(basename $d)
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=$d/metaquast.out
#SBATCH --error=$d/metaquast.err

module purge
module load quast/5.2.0

metaquast.py $fasta -o $d/metaquast_prok --threads \$SLURM_CPUS_PER_TASK --min-contig 1000 --labels $(basename $d) --silent
EOF

done
