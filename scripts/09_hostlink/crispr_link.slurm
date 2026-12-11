#!/bin/bash
#SBATCH --job-name=crispr_link
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --output=logs/crispr_link_%j.out
# Stage 1 of virus-host linking: CRISPR arrays in the MAG catalogue, then
# spacers searched against the vOTU catalogue.
#   in : derep_catalog.fna, shared_reference.fasta
#   out: mag_spacers.fa, spacer_hits.tsv
set -euo pipefail
: "${SALINE_BASE:?set SALINE_BASE to the project directory}"
cd "$SALINE_BASE"
mkdir -p logs

# MinCED comes from the crispr conda environment; BLAST+ 2.17.0 is a cluster
# module, not a conda package, so it is loaded here rather than installed.
module load blast/2.17.0 2>/dev/null || true
command -v makeblastdb >/dev/null || { echo "BLAST+ not on PATH" >&2; exit 1; }
blastn -version

for f in derep_catalog.fna shared_reference.fasta; do
  [[ -s $f ]] || { echo "missing input: $f" >&2; exit 1; }
done

# MinCED implements the CRISPR Recognition Tool algorithm. -spacers writes
# <prefix>_spacers.fa, one record per spacer, headers carrying the source
# sequence id, which in derep_catalog.fna is "<MAG>|<contig>".
minced -spacers derep_catalog.fna mag_crisprs.txt mag_crisprs.gff
# MinCED names the spacer file after one of its arguments depending on version,
# so find it rather than assuming
spf=$(ls -1t *_spacers.fa 2>/dev/null | head -1)
[[ -n "${spf:-}" ]] || { echo "minced wrote no *_spacers.fa" >&2; exit 1; }
mv "$spf" mag_spacers.fa
echo "spacers: $(grep -c '^>' mag_spacers.fa)"

makeblastdb -in shared_reference.fasta -dbtype nucl -out votu_db >/dev/null

# Short, near-exact matching: dust off and a word size below the spacer length,
# otherwise a 30-40 bp query is filtered or never seeded.
blastn -task blastn-short -query mag_spacers.fa -db votu_db \
       -dust no -word_size 7 -evalue 1 -perc_identity 90 \
       -max_target_seqs 1000 -num_threads "${SLURM_CPUS_PER_TASK:-8}" \
       -outfmt '6 qseqid sseqid pident length mismatch gapopen qlen evalue bitscore' \
       -out spacer_hits.tsv
echo "raw spacer hits: $(wc -l < spacer_hits.tsv)"
