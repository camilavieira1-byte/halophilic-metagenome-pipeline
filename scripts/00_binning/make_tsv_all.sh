#!/bin/bash
#SBATCH --job-name=make_tsv
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail

# Função para converter FASTAs em contigs2bin.tsv
make_tsv () {
    folder=$1
    suffix=$2
    outfile=$3
    > "$outfile"
    for f in "$folder"/*"$suffix"; do
        [ -e "$f" ] || continue
        bin_id=$(basename "$f" "$suffix")
        while read -r line; do
            if [[ $line == ">"* ]]; then
                contig=${line#>}
                contig=${contig%% *}
                echo -e "${contig}\t${bin_id}" >> "$outfile"
            fi
        done < "$f"
    done
}

d="$1"
cd "$d"

# MetaBAT2
if ls bins/metabat/*.fa 1> /dev/null 2>&1; then
  make_tsv bins/metabat .fa bins/metabat/metabat.tsv
fi

# MaxBin2
if ls bins/maxbin/*.fasta 1> /dev/null 2>&1; then
  make_tsv bins/maxbin .fasta bins/maxbin/maxbin.tsv
fi

