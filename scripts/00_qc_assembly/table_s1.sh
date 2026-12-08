#!/bin/bash
#SBATCH --job-name=tableS1
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=logs/tableS1_%j.out

set -u
SEQKIT=seqkit
CO=${READS_BASE}/coassemblies_all
OUT=${SALINE_BASE}

cd $CO
echo "coassemblies with contigs: $(ls -d coassembly_*/ | wc -l)"

$SEQKIT stats -a -T -j $SLURM_CPUS_PER_TASK \
  coassembly_*/final.contigs.fa \
  coassembly_*/eukrep_prok.fa \
  coassembly_*/eukrep_euk.fa \
  > $OUT/seqkit_all.tsv 2> $OUT/seqkit_all.err
echo "seqkit rows: $(wc -l < $OUT/seqkit_all.tsv)"
head -3 $OUT/seqkit_all.err 2>/dev/null

python3 - << 'PY'
import csv, collections
OUT = "${SALINE_BASE}"
CO  = "${READS_BASE}/coassemblies_all"

stats = {}
with open(f"{OUT}/seqkit_all.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        parts = r["file"].split("/")
        stats.setdefault(parts[0], {})[parts[-1]] = r

mags = collections.Counter()
with open(f"{CO}/all_mags.txt") as fh:
    for ln in fh:
        ln = ln.strip()
        if "__" in ln:
            mags[ln.split("__")[0]] += 1

def g(d, f, k):
    try:    return int(float(stats[d][f][k]))
    except Exception: return ""

rows = []
for d in sorted(stats):
    fc, pk, ek = "final.contigs.fa", "eukrep_prok.fa", "eukrep_euk.fa"
    rows.append(dict(
        coassembly   = d,
        contigs      = g(d, fc, "num_seqs"),
        total_bp     = g(d, fc, "sum_len"),
        n50          = g(d, fc, "N50"),
        max_len      = g(d, fc, "max_len"),
        prok_contigs = g(d, pk, "num_seqs"),
        prok_bp      = g(d, pk, "sum_len"),
        euk_contigs  = g(d, ek, "num_seqs"),
        euk_bp       = g(d, ek, "sum_len"),
        mags         = mags.get(d, 0)))

with open(f"{OUT}/table_s1_assembly.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
    w.writeheader(); w.writerows(rows)

tot = lambda k: sum(r[k] for r in rows if r[k] != "")
print(f"\nwrote table_s1_assembly.tsv : {len(rows)} coassemblies")
print(f"  total contigs   {tot('contigs'):,}")
print(f"  total length    {tot('total_bp')/1e9:.2f} Gb")
print(f"  prokaryotic     {tot('prok_bp')/1e9:.2f} Gb in {tot('prok_contigs'):,} contigs")
print(f"  MAGs accounted  {tot('mags')} of 2029")
ns = sorted(r["n50"] for r in rows if r["n50"] != "")
print(f"  N50 range       {min(ns):,} to {max(ns):,}, median {ns[len(ns)//2]:,}")
print("\n--- five lowest N50 ---")
for r in sorted(rows, key=lambda r: r["n50"] if r["n50"] != "" else 9e9)[:5]:
    print(f"  {r['coassembly'][:50]:52s} N50 {r['n50']:>7,}  MAGs {r['mags']:>4}")
print("\n--- coassemblies yielding no MAGs ---")
for r in rows:
    if r["mags"] == 0:
        print(f"  {r['coassembly'][:50]:52s} N50 {r['n50']:>7,}")
PY
