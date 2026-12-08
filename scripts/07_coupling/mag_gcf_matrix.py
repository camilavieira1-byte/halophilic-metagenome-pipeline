#!/usr/bin/env python3
import numpy as np, pandas as pd
from collections import defaultdict

import os
BASE = os.environ.get("SALINE_BASE", ".")
READS = os.environ.get("READS_BASE", ".")
MAP  = os.path.join(READS, "coassemblies_all/mag_contig_map_final.tsv")

print("loading contig map...", flush=True)
m = pd.read_csv(MAP, sep="\t", header=None, names=["key", "mag"])
# key is "<MAG>|<contig>"; MAG name begins with its assembly
m["contig"] = m["key"].str.rsplit("|", n=1).str[1]
m["assembly"] = m["mag"].str.split("__").str[0]
by_ac = dict(zip(zip(m["assembly"], m["contig"]), m["mag"]))
print(f"  contigs mapped to MAGs: {len(by_ac):,}")

a = pd.read_csv(f"{BASE}/bgc_gcf_assignments.tsv", sep="\t", dtype=str)
print(f"BGC regions: {len(a):,}")
a["mag"] = [by_ac.get((asm, ctg)) for asm, ctg in zip(a.assembly, a.contig)]
hit = a.dropna(subset=["mag"])
print(f"  BGCs inside a MAG: {len(hit):,} ({100*len(hit)/len(a):.1f}%)")
print(f"  MAGs carrying >=1 BGC: {hit.mag.nunique():,} of 2029")

tax = pd.read_csv(f"{BASE}/../halophiles_fastq/coassemblies_all/../../phages_camila/mag_taxonomy_r232.tsv",
                  sep="\t") if False else None

for cut in ("0.3", "0.5", "0.7"):
    col = f"GCF_c{cut}"
    sub = hit[hit[col] != ""]
    pairs = defaultdict(set)
    for mag, g in zip(sub.mag, sub[col]):
        pairs[mag].add(g)
    mags = sorted(pairs)
    gcfs = sorted({g for s in pairs.values() for g in s})
    M = np.zeros((len(gcfs), len(mags)), dtype=np.int8)
    gi = {g: i for i, g in enumerate(gcfs)}
    for j, mag in enumerate(mags):
        for g in pairs[mag]:
            M[gi[g], j] = 1
    out = f"{BASE}/mag_gcf_presence_c{cut}.tsv.gz"
    pd.DataFrame(M, index=gcfs, columns=mags).to_csv(out, sep="\t", compression="gzip")
    per_mag = M.sum(axis=0); per_gcf = M.sum(axis=1)
    print(f"\ncutoff {cut}: {len(gcfs):,} GCFs x {len(mags):,} MAGs")
    print(f"  GCFs per MAG : median {np.median(per_mag):.0f} range {per_mag.min()}-{per_mag.max()}")
    print(f"  MAGs per GCF : median {np.median(per_gcf):.0f} range {per_gcf.min()}-{per_gcf.max()}")
    for k in (2, 5, 10):
        print(f"  GCFs in >= {k:>2} MAGs: {(per_gcf >= k).sum():,}")
    print(f"  wrote {out}")
