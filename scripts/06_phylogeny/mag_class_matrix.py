#!/usr/bin/env python3
import numpy as np, pandas as pd
from collections import defaultdict

import os
BASE = os.environ.get("SALINE_BASE", ".")
READS = os.environ.get("READS_BASE", ".")
MAP  = os.path.join(READS, "coassemblies_all/mag_contig_map_final.tsv")

m = pd.read_csv(MAP, sep="\t", header=None, names=["key", "mag"])
m["contig"] = m["key"].str.rsplit("|", n=1).str[1]
m["assembly"] = m["mag"].str.split("__").str[0]
by_ac = dict(zip(zip(m["assembly"], m["contig"]), m["mag"]))

a = pd.read_csv(f"{BASE}/bgc_gcf_assignments.tsv", sep="\t", dtype=str)
a["mag"] = [by_ac.get((asm, ctg)) for asm, ctg in zip(a.assembly, a.contig)]
hit = a.dropna(subset=["mag"]).copy()
print(f"BGCs in MAGs: {len(hit):,}  MAGs: {hit.mag.nunique():,}")

counts = defaultdict(lambda: defaultdict(int))
for mag, prod in zip(hit.mag, hit["product"]):
    for p in str(prod).split(";"):
        if p: counts[mag][p] += 1

mags = sorted(counts)
classes = sorted({p for d in counts.values() for p in d})
C = np.zeros((len(classes), len(mags)), dtype=np.int16)
ci = {c: i for i, c in enumerate(classes)}
for j, mg in enumerate(mags):
    for p, n in counts[mg].items():
        C[ci[p], j] = n
df = pd.DataFrame(C, index=classes, columns=mags)
df.to_csv(f"{BASE}/mag_class_counts.tsv.gz", sep="\t", compression="gzip")
print(f"classes x MAGs: {df.shape}")

pres = (C > 0)
per = pres.sum(axis=1)
print("\nclasses by number of MAGs carrying them (top 20):")
for c, n in sorted(zip(classes, per), key=lambda x: -x[1])[:20]:
    print(f"  {c:<28} {n:>5} MAGs ({100*n/len(mags):.1f}%)")
print(f"\nclasses per MAG: median {np.median(pres.sum(axis=0)):.0f} "
      f"range {pres.sum(axis=0).min()}-{pres.sum(axis=0).max()}")
print(f"classes in >= 20 MAGs: {(per >= 20).sum()} of {len(classes)}")
