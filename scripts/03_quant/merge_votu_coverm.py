#!/usr/bin/env python3
import glob, os, sys
import numpy as np, pandas as pd

import os
BASE = os.environ.get("SALINE_BASE", ".")
files = sorted(glob.glob(f"{BASE}/votu_coverm_collated/*.tsv"))
print(f"files: {len(files)}")

first = pd.read_csv(files[0], sep="\t")
contigs = first.iloc[:, 0].values
n = len(contigs)
print(f"vOTU contigs: {n}")

samples = [os.path.basename(f)[:-4] for f in files]
mats = {m: np.zeros((n, len(files)), dtype=np.float32)
        for m in ("trimmed_mean", "tpm", "covered_fraction")}

bad = []
for j, f in enumerate(files):
    d = pd.read_csv(f, sep="\t")
    if len(d) != n or not np.array_equal(d.iloc[:, 0].values, contigs):
        bad.append(f); continue
    mats["trimmed_mean"][:, j]     = d.iloc[:, 1].values
    mats["tpm"][:, j]              = d.iloc[:, 2].values
    mats["covered_fraction"][:, j] = d.iloc[:, 3].values
    if (j+1) % 200 == 0: print(f"  {j+1}/{len(files)}", flush=True)

if bad:
    print(f"!! {len(bad)} mismatched files"); sys.exit(1)

for m, a in mats.items():
    out = f"{BASE}/votu_run_{m}_collated.tsv.gz"
    pd.DataFrame(a, index=contigs, columns=samples).to_csv(
        out, sep="\t", float_format="%.6g", compression="gzip")
    print(f"wrote {out}")

B, T = mats["covered_fraction"], mats["trimmed_mean"]
exp = 1 - np.exp(-np.clip(T, 0, 50))
ratio = np.divide(B, exp, out=np.zeros_like(B), where=exp > 0)
print("\ndetection comparison (per run):")
for name, det in [("MIUViG breadth>=0.75", B >= 0.75),
                  ("ratio>=0.8 depth>=0.05", (ratio >= 0.8) & (T >= 0.05))]:
    k = det.sum(axis=0)
    print(f"  {name:<24} median {np.median(k):6.0f}  range {k.min()}-{k.max()}")
