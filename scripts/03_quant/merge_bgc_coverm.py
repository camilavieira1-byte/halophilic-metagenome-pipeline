#!/usr/bin/env python3
import glob, os, sys
import numpy as np, pandas as pd

import os
BASE = os.environ.get("SALINE_BASE", ".")
files = sorted(glob.glob(f"{BASE}/bgc_coverm/*.tsv"))
print(f"files: {len(files)}")

first = pd.read_csv(files[0], sep="\t")
contigs = first.iloc[:, 0].values
n = len(contigs)
print(f"BGC regions: {n}")

samples = [os.path.basename(f)[:-4] for f in files]
mats = {m: np.zeros((n, len(files)), dtype=np.float32)
        for m in ("trimmed_mean", "tpm", "covered_fraction")}

bad = []
for j, f in enumerate(files):
    d = pd.read_csv(f, sep="\t")
    if len(d) != n or not np.array_equal(d.iloc[:, 0].values, contigs):
        bad.append(f); continue
    mats["trimmed_mean"][:, j]    = d.iloc[:, 1].values
    mats["tpm"][:, j]             = d.iloc[:, 2].values
    mats["covered_fraction"][:, j]= d.iloc[:, 3].values
    if (j + 1) % 100 == 0:
        print(f"  {j+1}/{len(files)}", flush=True)

if bad:
    print(f"\n!! {len(bad)} files with mismatched contig order:")
    for f in bad[:5]: print("  ", f)
    sys.exit(1)

for m, a in mats.items():
    out = f"{BASE}/bgc_run_{m}.tsv.gz"
    pd.DataFrame(a, index=contigs, columns=samples).to_csv(
        out, sep="\t", float_format="%.6g", compression="gzip")
    print(f"wrote {out}")

bre = mats["covered_fraction"]
for t in (0.3, 0.5, 0.75, 0.9):
    det = (bre >= t).sum(axis=0)
    print(f"breadth >= {t}: median {np.median(det):.0f} BGCs/run  "
          f"range {det.min()}-{det.max()}")
