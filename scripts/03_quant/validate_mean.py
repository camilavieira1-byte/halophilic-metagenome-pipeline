#!/usr/bin/env python3
import glob, os
import numpy as np, pandas as pd

import os
BASE = os.environ.get("SALINE_BASE", ".")
files = sorted(glob.glob(f"{BASE}/votu_run_mean/*.tsv"))
print(f"files: {len(files)}")
first = pd.read_csv(files[0], sep="\t")
print("columns:", list(first.columns))
idx = first.iloc[:, 0].values

M = np.zeros((len(idx), len(files)), dtype=np.float32)   # mean
T = np.zeros_like(M)                                      # trimmed mean
B = np.zeros_like(M)                                      # covered fraction
names = []
for j, f in enumerate(files):
    x = pd.read_csv(f, sep="\t")
    M[:, j] = pd.to_numeric(x.iloc[:, 1], errors="coerce").values
    T[:, j] = pd.to_numeric(x.iloc[:, 2], errors="coerce").values
    B[:, j] = pd.to_numeric(x.iloc[:, 3], errors="coerce").values
    names.append(os.path.basename(f)[:-4].replace("_vs_vOTU", ""))
M = np.nan_to_num(M); T = np.nan_to_num(T); B = np.nan_to_num(B)

edges = [0.001,0.005,0.01,0.03,0.05,0.1,0.3,0.5,1,3,10,100]
for label, Dm in (("TRIMMED MEAN", T), ("MEAN", M)):
    print(f"\n=== Lander-Waterman using {label} ===")
    b, d = B.ravel(), Dm.ravel()
    k = d > 0; b2, d2 = b[k], d[k]
    print(f"{'depth bin':>16} {'n':>10} {'obs p90':>8} {'LW pred':>8} {'p90/LW':>7}")
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (d2 >= lo) & (d2 < hi)
        if s.sum() < 50: continue
        pred = 1 - np.exp(-d2[s].mean()); p90 = np.percentile(b2[s], 90)
        print(f"{lo:7.3f}-{hi:<8.3f} {s.sum():>10,} {p90:8.4f} {pred:8.4f} {p90/pred:7.2f}")

# can mean be recovered from TPM?
tpm = pd.read_csv(f"{BASE}/votu_run_tpm_collated.tsv.gz", sep="\t", index_col=0)
cols = [c for c in names if c in tpm.columns]
print(f"\nruns with TPM available: {len(cols)}")
ji = [names.index(c) for c in cols]
P = tpm.loc[idx, cols].values.astype(np.float32)
Ms, Bs = M[:, ji], B[:, ji]

err = []
for j in range(P.shape[1]):
    hi = (P[:, j] > 0) & (Ms[:, j] > 0)
    if hi.sum() < 20: continue
    K = (Ms[hi, j] * P[hi, j]).sum() / max((P[hi, j] ** 2).sum(), 1e-12)
    pred = K * P[:, j]
    s = Ms[:, j] > 0
    if s.sum() < 20: continue
    err.append(np.median(np.abs(pred[s] - Ms[s, j]) / np.maximum(Ms[s, j], 1e-9)))
err = np.array(err)
if len(err) == 0:
    raise SystemExit("no runs could be calibrated")
print(f"K*TPM vs true mean, median relative error per run: "
      f"median {np.median(err):.3f}  p90 {np.percentile(err, 90):.3f}")
