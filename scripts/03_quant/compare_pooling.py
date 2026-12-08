#!/usr/bin/env python3
import glob, os
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr

import os
BASE = os.environ.get("SALINE_BASE", ".")

def load_dir(d, col):
    fs = sorted(glob.glob(f"{BASE}/{d}/*.tsv"))
    first = pd.read_csv(fs[0], sep="\t")
    idx = first.iloc[:, 0].values
    M = np.zeros((len(idx), len(fs)), dtype=np.float32)
    names = []
    for j, f in enumerate(fs):
        x = pd.read_csv(f, sep="\t")
        M[:, j] = x.iloc[:, col].values
        names.append(os.path.basename(f)[:-4].replace("_vs_vOTU", ""))
    return pd.DataFrame(M, index=idx, columns=names)

print("loading merged-BAM (Route A)...", flush=True)
A_b = load_dir("votu_bs_filtered", 2)          # covered fraction
print(f"  {A_b.shape}")

print("loading per-run uncollated...", flush=True)
U_b = load_dir("votu_run_uncollated", 2)
print(f"  {U_b.shape}")

runs = pd.read_csv(f"{BASE}/analysis_metadata_v4_runs.csv").set_index("Run_ID")
def pool(df):
    bs = np.asarray(runs.reindex(df.columns)["BioSample"].astype(str), dtype=object)
    unc = pd.DataFrame(1.0 - df.values, columns=bs, index=df.index)
    return 1.0 - unc.T.groupby(level=0).prod().T

Bu = pool(U_b)
C_b = pd.read_csv(f"{BASE}/votu_run_covered_fraction_collated.tsv.gz",
                  sep="\t", index_col=0)
Bc = pool(C_b)

cols = [c for c in A_b.columns if c in Bu.columns and c in Bc.columns]
rows = [r for r in A_b.index if r in Bu.index]
print(f"\nshared: {len(rows)} vOTUs x {len(cols)} BioSamples")

def cmp(name, X, Y):
    x = X.loc[rows, cols].values.ravel()
    y = Y.loc[rows, cols].values.ravel()
    k = (x > 0) | (y > 0)
    print(f"\n--- {name} (n={k.sum():,} cells) ---")
    print(f"  pearson {pearsonr(x[k], y[k])[0]:.4f}   "
          f"spearman {spearmanr(x[k], y[k])[0]:.4f}")
    print(f"  mean  {x[k].mean():.4f} vs {y[k].mean():.4f}")
    for t in (0.5, 0.75, 0.9):
        nx = (X.loc[rows, cols].values >= t).sum(axis=0)
        ny = (Y.loc[rows, cols].values >= t).sum(axis=0)
        print(f"  >={t}: median {np.median(nx):5.0f} vs {np.median(ny):5.0f}  "
              f"rho {spearmanr(nx, ny)[0]:.3f}")

cmp("POOLING: merged BAM  vs  analytic (both uncollated)", A_b, Bu)
cmp("PAIRING: per-run uncollated  vs  collated (both analytic)", Bu, Bc)

nruns = runs.reindex(U_b.columns).groupby("BioSample").size()
multi = [c for c in cols if nruns.get(c, 1) > 1]
single = [c for c in cols if nruns.get(c, 1) == 1]
print(f"\nBioSamples: {len(single)} single-run, {len(multi)} multi-run")
for grp, name in [(single, "single-run"), (multi, "multi-run")]:
    if not grp: continue
    x = A_b.loc[rows, grp].values.ravel()
    y = Bu.loc[rows, grp].values.ravel()
    k = (x > 0) | (y > 0)
    print(f"  pooling agreement, {name}: pearson {pearsonr(x[k], y[k])[0]:.4f}")
