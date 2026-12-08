#!/usr/bin/env python3
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr

import os
BASE = os.environ.get("SALINE_BASE", ".")

b = pd.read_csv(f"{BASE}/votu_run_covered_fraction_collated.tsv.gz", sep="\t", index_col=0)
d = pd.read_csv(f"{BASE}/votu_run_trimmed_mean_collated.tsv.gz",     sep="\t", index_col=0)
runs = pd.read_csv(f"{BASE}/analysis_metadata_v4_runs.csv").set_index("Run_ID").reindex(b.columns)
bs = np.asarray(runs["BioSample"].astype(str), dtype=object)

# analytic pooling
unc = pd.DataFrame(1.0 - b.values, columns=bs, index=b.index)
pooled_b = 1.0 - unc.T.groupby(level=0).prod().T
pooled_d = pd.DataFrame(d.values, columns=bs, index=d.index).T.groupby(level=0).sum().T
print(f"pooled: {pooled_b.shape}")

old = pd.read_csv(f"{BASE}/vOTU_biosample_breadth.tsv", sep="\t", index_col=0)
cf = [c for c in old.columns if c.endswith("Covered Fraction")]
old_b = old[cf]
old_b.columns = [c.replace(" Covered Fraction", "") for c in cf]
print(f"old    : {old_b.shape}")

common_s = [c for c in pooled_b.columns if c in old_b.columns]
common_v = [i for i in pooled_b.index if i in old_b.index]
print(f"shared : {len(common_v)} vOTUs x {len(common_s)} BioSamples")

A = pooled_b.loc[common_v, common_s].values.ravel()
B = old_b.loc[common_v, common_s].values.ravel()
k = (A > 0) | (B > 0)
print(f"\nbreadth agreement (cells with any coverage, n={k.sum():,}):")
print(f"  pearson  {pearsonr(A[k], B[k])[0]:.4f}")
print(f"  spearman {spearmanr(A[k], B[k])[0]:.4f}")
print(f"  mean analytic {A[k].mean():.4f}  mean merged {B[k].mean():.4f}")

for t in (0.5, 0.75, 0.9):
    na = (pooled_b.loc[common_v, common_s].values >= t).sum(axis=0)
    nb = (old_b.loc[common_v, common_s].values    >= t).sum(axis=0)
    r = spearmanr(na, nb)[0]
    print(f"  breadth>={t}: analytic median {np.median(na):.0f}  "
          f"merged median {np.median(nb):.0f}  rho(per-sample) {r:.3f}")
