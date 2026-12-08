#!/usr/bin/env python3
import numpy as np, pandas as pd
from scipy.stats import spearmanr

import os
BASE = os.environ.get("SALINE_BASE", ".")

print("loading assignments...", flush=True)
a = pd.read_csv(f"{BASE}/bgc_gcf_assignments.tsv", sep="\t", dtype=str)
reps = a[a.is_representative == "True"]
print(f"  representatives: {len(reps)}")

print("loading breadth matrix...", flush=True)
bre = pd.read_csv(f"{BASE}/bgc_run_covered_fraction.tsv.gz", sep="\t", index_col=0)
print(f"  {bre.shape[0]} BGCs x {bre.shape[1]} runs", flush=True)

runs = pd.read_csv(f"{BASE}/analysis_metadata_v4_runs.csv")
runs = runs.set_index("Run_ID").reindex(bre.columns)
depth = runs["Bases"].values
print(f"  depth median {np.median(depth):.3g} bases")

for cut in ["0.3", "0.5", "0.7"]:
    m = dict(zip(reps.bgc_id, reps[f"GCF_c{cut}"]))
    gcf = np.array([m.get(i, "") for i in bre.index])
    print(f"\n### GCF cutoff {cut}  ({len(set(gcf))} families)")
    for thr in (0.3, 0.5, 0.75, 0.9):
        pres = (bre.values >= thr)
        gp = pd.DataFrame(pres, index=gcf).groupby(level=0).max().values
        rich = gp.sum(axis=0)
        rho, p = spearmanr(depth, rich)
        print(f"  breadth>={thr}:  GCF richness median {np.median(rich):6.0f}  "
              f"range {rich.min()}-{rich.max()}   rho(depth) {rho:+.2f}  p={p:.1e}")
