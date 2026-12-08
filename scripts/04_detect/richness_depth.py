#!/usr/bin/env python3
import numpy as np, pandas as pd
from scipy.stats import spearmanr

import os
BASE = os.environ.get("SALINE_BASE", ".")
rc  = pd.read_csv(f"{BASE}/biosample_read_counts.tsv", sep="\t").set_index("BioSample")
bsm = pd.read_csv(f"{BASE}/analysis_metadata_v4_biosamples.csv").set_index("BioSample")

SETS = {"GCF":  "gcf_biosample_presence_gcf0.5_r0.5_f300.0.tsv.gz",
        "vOTU": "votu_biosample_presence_r0.5_f300.0.tsv.gz",
        "MAG":  "mag_biosample_presence_r0.5_f300.0.tsv.gz"}

for nm, f in SETS.items():
    P = pd.read_csv(f"{BASE}/{f}", sep="\t", index_col=0)
    s = [c for c in P.columns if c in rc.index and rc.loc[c, "reads"] > 0]
    rich  = P[s].values.sum(axis=0)
    depth = rc.loc[s, "reads"].values.astype(float)
    rho, p = spearmanr(depth, rich)
    print(f"\n=== {nm} ===")
    print(f"  richness median {np.median(rich):.0f}  range {rich.min()}-{rich.max()}")
    print(f"  rho(reads) {rho:+.3f}  p={p:.1e}   R2 of log-log fit "
          f"{np.corrcoef(np.log10(depth), np.log10(rich+1))[0,1]**2:.3f}")
    env = bsm.reindex(s)["Environment"].astype(str).values
    for h in pd.Series(env).value_counts().index[:6]:
        k = env == h
        if k.sum() >= 10:
            print(f"    {h:<20} n={k.sum():>3}  median richness {np.median(rich[k]):>6.0f}  "
                  f"median reads {np.median(depth[k]):>12,.0f}")
