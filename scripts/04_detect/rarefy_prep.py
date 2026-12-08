#!/usr/bin/env python3
import sys
import numpy as np, pandas as pd

import os
BASE = os.environ.get("SALINE_BASE", ".")
rc  = pd.read_csv(f"{BASE}/biosample_read_counts.tsv", sep="\t")
bsm = pd.read_csv(f"{BASE}/analysis_metadata_v4_biosamples.csv")
d = rc.merge(bsm[["BioSample", "Environment"]], on="BioSample", how="left")

print("library size per BioSample (reads):")
print(f"  min {d.reads.min():,.0f}  q25 {d.reads.quantile(.25):,.0f}  "
      f"median {d.reads.median():,.0f}  max {d.reads.max():,.0f}\n")

for t in (1e6, 2e6, 3e6, 5e6, 10e6):
    k = d.reads >= t
    lost = d.loc[~k, "Environment"].value_counts()
    print(f"target {t/1e6:>4.0f}M : keep {k.sum():>3}/{len(d)}  "
          f"halite {int(((d.Environment=='Halite') & k).sum())}/61   "
          + ("drops " + ", ".join(f"{a}:{b}" for a, b in lost.items()) if len(lost) else ""))

if len(sys.argv) > 1:
    target = float(sys.argv[1])
    runs = pd.read_csv(f"{BASE}/analysis_metadata_v4_runs.csv")
    r = runs.merge(rc, on="BioSample", how="left")
    r = r[r.reads >= target].copy()
    r["frac"] = (target / r.reads).clip(upper=1.0)
    r[["Run_ID", "frac"]].to_csv(f"{BASE}/run_subsample.tsv", sep="\t", index=False)
    print(f"\nwrote run_subsample.tsv: {len(r)} runs from "
          f"{r.BioSample.nunique()} BioSamples at target {target:,.0f}")
