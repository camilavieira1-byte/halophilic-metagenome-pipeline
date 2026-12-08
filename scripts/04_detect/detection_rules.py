#!/usr/bin/env python3
import numpy as np, pandas as pd
from scipy.stats import spearmanr

import os
BASE = os.environ.get("SALINE_BASE", ".")
CUT = "0.5"

a = pd.read_csv(f"{BASE}/bgc_gcf_assignments.tsv", sep="\t", dtype=str)
reps = a[a.is_representative == "True"]
m = dict(zip(reps.bgc_id, reps[f"GCF_c{CUT}"]))

bre = pd.read_csv(f"{BASE}/bgc_run_covered_fraction.tsv.gz", sep="\t", index_col=0)
tm  = pd.read_csv(f"{BASE}/bgc_run_trimmed_mean.tsv.gz",     sep="\t", index_col=0)
gcf = np.array([m.get(i, "") for i in bre.index])

runs = pd.read_csv(f"{BASE}/analysis_metadata_v4_runs.csv").set_index("Run_ID")
runs = runs.reindex(bre.columns)
depth = runs["Bases"].values.astype(float)
bs    = np.asarray(runs["BioSample"].astype(str), dtype=object)
w     = runs["TPM_weight"].values.astype(np.float32)

bsm = pd.read_csv(f"{BASE}/analysis_metadata_v4_biosamples.csv").set_index("BioSample")

B, T = bre.values, tm.values
expected = 1.0 - np.exp(-np.clip(T, 0, 50))
with np.errstate(invalid="ignore", divide="ignore"):
    ratio = np.where(expected > 0, B / expected, 0.0)

rules = {
    "breadth>=0.5           ": B >= 0.5,
    "breadth>=0.3           ": B >= 0.3,
    "depth>=0.1             ": T >= 0.1,
    "ratio>=0.7 & depth>=.05": (ratio >= 0.7) & (T >= 0.05),
    "ratio>=0.5 & depth>=.05": (ratio >= 0.5) & (T >= 0.05),
}

for name, det in rules.items():
    gp = pd.DataFrame(det, index=gcf, columns=bre.columns).groupby(level=0).max()
    rich_run = gp.values.sum(axis=0)
    rho, _ = spearmanr(depth, rich_run)

    P = pd.DataFrame(gp.values, columns=bs, index=gp.index).T.groupby(level=0).max().T
    env = np.asarray(bsm.reindex(P.columns)["Environment"].astype(str), dtype=object)
    S = P.values.astype(np.int32)
    n = S.shape[1]
    inter = S.T @ S
    sz = S.sum(axis=0)
    un = sz[:, None] + sz[None, :] - inter
    jac = np.zeros_like(inter, dtype=float)
    nz = un > 0
    jac[nz] = inter[nz] / un[nz]
    iu = np.triu_indices(n, 1)
    same = (env[:, None] == env[None, :])[iu]
    jv = jac[iu]

    print(f"{name}  run-richness med {np.median(rich_run):6.0f}  "
          f"rho(depth) {rho:+.2f}  |  BioSample Jaccard within {np.median(jv[same]):.4f} "
          f"between {np.median(jv[~same]):.4f}  ratio {np.median(jv[same])/max(np.median(jv[~same]),1e-9):.1f}x  "
          f"zero-share {100*(inter[iu]==0).mean():.1f}%")
