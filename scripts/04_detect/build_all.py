#!/usr/bin/env python3
"""usage: build_all.py <gcf|votu|mag> <sweep|build> [ratio] [floor]"""
import glob, os, sys
import numpy as np, pandas as pd
from scipy.spatial.distance import pdist, squareform

import os
BASE = os.environ.get("SALINE_BASE", ".")
DIRS = {"gcf": "bgc_coverm_mean", "votu": "votu_run_mean", "mag": "mag_coverm_mean",
        "gcf_rare": "gcf_rarefied", "votu_rare": "votu_rarefied"}

def load(which):
    fs = sorted(glob.glob(f"{BASE}/{DIRS[which]}/*.tsv"))
    if not fs: sys.exit(f"no files in {DIRS[which]}")
    print(f"files: {len(fs)}", flush=True)
    first = pd.read_csv(fs[0], sep="\t")
    cols = list(first.columns)
    ci_mean = next(i for i, c in enumerate(cols)
                   if c.endswith(" Mean") and not c.endswith(" Trimmed Mean"))
    ci_bre  = next(i for i, c in enumerate(cols) if c.endswith(" Covered Fraction"))
    idx = first.iloc[:, 0].values
    keep = idx != "unmapped"
    feats = idx[keep]
    M = np.zeros((len(feats), len(fs)), dtype=np.float32)
    B = np.zeros_like(M); names = []
    for j, f in enumerate(fs):
        x = pd.read_csv(f, sep="\t")
        M[:, j] = pd.to_numeric(x.iloc[:, ci_mean], errors="coerce").values[keep]
        B[:, j] = pd.to_numeric(x.iloc[:, ci_bre],  errors="coerce").values[keep]
        names.append(os.path.basename(f)[:-4].replace("_vs_vOTU", ""))
        if (j+1) % 200 == 0: print(f"  {j+1}/{len(fs)}", flush=True)
    return feats, np.nan_to_num(M), np.nan_to_num(B), names

def pool(M, B, feats, names):
    runs = pd.read_csv(f"{BASE}/analysis_metadata_v4_runs.csv").set_index("Run_ID").reindex(names)
    assert not runs["BioSample"].isna().any(), "run IDs do not match metadata"
    bs = np.asarray(runs["BioSample"].astype(str), dtype=object)
    unc = pd.DataFrame(1.0 - B, columns=bs, index=feats)
    pb = 1.0 - unc.T.groupby(level=0).prod().T
    pd_ = pd.DataFrame(M, columns=bs, index=feats).T.groupby(level=0).sum().T
    return pb, pd_

def jac_bray(S, A, env):
    n = S.shape[1]
    it = S.T @ S; sz = S.sum(axis=0); un = sz[:,None]+sz[None,:]-it
    jac = np.zeros_like(it, dtype=float); nz = un>0; jac[nz] = it[nz]/un[nz]
    tot = A.sum(axis=0); tot[tot == 0] = 1
    H = np.sqrt(A / tot).astype(np.float64)
    bray = squareform(pdist(H.T, metric="braycurtis"))
    bray = np.nan_to_num(bray, nan=1.0)
    iu = np.triu_indices(n, 1)
    same = (env[:,None] == env[None,:])[iu]
    return jac[iu], 1.0 - bray[iu], same, it[iu]

which, mode = sys.argv[1], sys.argv[2]
feats, M, B, names = load(which)
pb, pdep = pool(M, B, feats, names)
print(f"pooled: {pb.shape}", flush=True)
exp = 1.0 - np.exp(-np.clip(pdep.values, 0, 50))
ratio = np.divide(pb.values, exp, out=np.zeros_like(exp), where=exp > 0)

LEN = {"gcf": f"{BASE}/bgc_reps.fna.fai",
       "gcf_rare": f"{BASE}/bgc_reps.fna.fai",
       "votu_rare": f"{BASE}/shared_reference.fasta.fai",
       "votu": f"{BASE}/shared_reference.fasta.fai",
       "mag": f"{BASE}/derep_catalog.fna.fai"}[which]
fai = pd.read_csv(LEN, sep="\t", header=None, usecols=[0,1], names=["id","len"])
if which == "mag":
    fai["id"] = fai["id"].str.split("|").str[0]
    fai = fai.groupby("id", as_index=False)["len"].sum()
flen = fai.set_index("id")["len"].reindex(pb.index)
print("features without a length:", int(flen.isna().sum()))
flen = flen.fillna(flen.median()).values[:, None]
alnbp = pdep.values * flen

bsm = pd.read_csv(f"{BASE}/analysis_metadata_v4_biosamples.csv").set_index("BioSample")
env = np.asarray(bsm.reindex(pb.columns)["Environment"].astype(str), dtype=object)

if mode == "sweep":
    for floor in (150, 300, 750, 1500, 3000):
        for rmin in (0.3, 0.4, 0.5, 0.6):
            det = (ratio >= rmin) & (alnbp >= floor)
            A = np.where(det, pdep.values, 0.0).astype(np.float32)
            S = det.astype(np.int32); r = S.sum(axis=0)
            j, bsim, same, inter = jac_bray(S, A, env)
            print(f"floor {floor:<6} ratio {rmin}  rich {np.median(r):6.0f}  "
                  f"empty {(r==0).sum():3d}  zero {100*(inter==0).mean():5.1f}%  "
                  f"Jac {np.median(j[same]):.4f}/{np.median(j[~same]):.4f}  "
                  f"Bray-sim {np.median(bsim[same]):.4f}/{np.median(bsim[~same]):.4f}",
                  flush=True)
else:
    rmin  = float(sys.argv[3]); floor = float(sys.argv[4])
    det = (ratio >= rmin) & (alnbp >= floor)
    A = pd.DataFrame(np.where(det, pdep.values, 0.0).astype(np.float32),
                     index=pb.index, columns=pb.columns)
    if which.startswith("gcf"):
        a = pd.read_csv(f"{BASE}/bgc_gcf_assignments.tsv", sep="\t", dtype=str)
        reps = a[a.is_representative == "True"]
        for cut in ("0.3", "0.5", "0.7"):
            m = dict(zip(reps.bgc_id, reps[f"GCF_c{cut}"]))
            g = np.array([m.get(i, "") for i in A.index])
            G = pd.DataFrame(A.values, index=g, columns=A.columns).groupby(level=0).sum()
            tag = f"gcf{cut}_r{rmin}_f{floor}" + ("_rare" if which.endswith("_rare") else "")
            G.to_csv(f"{BASE}/gcf_biosample_abundance_{tag}.tsv.gz", sep="\t",
                     float_format="%.6g", compression="gzip")
            (G > 0).astype(np.int8).to_csv(
                f"{BASE}/gcf_biosample_presence_{tag}.tsv.gz", sep="\t", compression="gzip")
            r = (G.values > 0).sum(axis=0)
            print(f"GCF {cut}: {G.shape[0]} families, richness median {np.median(r):.0f}")
    else:
        tag = f"r{rmin}_f{floor}"
        A.to_csv(f"{BASE}/{which}_biosample_abundance_{tag}.tsv.gz", sep="\t",
                 float_format="%.6g", compression="gzip")
        (A > 0).astype(np.int8).to_csv(
            f"{BASE}/{which}_biosample_presence_{tag}.tsv.gz", sep="\t", compression="gzip")
        r = (A.values > 0).sum(axis=0)
        print(f"{which}: richness median {np.median(r):.0f} range {r.min()}-{r.max()}")

