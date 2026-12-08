#!/usr/bin/env python3
"""
Do biosynthetic gene cluster families track the abundance of the genome they
sit in, or move independently of it?

For every (MAG, family) pair where the family is present in that MAG, the
family's abundance profile is correlated with the host genome's abundance
profile across the BioSamples where the host is detected. A family carried on
the chromosome should track its host; one on a mobile element need not.

The observed correlations mean nothing without a baseline, so each present pair
is matched to a null pair: the same MAG against a family that is NOT in it,
drawn to match the real family's prevalence. Both distributions are written out.

Outputs
  coupling_pairs.tsv      one row per MAG-family pair, observed and null
  coupling_by_family.tsv  per family: median coupling, n MAGs, class
  coupling_by_class.tsv   per class: median coupling, n families, vs D statistic
"""
import sys, os, gzip
import numpy as np
import pandas as pd

import os
BASE = os.environ.get("SALINE_BASE", ".")
os.chdir(BASE)
RNG = np.random.default_rng(1)
MIN_SAMPLES = 10          # samples with the host detected, per pair

def read_matrix(path):
    return pd.read_csv(path, sep="\t", index_col=0, compression="infer")

print("loading matrices", flush=True)
GCF  = read_matrix("gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz")
MAGA = read_matrix("mag_biosample_abundance_r0.5_f300.0.tsv.gz")
VOTU = read_matrix("votu_biosample_abundance_r0.5_f300.0.tsv.gz")
PRES = read_matrix("mag_gcf_presence_c0.5.tsv.gz")        # families x MAGs
print(f"  GCF {GCF.shape}  MAG {MAGA.shape}  presence {PRES.shape}", flush=True)

# ---- same 638 BioSamples as Table 2, by the same rule ---------------------
meta = pd.read_csv("analysis_metadata_v4_biosamples.csv")
rc   = pd.read_csv("biosample_read_counts.tsv", sep="\t")
rc.columns = ["BioSample", "reads"] + list(rc.columns[2:])
meta = meta.merge(rc, on="BioSample")
meta = meta[meta.Latitude.notna() & meta.Longitude.notna() & (meta.reads > 0)]

common = set(meta.BioSample) & set(GCF.columns) & set(MAGA.columns) & set(VOTU.columns)
common = sorted(common)
for name, M in (("GCF", GCF), ("MAG", MAGA), ("vOTU", VOTU)):
    tot = M[common].sum(axis=0)
    common = [s for s in common if tot[s] > 0]
print(f"BioSamples used: {len(common)}", flush=True)

G = GCF[common]
M = MAGA[common]

# ---- family id namespace --------------------------------------------------
# presence rows are FAM_01484; abundance rows may be bare ids. Align them.
pres_fams = list(PRES.index)
gcf_fams  = set(G.index)
def to_gcf_id(f):
    if f in gcf_fams: return f
    s = str(f)
    for cand in (s, s.replace("FAM_", ""), s.replace("FAM_", "").lstrip("0"),
                 "FAM_" + s.zfill(5)):
        if cand in gcf_fams: return cand
    return None
fam_map = {f: to_gcf_id(f) for f in pres_fams}
n_unmapped = sum(1 for v in fam_map.values() if v is None)
print(f"families in presence table: {len(pres_fams)}, unmapped to abundance: {n_unmapped}",
      flush=True)
if n_unmapped == len(pres_fams):
    sys.exit("ABORT: no family id in the presence table matches the abundance matrix.\n"
             f"  presence example: {pres_fams[:3]}\n"
             f"  abundance example: {list(G.index[:3])}")

mag_ids = [m for m in PRES.columns if m in M.index]
print(f"MAGs shared by presence and abundance: {len(mag_ids)}", flush=True)

def spearman(a, b):
    """Spearman on the given vectors; nan if either is constant."""
    if len(a) < MIN_SAMPLES: return np.nan
    ra = pd.Series(a).rank().to_numpy()
    rb = pd.Series(b).rank().to_numpy()
    sa, sb = ra.std(), rb.std()
    if sa == 0 or sb == 0: return np.nan
    return float(((ra - ra.mean()) * (rb - rb.mean())).mean() / (sa * sb))

# prevalence of each family, for matching nulls
prev = (G > 0).sum(axis=1)

rows = []
for j, mag in enumerate(mag_ids, 1):
    if j % 200 == 0: print(f"  {j}/{len(mag_ids)} MAGs", flush=True)
    host = M.loc[mag].to_numpy(dtype=float)
    det  = host > 0
    if det.sum() < MIN_SAMPLES: continue
    hv = host[det]

    col = PRES[mag]
    present = [f for f in col.index[col.to_numpy() > 0] if fam_map.get(f)]
    if not present: continue
    present_ids = [fam_map[f] for f in present]
    present_set = set(present_ids)

    # candidate nulls: families absent from this MAG
    absent_pool = [f for f in gcf_fams if f not in present_set]
    if not absent_pool: continue
    pool_prev = prev[absent_pool]

    for fid in present_ids:
        fv = G.loc[fid].to_numpy(dtype=float)[det]
        rho = spearman(hv, fv)

        # null: an absent family of similar prevalence
        target = prev[fid]
        near = pool_prev[(pool_prev >= target * 0.5) & (pool_prev <= target * 1.5)]
        nid = (RNG.choice(near.index) if len(near)
               else RNG.choice(np.array(absent_pool, dtype=object)))
        nv = G.loc[nid].to_numpy(dtype=float)[det]
        rho_null = spearman(hv, nv)

        rows.append((mag, fid, int(det.sum()), int(prev[fid]), rho, nid, rho_null))

pairs = pd.DataFrame(rows, columns=["mag", "family", "n_samples", "family_prevalence",
                                    "rho", "null_family", "rho_null"])
pairs.to_csv("coupling_pairs.tsv", sep="\t", index=False)
print(f"\npairs written: {len(pairs)}", flush=True)
if pairs.empty:
    sys.exit("ABORT: no usable pairs")

ok = pairs.rho.notna()
print(f"pairs with a defined correlation: {ok.sum()}")
print("observed rho : median %.3f  IQR %.3f-%.3f" % (
    pairs.rho.median(), pairs.rho.quantile(.25), pairs.rho.quantile(.75)))
print("null rho     : median %.3f  IQR %.3f-%.3f" % (
    pairs.rho_null.median(), pairs.rho_null.quantile(.25), pairs.rho_null.quantile(.75)))

# ---- per family ----------------------------------------------------------
fam = (pairs.groupby("family")
             .agg(n_mags=("mag", "nunique"),
                  median_rho=("rho", "median"),
                  median_rho_null=("rho_null", "median"))
             .reset_index())

fs = pd.read_csv("family_stats_c0.5.tsv", sep="\t")
# family_stats family_id is numeric; match against both spellings
fs["fam_a"] = fs.family_id.astype(str)
fs["fam_b"] = "FAM_" + fs.family_id.astype(str).str.zfill(5)
lut = {}
for _, r in fs.iterrows():
    lut[r.fam_a] = r.bin_label
    lut[r.fam_b] = r.bin_label
fam["bgc_class"] = fam.family.astype(str).map(lut)
print(f"\nfamilies with a class label: {fam.bgc_class.notna().sum()} of {len(fam)}")
fam.to_csv("coupling_by_family.tsv", sep="\t", index=False)

# ---- per class, against the D statistic ---------------------------------
cls = (fam.dropna(subset=["bgc_class"])
          .groupby("bgc_class")
          .agg(n_families=("family", "nunique"),
               median_rho=("median_rho", "median"),
               median_rho_null=("median_rho_null", "median"))
          .reset_index()
          .sort_values("median_rho"))

if os.path.exists("d_statistic_bac120.tsv"):
    d = pd.read_csv("d_statistic_bac120.tsv", sep="\t")
    key = next((c for c in d.columns if c.lower() in
                ("class", "bgc_class", "product", "category")), d.columns[0])
    dcol = next((c for c in d.columns if c.upper() == "D" or c.lower().startswith("d_")),
                None)
    if dcol:
        cls = cls.merge(d[[key, dcol]].rename(columns={key: "bgc_class", dcol: "D"}),
                        on="bgc_class", how="left")
        both = cls.dropna(subset=["D"])
        if len(both) >= 4:
            r = spearman(both.median_rho.to_numpy(), both.D.to_numpy())
            print(f"\nclass-level Spearman, coupling vs D: {r:.3f}  (n = {len(both)} classes)")
        else:
            print(f"\nonly {len(both)} classes share a name with the D table; "
                  "class naming differs between files")
cls.to_csv("coupling_by_class.tsv", sep="\t", index=False)

print("\n--- coupling by class (lowest = most decoupled from its host) ---")
print(cls.to_string(index=False))
print("\nwrote coupling_pairs.tsv, coupling_by_family.tsv, coupling_by_class.tsv")
