#!/usr/bin/env python3
"""
Join the MAG-family abundance coupling to antiSMASH product classes, and ask
whether classes that ignore their host's phylogeny also decouple from their
host's abundance.

Two independent measures of mobility:
  D         - from the bacterial tree (phylo_signal.R); high D = ignores phylogeny
  coupling  - from read recruitment (figure5_coupling.py); low rho = decoupled

Reuses coupling_pairs.tsv, so nothing is recomputed.

Outputs
  coupling_by_product.tsv   per product class: coupling, n, purity, D
"""
import os
import numpy as np
import pandas as pd

BASE = "/ibex/project/c2233/phages_camila"
os.chdir(BASE)
CUT = "GCF_c0.5"

pairs = pd.read_csv("coupling_pairs.tsv", sep="\t")
asg   = pd.read_csv("bgc_gcf_assignments.tsv", sep="\t", dtype=str,
                    usecols=["bgc_id", "product", "class", "category",
                             "contig_edge", CUT])
print(f"pairs {pairs.shape}   assignments {asg.shape}", flush=True)

# ---- family -> product class --------------------------------------------
# A family can contain regions of more than one product. Take the commonest
# and record how pure the family is, so impure families can be excluded.
asg = asg[asg[CUT].notna()]
g = asg.groupby(CUT)["product"]
modal  = g.agg(lambda s: s.value_counts().idxmax()).rename("product")
purity = g.agg(lambda s: s.value_counts().iloc[0] / len(s)).rename("purity")
nreg   = g.size().rename("n_regions")
cat    = asg.groupby(CUT)["category"].agg(lambda s: s.value_counts().idxmax()).rename("category")
edge   = (asg.assign(e=asg.contig_edge.astype(str).str.lower().eq("true"))
             .groupby(CUT)["e"].mean().rename("contig_edge_frac"))
fam_meta = pd.concat([modal, purity, nreg, cat, edge], axis=1).reset_index()
fam_meta = fam_meta.rename(columns={CUT: "family"})
print(f"families with a product assignment: {len(fam_meta)}", flush=True)

pairs = pairs.merge(fam_meta, on="family", how="left")
print(f"pairs with a product: {pairs['product'].notna().sum()} of {len(pairs)}", flush=True)
if pairs["product"].notna().sum() == 0:
    raise SystemExit("ABORT: family ids in coupling_pairs.tsv do not match "
                     f"{CUT} in bgc_gcf_assignments.tsv\n"
                     f"  pairs:       {pairs.family.head(3).tolist()}\n"
                     f"  assignments: {fam_meta.family.head(3).tolist()}")

# ---- per product class ---------------------------------------------------
def q25(s): return s.quantile(.25)
def q75(s): return s.quantile(.75)

prod = (pairs.dropna(subset=["product"])
             .groupby("product")
             .agg(n_pairs=("rho", "size"),
                  n_families=("family", "nunique"),
                  n_mags=("mag", "nunique"),
                  median_rho=("rho", "median"),
                  q25_rho=("rho", q25),
                  q75_rho=("rho", q75),
                  median_rho_null=("rho_null", "median"),
                  mean_purity=("purity", "mean"),
                  mean_contig_edge=("contig_edge_frac", "mean"))
             .reset_index())

# ---- merge the D statistic ----------------------------------------------
d = pd.read_csv("d_statistic_bac120.tsv", sep="\t")
d = d.rename(columns={d.columns[0]: "product"})
keep = [c for c in ("product", "n_mags", "D", "p_random_BH", "p_brownian_BH") if c in d.columns]
d = d[keep].rename(columns={"n_mags": "n_mags_D"})
prod = prod.merge(d, on="product", how="left")
prod = prod.sort_values("median_rho")
prod.to_csv("coupling_by_product.tsv", sep="\t", index=False)

both = prod.dropna(subset=["D"])
print(f"\nclasses with both coupling and D: {len(both)}")
if len(both) >= 4:
    ra = both.median_rho.rank().to_numpy()
    rb = both.D.rank().to_numpy()
    rho = float(((ra - ra.mean()) * (rb - rb.mean())).mean() / (ra.std() * rb.std()))
    # permutation p, since n is small
    rng = np.random.default_rng(1)
    null = []
    for _ in range(10000):
        rp = rng.permutation(rb)
        null.append(((ra - ra.mean()) * (rp - rp.mean())).mean() / (ra.std() * rp.std()))
    null = np.array(null)
    p = (np.sum(np.abs(null) >= abs(rho)) + 1) / (len(null) + 1)
    print(f"Spearman(coupling, D) = {rho:.3f}   permutation p = {p:.4f}   n = {len(both)}")
    print("negative rho = classes that ignore phylogeny also decouple from host abundance")

cols = ["product", "n_pairs", "n_families", "median_rho", "q25_rho", "q75_rho",
        "median_rho_null", "mean_contig_edge", "D", "p_random_BH"]
cols = [c for c in cols if c in both.columns]
print("\n--- the 30 D classes, least to most coupled ---")
print(both[cols].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

print("\n--- thioamitides, the class Figure 4 flags as mobile ---")
t = prod[prod["product"].str.contains("thioamitide", case=False, na=False)]
print(t.to_string(index=False) if len(t) else "  not present among coupled families")

print("\n--- all classes with >= 20 pairs, least coupled first ---")
big = prod[prod.n_pairs >= 20].head(15)
print(big[[c for c in cols if c in big.columns]].to_string(
      index=False, float_format=lambda v: f"{v:.3f}"))
print("\nwrote coupling_by_product.tsv")
