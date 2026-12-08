import pandas as pd, ast, os
import os
BASE = os.environ.get("SALINE_BASE", ".")
READS = os.environ.get("READS_BASE", ".")
CK   = os.path.join(READS, "checkm_42402427/storage/bin_stats_ext.tsv")

ar = pd.read_csv(f"{BASE}/mag_phylogeny/gtdbtk_r232/gtdbtk.ar53.summary.tsv",
                 sep="\t").set_index("user_genome")
C  = pd.read_csv(f"{BASE}/mag_class_counts.tsv.gz", sep="\t", index_col=0)
hits = [m for m in C.columns[C.loc["thioamitides"] > 0] if m in ar.index]
rest = [m for m in ar.index if m not in hits]
print(f"archaeal MAGs: {len(ar)} | carrying thioamitides: {len(hits)}")

# ---- CheckM1 bin_stats_ext.tsv: bin_id <tab> python dict ------------------
rows = {}
with open(CK) as fh:
    for line in fh:
        if "\t" not in line: continue
        b, d = line.rstrip("\n").split("\t", 1)
        try: rows[b] = ast.literal_eval(d)
        except Exception: pass
ck = pd.DataFrame(rows).T
print(f"CheckM table: {len(ck)} bins, columns include "
      f"{[c for c in ck.columns if 'omplet' in c or 'ontamin' in c]}")

def norm(x):
    x = str(x)
    for e in (".fa", ".fna", ".fasta"): x = x[:-len(e)] if x.endswith(e) else x
    return x
ck.index = [norm(i) for i in ck.index]
comp, cont = "Completeness", "Contamination"

have = [m for m in hits if m in ck.index]
print(f"\nof the {len(hits)} carriers, {len(have)} are in the CheckM table")
if have:
    print(f"{'MAG':58s}{'compl':>7s}{'contam':>8s}")
    for m in have:
        print(f"{m[-56:]:58s}{float(ck.loc[m,comp]):7.1f}{float(ck.loc[m,cont]):8.2f}")
ref = [m for m in rest if m in ck.index]
if ref:
    rc = ck.loc[ref, [comp, cont]].astype(float)
    hc = ck.loc[have, [comp, cont]].astype(float) if have else None
    print(f"\nother archaeal MAGs (n={len(ref)}): completeness median {rc[comp].median():.1f}, "
          f"contamination median {rc[cont].median():.2f}, 90th pct {rc[cont].quantile(.9):.2f}")
    if hc is not None:
        print(f"carriers:                     completeness median {hc[comp].median():.1f}, "
              f"contamination median {hc[cont].median():.2f}, max {hc[cont].max():.2f}")

# ---- GTDB-Tk diagnostics as a second line of evidence ---------------------
for lab, s in (("carriers", hits), ("other archaeal", rest)):
    v = ar.loc[s, "msa_percent"]
    print(f"{lab:16s} msa_percent median {v.median():5.1f}  min {v.min():5.1f}")
w = ar.loc[hits, "warnings"].fillna("")
print(f"GTDB-Tk warnings among carriers: {(w.str.len() > 0).sum()} of {len(hits)}")

# ---- where the clusters sit ----------------------------------------------
A = pd.read_csv(f"{BASE}/bgc_gcf_assignments.tsv", sep="\t")
t = A[A["product"].astype(str).str.contains("thioamitide", case=False, na=False)]
m = pd.read_csv(os.path.join(READS, "coassemblies_all/mag_contig_map_final.tsv"),
                sep="\t", header=None, names=["key", "mag"])
m["contig"]   = m["key"].str.rsplit("|", n=1).str[1]
m["assembly"] = m["mag"].str.split("__").str[0]
by = dict(zip(zip(m["assembly"], m["contig"]), m["mag"]))
t  = t.assign(mag=[by.get((a, c)) for a, c in zip(t.assembly, t.contig)])
ta = t[t["mag"].isin(hits)]
print(f"\nthioamitide regions: {len(t)} total, {len(ta)} in these archaeal MAGs")
print(f"  length median {ta.length.median():,.0f} bp (all: {t.length.median():,.0f})")
print(f"  on contig edge: {100*ta.contig_edge.astype(bool).mean():.0f}% "
      f"(all: {100*t.contig_edge.astype(bool).mean():.0f}%)")
