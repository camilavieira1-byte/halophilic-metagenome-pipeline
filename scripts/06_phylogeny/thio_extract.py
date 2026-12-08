"""Pull YcaO and TfuA proteins from the binned thioamitide regions."""
import pandas as pd, glob, os, re, sys
from Bio import SeqIO

import os
BASE = os.environ.get("SALINE_BASE", ".")
READS = os.environ.get("READS_BASE", ".")
AS   = f"{BASE}/antismash_outputs"
MAP  = os.path.join(READS, "coassemblies_all/mag_contig_map_final.tsv")

A = pd.read_csv(f"{BASE}/bgc_gcf_assignments.tsv", sep="\t", dtype=str)
m = pd.read_csv(MAP, sep="\t", header=None, names=["key", "mag"])
m["contig"]   = m["key"].str.rsplit("|", n=1).str[1]
m["assembly"] = m["mag"].str.split("__").str[0]
by = dict(zip(zip(m["assembly"], m["contig"]), m["mag"]))
ar = set(pd.read_csv(f"{BASE}/mag_phylogeny/gtdbtk_r232/gtdbtk.ar53.summary.tsv",
                     sep="\t").user_genome)
tax = pd.read_csv(f"{BASE}/mag_phylogeny/gtdbtk_r232/gtdbtk.ar53.summary.tsv",
                  sep="\t").set_index("user_genome")["classification"].to_dict()

t = A[A["product"].str.contains("thioamitide", case=False, na=False)].copy()
t["mag"] = [by.get((a, c)) for a, c in zip(t.assembly, t.contig)]
t = t.dropna(subset=["mag"])
t["dom"] = ["archaea" if x in ar else "bacteria" for x in t["mag"]]
print(f"binned thioamitide regions: {len(t)} "
      f"({(t.dom=='archaea').sum()} archaeal, {(t.dom=='bacteria').sum()} bacterial)")

# locate each region's GenBank file
def find_gbk(assembly, contig, region):
    n = int(re.sub(r"\D", "", str(region)) or 0)
    pats = [f"{AS}/{assembly}*/{contig}.region{n:03d}.gbk",
            f"{AS}/*{assembly}*/{contig}.region{n:03d}.gbk",
            f"{AS}/*/{contig}.region{n:03d}.gbk"]
    for p in pats:
        hit = glob.glob(p)
        if hit: return hit[0]
    return None

seqs = {"YcaO": [], "TfuA": []}
missing, nocore = 0, 0
for _, r in t.iterrows():
    g = find_gbk(r.assembly, r.contig, r.region)
    if g is None:
        missing += 1; continue
    found = set()
    for rec in SeqIO.parse(g, "genbank"):
        for f in rec.features:
            if f.type != "CDS": continue
            blob = " ".join(f.qualifiers.get("gene_functions", []) +
                            f.qualifiers.get("gene_kind", []) +
                            f.qualifiers.get("product", []))
            aa = f.qualifiers.get("translation", [None])[0]
            if not aa: continue
            for marker in ("YcaO", "TfuA"):
                if re.search(marker, blob, re.I):
                    lab = f"{r.dom[:3]}_{r.mag.split('__')[-1][:18]}_{r.contig[-10:]}"
                    lab = re.sub(r"[^A-Za-z0-9_]", "_", lab)
                    seqs[marker].append((lab, aa)); found.add(marker)
    if not found: nocore += 1

print(f"GenBank not located: {missing} | no YcaO/TfuA found: {nocore}")
for k, v in seqs.items():
    labs = [l for l, _ in v]
    print(f"{k}: {len(v)} sequences ({sum(1 for l in labs if l.startswith('arc'))} archaeal)")
    if v:
        with open(f"{BASE}/thio_{k}.faa", "w") as fh:
            seen = {}
            for lab, aa in v:
                seen[lab] = seen.get(lab, 0) + 1
                fh.write(f">{lab}_{seen[lab]}\n{aa}\n")
        print(f"   wrote thio_{k}.faa")
