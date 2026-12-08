#!/usr/bin/env python3
import numpy as np, pandas as pd

import os
BASE = os.environ.get("SALINE_BASE", ".")
C = pd.read_csv(f"{BASE}/mag_class_counts.tsv.gz", sep="\t", index_col=0)
print(f"classes x MAGs: {C.shape}")

# --- ring 1: total BGC regions per MAG (bar) ---
tot = C.sum(axis=0).astype(int)
with open(f"{BASE}/itol_bgc_count.txt", "w") as o:
    o.write("DATASET_SIMPLEBAR\nSEPARATOR TAB\n")
    o.write("DATASET_LABEL\tBGC regions\nCOLOR\t#4575b4\n")
    o.write("WIDTH\t120\nMARGIN\t15\nBORDER_WIDTH\t0\n")
    o.write("DATASET_SCALE\t5\t10\t15\t20\nDATA\n")
    for m, v in tot.items():
        o.write(f"{m}\t{v}\n")
print(f"wrote itol_bgc_count.txt  ({len(tot)} MAGs, max {tot.max()})")

# --- ring 2: presence of four classes spanning the inheritance gradient ---
sel = [("terpene",      "#1b9e77"),   # near-universal
       ("ectoine",      "#d95f02"),   # inherited, bacteria only
       ("NRPS",         "#7570b3"),   # mobile
       ("thioamitides", "#e7298a")]   # scattered, archaea-enriched
sel = [(c, col) for c, col in sel if c in C.index]
P = (C.loc[[c for c, _ in sel]] > 0).astype(int)
with open(f"{BASE}/itol_bgc_classes.txt", "w") as o:
    o.write("DATASET_BINARY\nSEPARATOR TAB\n")
    o.write("DATASET_LABEL\tBGC classes\nCOLOR\t#000000\n")
    o.write("FIELD_SHAPES\t" + "\t".join(["2"] * len(sel)) + "\n")
    o.write("FIELD_LABELS\t" + "\t".join(c for c, _ in sel) + "\n")
    o.write("FIELD_COLORS\t" + "\t".join(col for _, col in sel) + "\n")
    o.write("MARGIN\t10\nDATA\n")
    for m in P.columns:
        o.write(m + "\t" + "\t".join(str(int(v)) for v in P[m].values) + "\n")
print(f"wrote itol_bgc_classes.txt  ({', '.join(c for c, _ in sel)})")
for c, _ in sel:
    print(f"  {c:<16} {int((C.loc[c] > 0).sum()):>5} MAGs")
