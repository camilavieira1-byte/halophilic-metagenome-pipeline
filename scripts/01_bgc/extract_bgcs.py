#!/usr/bin/env python3
"""Extract BGC region nucleotide sequences + metadata from antiSMASH output."""
import re
import glob, os
from collections import Counter
from Bio import SeqIO

ROOT = "/ibex/project/c2233/phages_camila/antismash_outputs"
FNA  = "/ibex/project/c2233/phages_camila/bgc_regions.fna"
TSV  = "/ibex/project/c2233/phages_camila/bgc_regions_metadata.tsv"

rows, n_files, n_skip = [], 0, 0
with open(FNA, "w") as fa:
    for d in sorted(glob.glob(os.path.join(ROOT, "*"))):
        if not os.path.isdir(d):
            continue
        assembly = re.sub(r"_part\d+$", "", os.path.basename(d).replace("_eukrep_prok", ""))
        for gb in sorted(glob.glob(os.path.join(d, "*region*.gbk"))):
            n_files += 1
            try:
                rec = SeqIO.read(gb, "genbank")
            except Exception:
                n_skip += 1
                continue
            reg = next((f for f in rec.features if f.type == "region"), None)
            if reg is None:
                n_skip += 1
                continue
            q      = reg.qualifiers
            num    = q.get("region_number", ["?"])[0]
            prod   = ";".join(q.get("product", ["unknown"]))
            edge   = q.get("contig_edge", ["False"])[0]
            start  = int(reg.location.start)
            end    = int(reg.location.end)
            seq    = str(rec.seq[start:end])
            contig = rec.id
            bid    = f"{assembly}|{contig}|region{num}"
            fa.write(f">{bid}\n")
            for i in range(0, len(seq), 80):
                fa.write(seq[i:i+80] + "\n")
            rows.append((bid, assembly, contig, num, prod, edge, str(len(seq))))

with open(TSV, "w") as out:
    out.write("bgc_id\tassembly\tcontig\tregion\tproduct\tcontig_edge\tlength\n")
    for r in rows:
        out.write("\t".join(r) + "\n")

edge = Counter(r[5] for r in rows)
prod = Counter(p for r in rows for p in r[4].split(";"))
lens = sorted(int(r[6]) for r in rows)
print(f"gbk files read    : {n_files}  (skipped {n_skip})")
print(f"BGC regions       : {len(rows)}")
print(f"assemblies        : {len({r[1] for r in rows})}")
print(f"contig_edge=True  : {edge.get('True',0)} ({100*edge.get('True',0)/max(len(rows),1):.1f}%)")
if lens:
    print(f"length median/max : {lens[len(lens)//2]:,} / {lens[-1]:,} bp")
print("\ntop 15 products:")
for p, c in prod.most_common(15):
    print(f"  {p:<28} {c}")
