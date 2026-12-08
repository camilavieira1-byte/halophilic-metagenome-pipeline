import pandas as pd
from pathlib import Path
import hashlib

import os
BASE = Path(os.environ.get("SALINE_BASE", "."))

def read_fasta(path):
    seqs = {}
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if name:
            seqs[name] = "".join(chunks)
    return seqs

records = []  # (origin, sample, contig_id, sequence, checkv_quality)

# --- genomad side: use the trim decisions already made ---
comp = pd.read_csv(BASE / "comparison_genomad_pipeline_annotated.tsv", sep="\t")
comp = comp[comp["checkv_checkv_quality"].isin(["Complete", "High-quality", "Medium-quality"])]

for sample, group in comp.groupby("sample"):
    viruses = read_fasta(BASE / "checkv_genomad_outputs" / sample / "viruses.fna")
    proviruses = read_fasta(BASE / "checkv_genomad_outputs" / sample / "proviruses.fna")
    for _, row in group.iterrows():
        cid = row["contig_id"]
        seq = None
        if row["recommended_action"] == "trim_at_checkv_boundary":
            seq = next((s for k, s in proviruses.items() if k.startswith(cid)), None)
        else:
            seq = viruses.get(cid)
        if seq:
            records.append(("genomad", sample, cid, seq, row["checkv_checkv_quality"]))

# --- phabox side: checkV tiering + trim, same rule ---
for qs_path in (BASE / "checkv_phabox_outputs").glob("*/quality_summary.tsv"):
    sample = qs_path.parts[-2]
    qs = pd.read_csv(qs_path, sep="\t")
    qs = qs[qs["checkv_quality"].isin(["Complete", "High-quality", "Medium-quality"])]
    viruses = read_fasta(BASE / "checkv_phabox_outputs" / sample / "viruses.fna")
    proviruses = read_fasta(BASE / "checkv_phabox_outputs" / sample / "proviruses.fna")
    for _, row in qs.iterrows():
        cid = row["contig_id"]
        seq = None
        if row["provirus"] == "Yes":
            seq = next((s for k, s in proviruses.items() if k.startswith(cid)), None)
        else:
            seq = viruses.get(cid)
        if seq:
            records.append(("phabox", sample, cid, seq, row["checkv_quality"]))

df = pd.DataFrame(records, columns=["origin", "sample", "contig_id", "sequence", "checkv_quality"])
df["seq_hash"] = df["sequence"].apply(lambda s: hashlib.md5(s.encode()).hexdigest())

before = len(df)
origins_per_hash = df.groupby("seq_hash")["origin"].apply(lambda x: "+".join(sorted(set(x))))
df["called_by"] = df["seq_hash"].map(origins_per_hash)
df_dedup = df.drop_duplicates(subset="seq_hash", keep="first")
after = len(df_dedup)

print(f"{before} sequences before dedup, {after} after ({before - after} exact duplicates removed)")
print(df_dedup["called_by"].value_counts())

with open(BASE / "catalog_main_nonredundant.fasta", "w") as f:
    for _, row in df_dedup.iterrows():
        f.write(f">{row['sample']}|{row['contig_id']}|called_by={row['called_by']}\n{row['sequence']}\n")

df_dedup.drop(columns="sequence").to_csv(BASE / "catalog_main_nonredundant.tsv", sep="\t", index=False)
