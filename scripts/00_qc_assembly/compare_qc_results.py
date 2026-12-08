#!/usr/bin/env python3
import pandas as pd
from pathlib import Path

import os
BASE = Path(os.environ.get("SALINE_BASE", "."))

# ---------- genomad pipeline: virus calls scored by BOTH phabox contamination and checkv ----------
genomad_rows = []
for phabox_tsv in sorted((BASE / "phabox_contamination_genomad").glob("*/final_prediction/contamination_prediction.tsv")):
    sample = phabox_tsv.parts[-3]
    checkv_tsv = BASE / "checkv_genomad_outputs" / sample / "quality_summary.tsv"

    pb = pd.read_csv(phabox_tsv, sep="\t").add_prefix("phabox_")
    pb = pb.rename(columns={"phabox_Accession": "contig_id"})

    if checkv_tsv.exists():
        cv = pd.read_csv(checkv_tsv, sep="\t").add_prefix("checkv_")
        cv = cv.rename(columns={"checkv_contig_id": "contig_id"})
        merged = pb.merge(cv, on="contig_id", how="outer")
    else:
        print(f"WARNING: no checkv output for {sample}")
        merged = pb

    merged.insert(0, "sample", sample)
    genomad_rows.append(merged)

genomad_comparison = pd.concat(genomad_rows, ignore_index=True)
genomad_comparison.to_csv(BASE / "comparison_genomad_pipeline.tsv", sep="\t", index=False)
print(f"genomad pipeline: {genomad_comparison.shape[0]} contigs across {genomad_comparison['sample'].nunique()} samples")

both_scored = genomad_comparison.dropna(subset=["phabox_Provirus", "checkv_provirus"])
if len(both_scored):
    agree = (both_scored["phabox_Provirus"] == both_scored["checkv_provirus"]).mean() * 100
    print(f"  -> {len(both_scored)} contigs scored by both tools, {agree:.1f}% agree on provirus call")

# ---------- phabox pipeline: its own predicted_virus.fa scored by checkv ----------
phabox_rows = []
for checkv_tsv in sorted((BASE / "checkv_phabox_outputs").glob("*/quality_summary.tsv")):
    sample = checkv_tsv.parts[-2]
    cv = pd.read_csv(checkv_tsv, sep="\t")
    cv.insert(0, "sample", sample)
    phabox_rows.append(cv)

phabox_checkv = pd.concat(phabox_rows, ignore_index=True)
phabox_checkv.to_csv(BASE / "checkv_on_phabox_predicted_virus.tsv", sep="\t", index=False)
print(f"phabox predicted_virus + checkv: {phabox_checkv.shape[0]} contigs across {phabox_checkv['sample'].nunique()} samples")

# ---------- phabox's own contamination check on its uncertain sequences (separate contig set) ----------
uncertain_rows = []
for phabox_tsv in sorted((BASE / "phabox_outputs").glob("*/final_prediction/contamination_prediction.tsv")):
    sample = phabox_tsv.parts[-3]
    pb = pd.read_csv(phabox_tsv, sep="\t")
    pb.insert(0, "sample", sample)
    uncertain_rows.append(pb)

phabox_uncertain = pd.concat(uncertain_rows, ignore_index=True)
phabox_uncertain.to_csv(BASE / "phabox_contamination_on_uncertain.tsv", sep="\t", index=False)
print(f"phabox uncertain-sequence contamination: {phabox_uncertain.shape[0]} contigs across {phabox_uncertain['sample'].nunique()} samples")
