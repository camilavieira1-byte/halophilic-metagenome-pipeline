#!/usr/bin/env python3
import pandas as pd
import glob
import os
from pathlib import Path

def read_qa_table(qa_path: str) -> pd.DataFrame:
    # pula linhas até encontrar o cabeçalho "Bin Id"
    with open(qa_path) as fh:
        lines = fh.readlines()
    start = None
    for i, line in enumerate(lines):
        if line.startswith("Bin Id"):
            start = i
            break
    if start is None:
        raise RuntimeError(f"Não encontrei cabeçalho 'Bin Id' em {qa_path}")
    return pd.read_csv(qa_path, sep="\t", skiprows=start)

for qa in glob.glob("coassembly_*/bins/dastool/checkm_out/storage/bin_stats_qa.tsv"):
    try:
        df = read_qa_table(qa)
    except Exception as e:
        print(f"SKIP QA parse: {qa} ({e})")
        continue

    # caminho correto do manifest
    manifest = Path(qa).parents[2] / "filtered_bins" / "filtered_manifest.tsv"

    if not manifest.exists():
        print(f"SKIP: manifest não existe -> {manifest}")
        continue

    try:
        mdf = pd.read_csv(manifest, sep="\t")
    except Exception as e:
        print(f"SKIP manifest parse: {manifest} ({e})")
        continue

    if "Bin Id" not in mdf.columns:
        print(f"SKIP: manifest sem coluna 'Bin Id' -> {manifest}")
        continue

    # merge pelos Bin Id
    merged = mdf.merge(
        df[["Bin Id", "Strain heterogeneity"]],
        on="Bin Id",
        how="left",
        suffixes=("", "_qa")
    )

    # backup antes de sobrescrever
    backup = manifest.with_suffix(".bak")
    if not backup.exists():
        os.rename(manifest, backup)

    merged.to_csv(manifest, sep="\t", index=False)
    print(f"Updated {manifest} | bins: {len(mdf)} | heterogeneity filled: {merged['Strain heterogeneity'].notna().sum()}")
