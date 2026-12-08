import os, shutil, pandas as pd

# thresholds
MIN_COMP = 70.0
MAX_CONT = 5.0
MAX_HET  = 20.0

for d in [x for x in os.listdir(".") if x.startswith("coassembly_")]:
    bins_dir = os.path.join(d, "bins/dastool/dastool_DASTool_bins")
    checkm_file = os.path.join(d, "bins/dastool/checkm_out/storage/bin_stats_qa.tsv")
    out_dir = os.path.join(d, "bins/dastool/filtered_bins")
    manifest = os.path.join(out_dir, "filtered_manifest.tsv")

    if not os.path.isfile(checkm_file):
        print(f"WARN: {checkm_file} não encontrado — pulando {d}")
        continue

    # limpa diretório de saída
    if os.path.isdir(out_dir):
        for f in os.listdir(out_dir):
            os.remove(os.path.join(out_dir, f))
    else:
        os.makedirs(out_dir)

    # encontra cabeçalho "Bin Id"
    with open(checkm_file) as fh:
        lines = fh.readlines()
    start = next((i for i, line in enumerate(lines) if line.startswith("Bin Id")), None)
    if start is None:
        print(f"WARN: cabeçalho 'Bin Id' não encontrado em {checkm_file}")
        continue

    df = pd.read_csv(checkm_file, sep="\t", skiprows=start)

    # aplica filtros
    passed = df[
        (df["Completeness"] >= MIN_COMP) &
        (df["Contamination"] <= MAX_CONT) &
        (df["Strain heterogeneity"] <= MAX_HET)
    ].copy()

    with open(manifest, "w") as mf:
        mf.write("bin_id\tcompleteness\tcontamination\tstrain_heterogeneity\tsource_fasta\tdest_fasta\n")
        for _, row in passed.iterrows():
            bin_id = row["Bin Id"]
            comp   = row["Completeness"]
            cont   = row["Contamination"]
            het    = row["Strain heterogeneity"]

            candidates = [
                os.path.join(bins_dir, bin_id + ".fa"),
                os.path.join(bins_dir, bin_id + ".fasta"),
                os.path.join(bins_dir, bin_id + ".fas"),
            ]
            src = next((c for c in candidates if os.path.isfile(c)), None)
            if src:
                dest = os.path.join(out_dir, bin_id + ".fa")
                shutil.copy(src, dest)
                mf.write(f"{bin_id}\t{comp:.2f}\t{cont:.2f}\t{het:.2f}\t{src}\t{dest}\n")
                print(f"PASS: {bin_id} (Comp={comp:.2f}, Cont={cont:.2f}, Het={het:.2f})")
            else:
                print(f"WARN: FASTA não encontrado para {bin_id} em {bins_dir}")
