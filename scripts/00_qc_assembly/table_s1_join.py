#!/usr/bin/env python3
"""Add pooling and environment columns to Table S1."""
import csv, os, collections

OUT  = os.environ.get("SALINE_BASE", ".")
MAN  = os.path.join(os.environ.get("READS_BASE", "."),
       "coassemblies_all", "mapping_manifest.tsv")

# run -> coassembly, from the read path in column 2
run2co = {}
with open(MAN) as fh:
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 2 and "/" in p[1]:
            run2co[p[0]] = p[1].split("/")[0]
print(f"manifest: {len(run2co)} runs over {len(set(run2co.values()))} coassemblies")

# run -> BioSample, bases
run2bs, run2bases = {}, {}
with open(f"{OUT}/analysis_metadata_v4_runs.csv") as fh:
    for r in csv.DictReader(fh):
        run2bs[r["Run_ID"]] = r["BioSample"]
        try:    run2bases[r["Run_ID"]] = float(r["Bases"])
        except: run2bases[r["Run_ID"]] = 0.0

bs2env = {}
with open(f"{OUT}/analysis_metadata_v4_biosamples.csv") as fh:
    for r in csv.DictReader(fh):
        bs2env[r["BioSample"]] = r.get("Environment", "")

runs  = collections.Counter()
samp  = collections.defaultdict(set)
bases = collections.Counter()
envs  = collections.defaultdict(set)
miss  = 0
for run, co in run2co.items():
    runs[co] += 1
    bases[co] += run2bases.get(run, 0.0)
    bs = run2bs.get(run)
    if bs:
        samp[co].add(bs)
        e = bs2env.get(bs)
        if e: envs[co].add(e)
    else:
        miss += 1
print(f"runs with no BioSample record: {miss}")

rows = []
with open(f"{OUT}/table_s1_assembly.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        co = r["coassembly"]
        rows.append(dict(
            coassembly  = co,
            runs        = runs.get(co, 0),
            biosamples  = len(samp.get(co, ())),
            input_Gb    = round(bases.get(co, 0) / 1e9, 2),
            environment = ";".join(sorted(envs.get(co, ()))) or "NA",
            **{k: r[k] for k in r if k != "coassembly"}))

with open(f"{OUT}/table_s1_assembly.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
    w.writeheader(); w.writerows(rows)

print(f"\nwrote table_s1_assembly.tsv with {len(rows)} rows, {len(rows[0])} columns")
print(f"  runs placed       {sum(r['runs'] for r in rows)} of 1051")
print(f"  BioSamples placed {sum(r['biosamples'] for r in rows)}")
print(f"  coassemblies with no manifest entry: "
      f"{sum(1 for r in rows if r['runs'] == 0)}")
print("\n--- coassemblies spanning more than one environment ---")
for r in rows:
    if ";" in r["environment"]:
        print(f"  {r['coassembly'][:46]:48s} {r['environment']}")
