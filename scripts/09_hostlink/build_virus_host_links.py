#!/usr/bin/env python3
"""Build the MAG-vOTU link table from spacer hits and binned proviruses.

Standard library only: no pandas, so it runs in any python3 on the cluster.

  crispr   - a CRISPR spacer from a MAG matches a vOTU over its full length
             with at most SPACER_MAX_MISMATCH mismatches and no gaps
  prophage - a vOTU called as a provirus on a contig that belongs to a MAG

  in : spacer_hits.tsv, derep_catalog.fna.fai, votu_annotated_catalog.tsv
  out: virus_host_links.tsv, virus_host_links_summary.tsv
"""
import csv, os, sys

BASE   = os.environ.get("SALINE_BASE", ".")
MAX_MM = int(os.environ.get("SPACER_MAX_MISMATCH", "1"))

def need(p):
    f = os.path.join(BASE, p)
    if not os.path.exists(f):
        sys.exit("missing input: " + f)
    return f

# ---- contig -> MAG, from headers of the form "<MAG>|<contig>" ----
contig_of, mags, coassemblies, n_contigs = {}, set(), set(), 0
with open(need("derep_catalog.fna.fai")) as fh:
    for line in fh:
        ident = line.split("\t", 1)[0]
        if "|" not in ident:
            sys.exit("derep_catalog.fna.fai headers are not '<MAG>|<contig>': " + ident)
        mag, contig = ident.split("|", 1)
        coa = mag.split("__", 1)[0]
        contig_of[(coa, contig)] = mag
        mags.add(mag); coassemblies.add(coa); n_contigs += 1
print("MAG catalogue: %d MAGs, %d contigs, %d coassemblies"
      % (len(mags), n_contigs, len(coassemblies)))

# longest first, so a coassembly name that prefixes another cannot win wrongly
coa_by_len = sorted(coassemblies, key=len, reverse=True)

# ---- route 1: CRISPR spacers ----
crispr, n_raw = set(), 0
with open(need("spacer_hits.tsv")) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        n_raw += 1
        qseqid, sseqid = f[0], f[1]
        length, mism, gapopen, qlen = int(f[3]), int(f[4]), int(f[5]), int(f[6])
        if gapopen != 0:
            continue
        uncovered = qlen - length
        if uncovered < 0 or mism + uncovered > MAX_MM:
            continue
        crispr.add((qseqid.split("|", 1)[0], sseqid))
print("raw spacer hits: %d" % n_raw)
print("crispr links at <= %d mismatch: %d" % (MAX_MM, len(crispr)))

# ---- route 2: proviruses on binned contigs ----
prophage, n_pro, n_binned = set(), 0, 0
with open(need("votu_annotated_catalog.tsv"), newline="") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    rep_col = None
    for row in rd:
        if rep_col is None:
            rep_col = "vOTU_id" if "vOTU_id" in row else "catalog_id"
        cid = row.get("contig_id") or ""
        if "provirus" not in cid:
            continue
        n_pro += 1
        base = cid.split("|", 1)[0]
        sample = row.get("sample") or ""
        coa = next((c for c in coa_by_len if sample.startswith(c)), None)
        if coa is None:
            continue
        mag = contig_of.get((coa, base))
        if mag is None:
            continue
        n_binned += 1
        prophage.add((mag, row[rep_col]))
print("provirus entries in the catalogue: %d" % n_pro)
print("proviruses on binned contigs: %d -> %d links" % (n_binned, len(prophage)))

# ---- combine, recording the route ----
both = crispr & prophage
rows = ([(v, m, "crispr") for m, v in crispr - both]
        + [(v, m, "prophage") for m, v in prophage - both]
        + [(v, m, "crispr+prophage") for m, v in both])
rows.sort()

with open(os.path.join(BASE, "virus_host_links.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["vOTU", "MAG", "route"])
    w.writerows(rows)

n_crispr   = sum(1 for r in rows if r[2] == "crispr")
n_prophage = sum(1 for r in rows if r[2] == "prophage")
summary = [("links total", len(rows)),
           ("linked MAGs", len({r[1] for r in rows})),
           ("linked vOTUs", len({r[0] for r in rows})),
           ("crispr-only links", n_crispr),
           ("prophage-only links", n_prophage),
           ("both routes", len(both))]
with open(os.path.join(BASE, "virus_host_links_summary.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["metric", "value"]); w.writerows(summary)

print()
for k, v in summary:
    print("%-22s %d" % (k, v))
print("\nwrote virus_host_links.tsv + virus_host_links_summary.tsv")
