#!/usr/bin/env python3
"""Write the iTOL virus-host link rings for both trees, from the link table.

The ring colour lives in the file header, not in the iTOL session, so it is set
here: changing it in the iTOL interface does not survive an export.

  in : virus_host_links.tsv, the two GTDB-Tk summaries
  out: itol_viruslink_bac120.txt, itol_viruslink_ar53.txt
"""
import csv, os, sys

BASE  = os.environ.get("SALINE_BASE", ".")
COLOR = os.environ.get("ITOL_LINK_COLOR", "#000000")

linked = set()
with open(os.path.join(BASE, "virus_host_links.tsv"), newline="") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        linked.add(row["MAG"])

HEADER = ["DATASET_BINARY", "SEPARATOR TAB", "DATASET_LABEL\tVirus-host link",
          "COLOR\t" + COLOR, "FIELD_SHAPES\t2", "FIELD_LABELS\tlinked",
          "FIELD_COLORS\t" + COLOR, "MARGIN\t6", "DATA"]

for summary, out in (("gtdbtk.bac120.summary.tsv", "itol_viruslink_bac120.txt"),
                     ("gtdbtk.ar53.summary.tsv",   "itol_viruslink_ar53.txt")):
    path = os.path.join(BASE, "mag_phylogeny", "gtdbtk_r232", summary)
    if not os.path.exists(path):
        sys.exit("missing input: " + path)
    with open(path, newline="") as fh:
        genomes = [r["user_genome"] for r in csv.DictReader(fh, delimiter="\t")]
    rows = ["%s\t%d" % (g, 1 if g in linked else -1) for g in genomes]
    with open(os.path.join(BASE, out), "w") as fh:
        fh.write("\n".join(HEADER + rows) + "\n")
    print("%s: %d genomes, %d marked" % (out, len(genomes),
                                         sum(1 for g in genomes if g in linked)))
