#!/usr/bin/env Rscript
# ============================================================================
# check_outliers.R
#
# Two samples dominate the NMDS of their layer by two orders of magnitude:
#   GCF   SAMEA8800960   152x further from the centre than any other sample
#   vOTU  SAMN03025392   263x
# SAMEA8800960 is the accession before SAMEA8800961-8800964, the four already
# excluded for detecting nothing. The question is whether these two are
# effectively non-detections that passed the filter.
#
# Prints richness, rank and read depth for them, their study neighbours, and
# the dataset as a whole. Decides nothing; just reports.
# ============================================================================

BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)

SETS <- list(GCF  = "gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz",
             vOTU = "votu_biosample_abundance_r0.5_f300.0.tsv.gz",
             MAG  = "mag_biosample_abundance_r0.5_f300.0.tsv.gz")

WATCH <- c("SAMEA8800960", "SAMEA8800961", "SAMEA8800962",
           "SAMEA8800963", "SAMEA8800964", "SAMN03025392")

META <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rownames(META) <- META$BioSample
RC <- read.delim("biosample_read_counts.tsv"); rownames(RC) <- RC$BioSample

cat("=== metadata for the watched samples ===\n")
mm <- META[intersect(WATCH, rownames(META)),
           c("BioSample", "Environment", "Site", "Latitude", "Longitude")]
mm$reads <- RC[rownames(mm), "reads"]
print(mm, row.names = FALSE)

for (nm in names(SETS)) {
  X <- as.matrix(read.delim(gzfile(SETS[[nm]]), row.names = 1, check.names = FALSE))
  rich <- colSums(X > 0)
  cat(sprintf("\n=== %s : %d features x %d samples ===\n", nm, nrow(X), ncol(X)))
  cat("richness across all samples:\n"); print(summary(rich))
  cat(sprintf("samples with 0 features: %d; with < 5: %d; with < 20: %d\n",
              sum(rich == 0), sum(rich < 5), sum(rich < 20)))

  present <- intersect(WATCH, names(rich))
  if (length(present)) {
    tab <- data.frame(BioSample = present,
                      richness  = rich[present],
                      rank_low  = rank(rich, ties.method = "min")[present],
                      pct_of_median = round(100 * rich[present] / median(rich), 2),
                      row.names = NULL)
    print(tab, row.names = FALSE)
  }
  cat("ten lowest-richness samples:\n")
  lo <- sort(rich)[1:10]
  print(data.frame(BioSample = names(lo), richness = unname(lo),
                   env = META[names(lo), "Environment"]), row.names = FALSE)
}
