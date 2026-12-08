#!/usr/bin/env Rscript
# ============================================================================
# nmds_three.R  --  NMDS of the three data layers, as an alternative to PCoA
#
# Why: the existing PCoAs are dominated by Halite and Subsurface. On the
# first two axes, 57% (GCF), 56% (vOTU) and 75% (MAG) of BioSamples fall in a
# central cluster holding 10 of the 11 environments, so habitat structure that
# PERMANOVA detects (F = 24.4 / 18.8 / 21.8) is not visible. NMDS works on
# ranks, so saturated dissimilarities should stop dominating the display.
#
# Decides whether Figure 5 gets ordination panels at all: the same degeneracy
# diagnostics are printed for the NMDS result, so no second round trip.
#
# Writes: nmds_scores.csv      long: dataset, BioSample, NMDS1, NMDS2, habitat
#         nmds_stress.tsv      stress, converged, n tries, linear fit R2
#         bray_<set>.rds       the Bray matrices, so nothing recomputes these
# ============================================================================

suppressPackageStartupMessages(library(vegan))

BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)
set.seed(1)
K      <- 2     # dimensions
TRYMAX <- 50

T0 <- Sys.time()
step <- function(...) {
  cat(sprintf("[%7.1fs] %s\n",
      as.numeric(difftime(Sys.time(), T0, units = "secs")), paste0(...)))
  flush.console()
}

# ---- load, filtered exactly as decay_sites_both.R / figure1_v2.R ------------
META <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rownames(META) <- META$BioSample
RC <- read.delim("biosample_read_counts.tsv"); rownames(RC) <- RC$BioSample
SETS <- list(GCF  = "gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz",
             vOTU = "votu_biosample_abundance_r0.5_f300.0.tsv.gz",
             MAG  = "mag_biosample_abundance_r0.5_f300.0.tsv.gz")

MATS <- list(); KEEP <- NULL
for (nm in names(SETS)) {
  X <- as.matrix(read.delim(gzfile(SETS[[nm]]), row.names = 1, check.names = FALSE))
  MATS[[nm]] <- X
  s <- colnames(X)[colSums(X) > 0]
  s <- s[s %in% rownames(META) & s %in% rownames(RC)]
  s <- s[!is.na(META[s, "Latitude"]) & !is.na(META[s, "Longitude"]) & RC[s, "reads"] > 0]
  KEEP <- if (is.null(KEEP)) s else intersect(KEEP, s)
}
m <- META[KEEP, ]
step(length(KEEP), " BioSamples pass the common filter (expect 638)")

# ---- NMDS per layer ---------------------------------------------------------
# central-cluster diagnostic, same definition used on the PCoA coordinates
blob <- function(xy) {
  cen  <- apply(xy, 2, median)
  r    <- sqrt(rowSums(sweep(xy, 2, cen)^2))
  near <- r < 0.15 * (max(xy) - min(xy))
  c(pct = 100 * mean(near), nenv = length(unique(m$Environment[near])))
}
topss <- function(v) {
  ss <- (v - mean(v))^2
  sum(sort(ss, decreasing = TRUE)[1:max(1, floor(0.05 * length(v)))]) / sum(ss)
}

SC <- list(); ST <- list()
for (nm in names(SETS)) {
  step("=== ", nm, " ===")
  Y <- decostand(t(MATS[[nm]][, KEEP, drop = FALSE]), "hellinger")
  DM <- vegdist(Y, "bray")
  saveRDS(DM, sprintf("bray_%s.rds", nm))
  step("  Bray done, running metaMDS (k = ", K, ", trymax = ", TRYMAX, ")")

  M <- metaMDS(DM, k = K, trymax = TRYMAX, autotransform = FALSE,
               trace = 1, plot = FALSE)
  xy <- scores(M, display = "sites")
  colnames(xy) <- paste0("NMDS", seq_len(ncol(xy)))

  fit <- summary(lm(as.vector(DM) ~ as.vector(dist(xy))))$r.squared
  b   <- blob(xy[, 1:2])
  step(sprintf("  stress %.4f  converged %s  linear fit R2 %.3f",
               M$stress, M$converged, fit))
  step(sprintf("  central cluster %.1f%% of samples, %d of 11 environments",
               b["pct"], b["nenv"]))
  step(sprintf("  top5%%SS  NMDS1 %.3f  NMDS2 %.3f",
               topss(xy[, 1]), topss(xy[, 2])))

  SC[[nm]] <- data.frame(dataset = nm, BioSample = rownames(xy), xy,
                         habitat = m[rownames(xy), "Environment"],
                         Site    = m[rownames(xy), "Site"],
                         row.names = NULL)
  ST[[nm]] <- data.frame(dataset = nm, k = K, stress = M$stress,
                         converged = M$converged, tries = M$tries,
                         linear_fit_r2 = fit,
                         blob_pct = unname(b["pct"]), blob_envs = unname(b["nenv"]),
                         top5ss_1 = topss(xy[, 1]), top5ss_2 = topss(xy[, 2]))
}

write.csv(do.call(rbind, SC), "nmds_scores.csv", row.names = FALSE)
write.table(do.call(rbind, ST), "nmds_stress.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)

cat("\n")
print(do.call(rbind, ST), row.names = FALSE, digits = 4)
cat("\nstress: <0.05 excellent, <0.10 good, <0.20 usable, >0.20 do not trust the picture\n")
cat("compare blob_pct with the PCoA values: GCF 57.2, vOTU 56.1, MAG 75.4\n")
cat("if blob_pct stays high, ordination is the wrong panel for Figure 5\n")
step("wrote nmds_scores.csv, nmds_stress.tsv, bray_*.rds")
