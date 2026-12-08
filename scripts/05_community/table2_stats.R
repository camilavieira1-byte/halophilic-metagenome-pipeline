#!/usr/bin/env Rscript
# Table 2 - community structure statistics for GCF, vOTU and MAG.
# Reproduces the specifications written in the manuscript Methods:
#   Hellinger-transformed abundance, Bray-Curtis dissimilarity
#   adonis2 marginal terms, 999 permutations, habitat tested against log depth
#   betadisper with anova reported alongside
#   Mantel and partial Mantel, Spearman, 999 permutations
# Writes every number to a file so the table traces to a result, not a log.

suppressPackageStartupMessages(library(vegan))
set.seed(1)
PERM <- 999

NCPU <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
if (is.na(NCPU) || NCPU < 1) NCPU <- 1
T0 <- Sys.time()
step <- function(...) {
  cat(sprintf("[%7.1fs] %s\n",
      as.numeric(difftime(Sys.time(), T0, units = "secs")), paste0(...)))
  flush.console()
}
step("start; cores = ", NCPU, ", permutations = ", PERM)

# ---------- inputs -------------------------------------------------------
meta <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rc   <- read.delim("biosample_read_counts.tsv", stringsAsFactors = FALSE)
names(rc)[1] <- "BioSample"
meta <- merge(meta, rc, by = "BioSample")

meta <- meta[!is.na(meta$Latitude) & !is.na(meta$Longitude) &
             !is.na(meta$reads)    & meta$reads > 0, ]
meta$logdepth <- log10(meta$reads)
meta$habitat  <- meta$Environment
cat("BioSamples with coordinates and read counts:", nrow(meta), "\n")

find1 <- function(pats) {
  for (p in pats) { h <- Sys.glob(p); if (length(h)) return(h[1]) }
  stop("no file matched any of: ", paste(pats, collapse = ", "))
}
FILES <- list(
  GCF  = find1("gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz"),
  vOTU = find1("votu_biosample_abundance_r0.5_f300.0.tsv.gz"),
  MAG  = find1(c("mag_biosample_abundance_r0.5_f300.0.tsv.gz",
                 "MAG_biosample_abundance_r0.5_f300.0.tsv.gz"))
)
for (n in names(FILES)) cat("  ", n, "->", FILES[[n]], "\n")

# ---------- load, align on one common sample set -------------------------
raw <- lapply(FILES, function(f)
  as.matrix(read.delim(gzfile(f), row.names = 1, check.names = FALSE)))

common <- Reduce(intersect, c(list(meta$BioSample), lapply(raw, colnames)))
cat("BioSamples shared by all three matrices:", length(common), "\n")

# BioSamples in the matrices with no metadata row - reported, not silently lost
in_mat <- Reduce(intersect, lapply(raw, colnames))
orphan <- setdiff(in_mat, meta$BioSample)
if (length(orphan))
  cat("NOTE:", length(orphan), "BioSample(s) in the matrices but absent from the",
      "metadata:", paste(orphan, collapse = ", "), "\n")

# NA cells would propagate through the transform
nas <- sapply(raw, function(x) sum(is.na(x[, common, drop = FALSE])))
if (any(nas > 0)) {
  cat("NOTE: NA cells set to zero -",
      paste(sprintf("%s %d", names(nas), nas), collapse = ", "), "\n")
  raw <- lapply(raw, function(x) { x[is.na(x)] <- 0; x })
}

# Hellinger divides by the sample total, so a sample detecting nothing becomes
# NaN. Drop those, and say which: a zero total is a result, not a defect.
tot <- sapply(raw, function(x) colSums(x[, common, drop = FALSE]))
zero_any <- apply(tot, 1, function(v) any(!is.finite(v) | v <= 0))
if (any(zero_any)) {
  cat("dropping", sum(zero_any), "BioSample(s) with a zero total in at least one matrix\n")
  for (nm in colnames(tot)) {
    z <- rownames(tot)[tot[, nm] <= 0]
    if (length(z)) cat("   ", nm, ":", length(z), "->",
                       paste(head(z, 12), collapse = ", "), "\n")
  }
  common <- common[!zero_any]
  cat("BioSamples retained:", length(common), "\n")
}

md <- meta[match(common, meta$BioSample), ]
md$habitat <- factor(md$habitat)

# drop habitats with a single sample: betadisper cannot form a group variance
tab <- table(md$habitat)
if (any(tab < 2)) {
  drop <- names(tab)[tab < 2]
  cat("dropping single-sample habitats:", paste(drop, collapse = ", "), "\n")
  keep <- !(as.character(md$habitat) %in% drop)
  md <- md[keep, ]; common <- common[keep]
  md$habitat <- droplevels(md$habitat)
}
cat("final n =", nrow(md), "across", nlevels(md$habitat), "habitats\n\n")

hel <- list(); bray <- list()
for (nm in names(raw)) {
  step("Hellinger + Bray-Curtis: ", nm, " (", nrow(raw[[nm]]), " features)")
  hel[[nm]]  <- decostand(t(raw[[nm]][, common, drop = FALSE]), "hellinger")
  bray[[nm]] <- vegdist(hel[[nm]], method = "bray")
}

# ---------- geographic distance (Haversine) ------------------------------
hav <- function(lat1, lon1, lat2, lon2) {
  R <- 6371; p <- pi / 180
  a <- sin((lat2 - lat1) * p / 2)^2 +
       cos(lat1 * p) * cos(lat2 * p) * sin((lon2 - lon1) * p / 2)^2
  2 * R * asin(pmin(1, sqrt(a)))
}
n <- nrow(md); G <- matrix(0, n, n)
for (i in seq_len(n)) G[i, ] <- hav(md$Latitude[i], md$Longitude[i],
                                   md$Latitude,     md$Longitude)
geo   <- as.dist(G)
depth <- dist(md$logdepth)          # difference in log sequencing depth

# ---------- collect results ---------------------------------------------
rows <- list()
add  <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)

for (nm in names(bray)) {
  D <- bray[[nm]]

  # PERMANOVA, marginal terms: habitat tested against log depth
  step(nm, ": adonis2 (marginal, ", PERM, " permutations)")
  ad <- adonis2(D ~ habitat + logdepth, data = md,
                by = "margin", permutations = PERM, parallel = NCPU)
  for (trm in setdiff(rownames(ad), c("Residual", "Total"))) {
    add(dataset = nm, test = "PERMANOVA (adonis2, marginal)", term = trm,
        statistic = "F", value = round(ad[trm, "F"], 3),
        r2 = round(ad[trm, "R2"], 4),
        df = ad[trm, "Df"], p = ad[trm, "Pr(>F)"], n = nrow(md))
  }
  add(dataset = nm, test = "PERMANOVA (adonis2, marginal)", term = "Residual",
      statistic = NA, value = NA, r2 = round(ad["Residual", "R2"], 4),
      df = ad["Residual", "Df"], p = NA, n = nrow(md))

  # multivariate dispersion
  step(nm, ": betadisper")
  bd <- betadisper(D, md$habitat)
  an <- anova(bd)
  add(dataset = nm, test = "betadisper (anova)", term = "habitat",
      statistic = "F", value = round(an[1, "F value"], 3), r2 = NA,
      df = an[1, "Df"], p = an[1, "Pr(>F)"], n = nrow(md))
  # per-habitat mean distance to centroid, so the caption can state the spread
  mh <- tapply(bd$distances, md$habitat, mean)
  for (h in names(mh))
    add(dataset = nm, test = "betadisper mean distance to centroid",
        term = h, statistic = "mean", value = round(mh[[h]], 4), r2 = NA,
        df = sum(md$habitat == h), p = NA, n = nrow(md))

  # Mantel against geography, and partial Mantel controlling for depth
  step(nm, ": Mantel and partial Mantel")
  mt <- mantel(D, geo, method = "spearman", permutations = PERM, parallel = NCPU)
  add(dataset = nm, test = "Mantel vs geographic distance", term = "geography",
      statistic = "r", value = round(mt$statistic, 4), r2 = NA,
      df = NA, p = mt$signif, n = nrow(md))
  mp <- mantel.partial(D, geo, depth, method = "spearman",
                       permutations = PERM, parallel = NCPU)
  add(dataset = nm, test = "Partial Mantel vs geography | log depth",
      term = "geography", statistic = "r", value = round(mp$statistic, 4),
      r2 = NA, df = NA, p = mp$signif, n = nrow(md))
  md_ <- mantel(D, depth, method = "spearman", permutations = PERM, parallel = NCPU)
  add(dataset = nm, test = "Mantel vs difference in log depth", term = "logdepth",
      statistic = "r", value = round(md_$statistic, 4), r2 = NA,
      df = NA, p = md_$signif, n = nrow(md))
}

# cross-dataset coupling: the three data types against one another
prs <- combn(names(bray), 2, simplify = FALSE)
for (p in prs) {
  step("cross-dataset Mantel: ", paste(p, collapse = " vs "))
  mt <- mantel(bray[[p[1]]], bray[[p[2]]], method = "spearman",
               permutations = PERM, parallel = NCPU)
  add(dataset = paste(p, collapse = " vs "), test = "Mantel between data types",
      term = paste(p, collapse = "-"), statistic = "r",
      value = round(mt$statistic, 4), r2 = NA, df = NA, p = mt$signif, n = nrow(md))
  mp <- mantel.partial(bray[[p[1]]], bray[[p[2]]], geo,
                       method = "spearman", permutations = PERM, parallel = NCPU)
  add(dataset = paste(p, collapse = " vs "),
      test = "Partial Mantel between data types | geography",
      term = paste(p, collapse = "-"), statistic = "r",
      value = round(mp$statistic, 4), r2 = NA, df = NA, p = mp$signif, n = nrow(md))
}

out <- do.call(rbind, rows)
write.table(out, "table2_community_stats.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE, na = "")
cat("\nwrote table2_community_stats.tsv  (", nrow(out), "rows )\n")
print(out[out$test == "PERMANOVA (adonis2, marginal)", ], row.names = FALSE)
cat("\n")
print(out[grepl("^Mantel|^Partial", out$test), ], row.names = FALSE)
