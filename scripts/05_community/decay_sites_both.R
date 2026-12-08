#!/usr/bin/env Rscript
# Distance-decay at BioSample level and at both site definitions.
#
# Reproduces the published BioSample slopes (-0.292 GCF, -0.571 vOTU,
# -0.302 MAG) and the 191-coordinate site slopes (-0.205, -0.300, -0.136)
# as a check, then adds the 121 curated-site grouping.
#
# Same construction as varpart_sites_both.R: Hellinger per BioSample, averaged
# per site, Bray-Curtis between sites, lm(log(1 - Bray + 1e-6) ~ log(km)).

library(vegan)
BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)
OUT  <- "decay_sites_both.tsv"
EPS  <- 1e-6

T0 <- Sys.time()
step <- function(...) {
  cat(sprintf("[%7.1fs] %s\n",
      as.numeric(difftime(Sys.time(), T0, units = "secs")), paste0(...)))
  flush.console()
}

hav <- function(lat1, lon1, lat2, lon2, r = 6378.137) {
  p <- pi / 180
  a <- sin((lat2 - lat1) * p / 2)^2 +
       cos(lat1 * p) * cos(lat2 * p) * sin((lon2 - lon1) * p / 2)^2
  2 * r * asin(pmin(1, sqrt(a)))
}
geo_km <- function(lat, lon) {
  n <- length(lat); G <- matrix(0, n, n)
  for (i in seq_len(n)) G[i, ] <- hav(lat[i], lon[i], lat, lon)
  as.dist(G)
}

META <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rownames(META) <- META$BioSample
RC <- read.delim("biosample_read_counts.tsv"); rownames(RC) <- RC$BioSample
SETS <- list(GCF  = "gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz",
             vOTU = "votu_biosample_abundance_r0.5_f300.0.tsv.gz",
             MAG  = "mag_biosample_abundance_r0.5_f300.0.tsv.gz")

KEEP <- NULL
for (nm in names(SETS)) {
  X <- as.matrix(read.delim(gzfile(SETS[[nm]]), row.names = 1, check.names = FALSE))
  s <- colnames(X)[colSums(X) > 0]
  s <- s[s %in% rownames(META) & s %in% rownames(RC)]
  s <- s[!is.na(META[s, "Latitude"]) & !is.na(META[s, "Longitude"]) & RC[s, "reads"] > 0]
  KEEP <- if (is.null(KEEP)) s else intersect(KEEP, s)
}
m <- META[KEEP, ]
step(length(KEEP), " BioSamples pass the common filter")

GROUPINGS <- list(
  biosample = factor(KEEP, levels = KEEP),
  site      = factor(ifelse(is.na(m$Site) | m$Site == "",
                            paste0("__nosite_", seq_len(nrow(m))), m$Site)),
  coord     = factor(paste(m$Latitude, m$Longitude, sep = "_")))

rows <- list()
add  <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)

for (gname in names(GROUPINGS)) {
  site <- GROUPINGS[[gname]]; lv <- levels(site)
  step("=== grouping '", gname, "': ", nlevels(site), " units ===")

  slat <- as.numeric(tapply(m$Latitude,  site, mean)[lv])
  slon <- as.numeric(tapply(m$Longitude, site, mean)[lv])
  geo  <- geo_km(slat, slon)

  for (nm in names(SETS)) {
    X <- as.matrix(read.delim(gzfile(SETS[[nm]]), row.names = 1,
                              check.names = FALSE))[, KEEP, drop = FALSE]
    X <- X[rowSums(X) > 0, , drop = FALSE]
    H <- decostand(t(X), "hellinger")
    Y <- if (gname == "biosample") H else
         rowsum(H, site)[lv, , drop = FALSE] /
         as.vector(table(site))[match(lv, levels(site))]

    # "single" = Hellinger once, then average per site (matches varpart_site.R)
    # "double" = the second decostand on line 44 of decay_sensitivity.R, which
    #            is what produced the slopes currently in the manuscript
    variants <- list(single = Y)
    if (gname != "biosample") variants$double <- decostand(Y, "hellinger")

    for (vname in names(variants)) {
      bc  <- vegdist(variants[[vname]], "bray")
      sim <- log(1 - as.vector(bc) + EPS)
      km  <- as.vector(geo)
      ok  <- km > 0 & is.finite(sim)
      fit <- lm(sim[ok] ~ log(km[ok]))
      s   <- summary(fit)

      add(grouping = gname, n_units = nlevels(site), dataset = nm,
          transform = vname, n_pairs = sum(ok),
          intercept = round(coef(fit)[1], 4),
          slope = round(coef(fit)[2], 4),
          r2 = round(s$r.squared, 4),
          p = format.pval(s$coefficients[2, 4], digits = 3),
          pairs_sharing_nothing = round(mean(as.vector(bc)[km > 0] >= 1 - 1e-12) * 100, 2))
      step("  ", nm, " [", vname, "]: slope ", round(coef(fit)[2], 4),
           "  R2 ", round(s$r.squared, 4), "  pairs ", sum(ok))
    }
  }
}

out <- do.call(rbind, rows)
write.table(out, OUT, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n")
print(out, row.names = FALSE)
cat("\nwrote ", OUT, "\n", sep = "")
cat("\nChecks:\n")
cat("  biosample          should be about -0.292 GCF, -0.571 vOTU, -0.302 MAG\n")
cat("  coord   [double]   should be about -0.205 GCF, -0.300 vOTU, -0.136 MAG\n")
cat("If both match, the only difference between the published site slopes and the\n")
cat("single-transform ones is the second decostand on line 44 of decay_sensitivity.R.\n")
