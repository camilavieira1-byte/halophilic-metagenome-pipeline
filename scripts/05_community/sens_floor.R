#!/usr/bin/env Rscript
# sens_floor.R
# Does a per-layer richness floor change the headline statistics?
# floor 1 = the current rule (non-zero in all three layers).
suppressPackageStartupMessages(library(vegan))

BASE <- Sys.getenv("SALINE_BASE", unset = ".")
setwd(BASE)
NCPU <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8"))
EPS <- 1e-6
FLOORS <- c(1, 5, 20)

T0 <- Sys.time()
step <- function(...) {
  cat(sprintf("[%7.1fs] %s\n",
    as.numeric(difftime(Sys.time(), T0, units = "secs")),
    paste0(...)))
  flush.console()
}

hav <- function(la1, lo1, la2, lo2, r = 6378.137) {
  p <- pi / 180
  a <- sin((la2 - la1) * p / 2)^2 +
       cos(la1 * p) * cos(la2 * p) *
       sin((lo2 - lo1) * p / 2)^2
  2 * r * asin(pmin(1, sqrt(a)))
}
geo_km <- function(lat, lon) {
  n <- length(lat)
  G <- matrix(0, n, n)
  for (i in seq_len(n)) G[i, ] <- hav(lat[i], lon[i], lat, lon)
  as.dist(G)
}

META <- read.csv("analysis_metadata_v4_biosamples.csv",
                 stringsAsFactors = FALSE)
rownames(META) <- META$BioSample
RC <- read.delim("biosample_read_counts.tsv")
rownames(RC) <- RC$BioSample

SETS <- list(
  GCF  = "gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz",
  vOTU = "votu_biosample_abundance_r0.5_f300.0.tsv.gz",
  MAG  = "mag_biosample_abundance_r0.5_f300.0.tsv.gz")

MATS <- list()
RICH <- list()
BK <- NULL
for (nm in names(SETS)) {
  X <- as.matrix(read.delim(gzfile(SETS[[nm]]),
                 row.names = 1, check.names = FALSE))
  MATS[[nm]] <- X
  RICH[[nm]] <- colSums(X > 0)
  s <- colnames(X)[colSums(X) > 0]
  s <- s[s %in% rownames(META) & s %in% rownames(RC)]
  s <- s[!is.na(META[s, "Latitude"]) &
         !is.na(META[s, "Longitude"]) &
         RC[s, "reads"] > 0]
  BK <- if (is.null(BK)) s else intersect(BK, s)
}
step(length(BK), " BioSamples before any floor (expect 638)")

res <- list()
add <- function(...) {
  res[[length(res) + 1]] <<- data.frame(...,
    stringsAsFactors = FALSE)
}

for (fl in FLOORS) {
  ok <- BK
  for (nm in names(SETS)) ok <- ok[RICH[[nm]][ok] >= fl]
  m <- META[ok, ]
  step("=== floor ", fl, " : ", length(ok), " BioSamples ===")
  drp <- setdiff(BK, ok)
  if (length(drp) > 0 && length(drp) <= 25) {
    cat("   dropped: ", paste(drp, collapse = ", "), "\n")
  }

  G <- geo_km(m$Latitude, m$Longitude)
  env <- data.frame(
    habitat  = factor(m$Environment),
    logdepth = log10(RC[ok, "reads"]))

  for (nm in names(SETS)) {
    Y <- decostand(t(MATS[[nm]][, ok, drop = FALSE]),
                   "hellinger")
    D <- vegdist(Y, "bray")

    a <- adonis2(D ~ habitat + logdepth, data = env,
                 by = "margin", permutations = 999,
                 parallel = NCPU)
    bd <- anova(betadisper(D, env$habitat))
    mt <- mantel(D, G, method = "spearman",
                 permutations = 999)

    sim <- as.vector(1 - D)
    km  <- as.vector(G)
    d0  <- km > 0
    fit <- lm(log(sim[d0] + EPS) ~ log(km[d0]))

    add(floor = fl, n = length(ok), dataset = nm,
        habitat_r2 = a$R2[1], habitat_F = a$F[1],
        depth_r2 = a$R2[2],
        disper_F = bd[["F value"]][1],
        mantel_r = mt$statistic,
        decay_slope = unname(coef(fit)[2]),
        decay_r2 = summary(fit)$r.squared)

    step(sprintf(
      "   %-4s habR2 %.3f  disF %6.2f  mant %.3f  slope %.4f",
      nm, a$R2[1], bd[["F value"]][1], mt$statistic,
      coef(fit)[2]))
  }
}

R <- do.call(rbind, res)
write.table(R, "sens_floor.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("\n")
print(R, row.names = FALSE, digits = 4)
cat("\nfloor 1 must reproduce the published values:\n")
cat("  habitat R2   0.270 / 0.222 / 0.250\n")
cat("  disper F     51.67 / 36.69 / 35.47\n")
cat("  mantel r     0.217 / 0.271 / 0.196\n")
cat("  decay slope  -0.2922 / -0.5708 / -0.3022\n")
cat("(order: GCF / vOTU / MAG)\n")
step("wrote sens_floor.tsv")
