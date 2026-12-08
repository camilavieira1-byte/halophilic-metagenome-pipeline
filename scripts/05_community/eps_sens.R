#!/usr/bin/env Rscript
# eps_sens.R
# How much of each decay slope is the epsilon rather than the data?
# Pairs that share nothing get log(0 + EPS); with EPS = 1e-6 that is
# -13.8, about seven log units below the lowest real similarity.
# vOTU has 14.8% of its pairs there, GCF 2.0%, MAG 2.7%.
BASE <- Sys.getenv("SALINE_BASE", unset = ".")
setwd(BASE)

P <- read.delim(gzfile("figure1_pairs.tsv.gz"))
cat("rows:", nrow(P), "\ncols:",
    paste(names(P), collapse = ", "), "\n\n")

EPSL <- c(1e-3, 1e-4, 1e-6, 1e-8)
res <- list()

for (ds in unique(P$dataset)) {
  for (lv in unique(P$level)) {
    d <- P[P$dataset == ds & P$level == lv, ]
    if (nrow(d) == 0) next
    z <- d$sim <= 0
    for (e in EPSL) {
      f <- lm(log(d$sim + e) ~ log(d$km))
      res[[length(res) + 1]] <- data.frame(
        dataset = ds, level = lv,
        rule = sprintf("eps %.0e", e),
        n = nrow(d), pct_floor = 100 * mean(z),
        slope = unname(coef(f)[2]),
        r2 = summary(f)$r.squared)
    }
    dn <- d[!z, ]
    f <- lm(log(dn$sim) ~ log(dn$km))
    res[[length(res) + 1]] <- data.frame(
      dataset = ds, level = lv,
      rule = "drop zero-sim pairs",
      n = nrow(dn), pct_floor = 0,
      slope = unname(coef(f)[2]),
      r2 = summary(f)$r.squared)
  }
}

R <- do.call(rbind, res)
write.table(R, "eps_sens.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)

cat("=== BioSample level ===\n")
print(R[R$level == "BioSample", ], row.names = FALSE,
      digits = 4)
cat("\n=== Site level ===\n")
print(R[R$level == "Site", ], row.names = FALSE, digits = 4)

cat("\n=== is vOTU still the steepest? (BioSample) ===\n")
B <- R[R$level == "BioSample", ]
for (rl in unique(B$rule)) {
  s <- B[B$rule == rl, ]
  g <- s$slope[s$dataset == "GCF"]
  v <- s$slope[s$dataset == "vOTU"]
  m <- s$slope[s$dataset == "MAG"]
  cat(sprintf("%-20s GCF %7.4f  vOTU %7.4f  MAG %7.4f",
              rl, g, v, m))
  cat(sprintf("   vOTU/GCF %.2f  vOTU/MAG %.2f\n", v / g, v / m))
}

cat("\n=== do zero-sim pairs sit at large distances? ===\n")
for (ds in unique(P$dataset)) {
  d <- P[P$dataset == ds & P$level == "BioSample", ]
  z <- d$sim <= 0
  if (!any(z)) {
    cat(ds, ": no zero-similarity pairs\n")
    next
  }
  cat(sprintf("%-5s floor %5.2f%%  median km: floor %8.1f, rest %8.1f\n",
      ds, 100 * mean(z), median(d$km[z]), median(d$km[!z])))
  br <- cut(d$km,
            breaks = c(0, 1, 10, 100, 1000, 1e4, 1e5),
            include.lowest = TRUE)
  cat("   % of pairs on the floor, by distance bin:\n")
  print(round(100 * tapply(z, br, mean), 2))
  cat("\n")
}
cat("wrote eps_sens.tsv\n")
