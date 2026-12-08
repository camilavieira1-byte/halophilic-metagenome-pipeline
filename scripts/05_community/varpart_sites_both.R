#!/usr/bin/env Rscript
# Variance partitioning with one observation per location, under BOTH site
# definitions, so the main result and its sensitivity check come from one run:
#
#   label : the curated Site column (121 distinct values) - the stronger
#           control, because it groups samples that belong to the same place
#   coord : unique Latitude_Longitude pairs (191) - the original grouping,
#           which splits one location whenever coordinates were recorded at
#           different decimal precision (e.g. Halite S010 is -20.9301,-70.0137
#           and -20.93,-70.014, about a metre apart, counted twice)
#
# Pipeline is otherwise identical to varpart_site.R: same sample filter, same
# Hellinger-per-BioSample then averaged per site, same ordiR2step selection.

library(vegan)
BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)
OUT  <- "varpart_sites_both.tsv"

# Haversine in base R, so this does not depend on geosphere being installed.
# r = 6378.137 km is geosphere::distHaversine's own default radius, so the
# coord grouping reproduces the distances of the original varpart_site.R run.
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

NCPU <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
if (is.na(NCPU) || NCPU < 1) NCPU <- 1
T0 <- Sys.time()
step <- function(...) {
  cat(sprintf("[%7.1fs] %s\n",
      as.numeric(difftime(Sys.time(), T0, units = "secs")), paste0(...)))
  flush.console()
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
  label = factor(ifelse(is.na(m$Site) | m$Site == "",
                        paste0("__nosite_", seq_len(nrow(m))), m$Site)),
  coord = factor(paste(m$Latitude, m$Longitude, sep = "_")))

nosite <- sum(is.na(m$Site) | m$Site == "")
if (nosite) step("WARNING: ", nosite, " BioSamples have no Site label; each counts as its own site")

rows <- list()
add  <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)

for (gname in names(GROUPINGS)) {
  site <- GROUPINGS[[gname]]
  lv   <- levels(site)
  step("=== grouping '", gname, "': ", length(KEEP), " BioSamples -> ",
       nlevels(site), " sites ===")

  dom  <- function(x) names(sort(table(x), decreasing = TRUE))[1]
  senv <- data.frame(
    habitat  = factor(tapply(m$Environment, site, dom)[lv]),
    logdepth = as.numeric(tapply(log10(RC[KEEP, "reads"]), site, mean)[lv]))
  slon <- as.numeric(tapply(m$Longitude, site, function(x) mean(x))[lv])
  slat <- as.numeric(tapply(m$Latitude,  site, function(x) mean(x))[lv])
  mixed <- sum(tapply(m$Environment, site, function(x) length(unique(x))) > 1)
  step("  sites spanning more than one environment: ", mixed, " (assigned the commonest)")
  print(table(senv$habitat))

  geo <- geo_km(slat, slon)
  pc  <- pcnm(geo)
  SP  <- as.data.frame(pc$vectors); names(SP) <- paste0("V", seq_len(ncol(SP)))
  step("  PCNM vectors available: ", ncol(SP))

  for (nm in names(SETS)) {
    X <- as.matrix(read.delim(gzfile(SETS[[nm]]), row.names = 1,
                              check.names = FALSE))[, KEEP, drop = FALSE]
    X <- X[rowSums(X) > 0, , drop = FALSE]
    H <- decostand(t(X), "hellinger")
    Y <- rowsum(H, site)[lv, , drop = FALSE] /
         as.vector(table(site))[match(lv, levels(site))]
    step("  ", nm, ": ", ncol(Y), " features, ", nrow(Y), " sites")

    m0 <- rda(Y ~ 1, data = SP); mf <- rda(Y ~ ., data = SP)
    set.seed(1)
    sel  <- ordiR2step(m0, scope = formula(mf), direction = "forward",
                       permutations = 99, trace = FALSE)
    vars <- attr(terms(formula(sel)), "term.labels")
    step("  ", nm, ": PCNM vectors selected = ", length(vars))
    SPk <- if (length(vars)) SP[, vars, drop = FALSE] else SP[, 1, drop = FALSE]

    for (resp in c("hellinger", "bray")) {
      v <- if (resp == "hellinger")
             varpart(Y, ~ habitat, SPk, ~ logdepth, data = senv)
           else
             varpart(vegdist(Y, "bray"), ~ habitat, SPk, ~ logdepth, data = senv)
      ind <- v$part$indfract
      for (i in seq_len(nrow(ind)))
        add(grouping = gname, n_sites = nlevels(site), dataset = nm,
            response = resp, n_pcnm = length(vars),
            fraction = rownames(ind)[i],
            adj_r2 = round(ind[i, "Adj.R.square"], 5))
      print(v)
    }
  }
}

out <- do.call(rbind, rows)
write.table(out, OUT, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
step("wrote ", OUT, " (", nrow(out), " rows)")

# the three fractions the paper quotes, side by side
key <- out[out$fraction %in% c("[a] = X1 | X2+X3", "[b] = X2 | X1+X3", "[c] = X3 | X1+X2"), ]
key$term <- c("habitat", "space", "depth")[match(key$fraction,
              c("[a] = X1 | X2+X3", "[b] = X2 | X1+X3", "[c] = X3 | X1+X2"))]
cat("\n--- unique fractions (adjusted R2) ---\n")
print(key[, c("grouping", "n_sites", "dataset", "response", "n_pcnm", "term", "adj_r2")],
      row.names = FALSE)
