library(vegan); library(geosphere)
BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)

META <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors=FALSE)
rownames(META) <- META$BioSample
RC <- read.delim("biosample_read_counts.tsv"); rownames(RC) <- RC$BioSample
SETS <- list(GCF  = "gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz",
             vOTU = "votu_biosample_abundance_r0.5_f300.0.tsv.gz",
             MAG  = "mag_biosample_abundance_r0.5_f300.0.tsv.gz")

KEEP <- NULL
for (nm in names(SETS)) {
  X <- as.matrix(read.delim(gzfile(SETS[[nm]]), row.names=1, check.names=FALSE))
  s <- colnames(X)[colSums(X) > 0]
  s <- s[s %in% rownames(META) & s %in% rownames(RC)]
  s <- s[!is.na(META[s,"Latitude"]) & !is.na(META[s,"Longitude"]) & RC[s,"reads"] > 0]
  KEEP <- if (is.null(KEEP)) s else intersect(KEEP, s)
}
m <- META[KEEP, ]
env <- data.frame(habitat = factor(m$Environment), logdepth = log10(RC[KEEP,"reads"]))

# spatial eigenvectors from great-circle distance
geo <- as.dist(distm(cbind(m$Longitude, m$Latitude), fun = distHaversine)/1000)
pc  <- pcnm(geo)
SP  <- as.data.frame(pc$vectors)
names(SP) <- paste0("V", seq_len(ncol(SP)))
cat("PCNM vectors:", ncol(SP), "\n")

for (nm in names(SETS)) {
  X <- as.matrix(read.delim(gzfile(SETS[[nm]]), row.names=1, check.names=FALSE))[, KEEP]
  X <- X[rowSums(X) > 0, ]
  Y <- decostand(t(X), "hellinger")
  cat("\n##########", nm, ":", nrow(X), "features ##########\n")

  # forward-select spatial vectors so space is not overfitted
  m0 <- rda(Y ~ 1, data = SP)
  mf <- rda(Y ~ ., data = SP)
  set.seed(1)
  sel <- ordiR2step(m0, scope = formula(mf), direction = "forward",
                    permutations = 99, trace = FALSE)
  keptv <- attr(terms(sel), "term.labels")
  cat("spatial vectors retained:", length(keptv), "\n")
  SPk <- if (length(keptv)) SP[, keptv, drop = FALSE] else SP[, 1, drop = FALSE]

  vp <- varpart(Y, ~ habitat, SPk, ~ logdepth, data = env)
  cat("\n--- tb-RDA (Hellinger), primary ---\n"); print(vp)

  dm <- vegdist(Y, "bray")
  vpb <- varpart(dm, ~ habitat, SPk, ~ logdepth, data = env)
  cat("\n--- dbRDA (Bray), consistency check ---\n"); print(vpb)
  png(paste0("varpart_", nm, ".png"), width = 900, height = 900, res = 130)
  plot(vp, Xnames = c("habitat", "space", "depth"))
  dev.off()
}
