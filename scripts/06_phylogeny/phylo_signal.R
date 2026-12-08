# D statistic per BGC class on the bacterial tree + Firth domain enrichment.
# Denominator is every MAG in the two trees (2,029). MAGs with no BGC at all are
# genuine absences for every class and are filled as zeros, not dropped.
suppressPackageStartupMessages({
  library(ape); library(phangorn); library(caper); library(logistf)
})
BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)

C  <- as.matrix(read.delim(gzfile("mag_class_counts.tsv.gz"), row.names = 1,
                           check.names = FALSE)) > 0
arc <- read.delim("mag_phylogeny/gtdbtk_r232/gtdbtk.ar53.summary.tsv")$user_genome
bac <- read.delim("mag_phylogeny/gtdbtk_r232/gtdbtk.bac120.summary.tsv")$user_genome
allm <- union(arc, bac)

P <- matrix(FALSE, nrow(C), length(allm), dimnames = list(rownames(C), allm))
sh <- intersect(colnames(C), allm)
P[, sh] <- C[, sh]

# total BGC load per genome, for the load-adjusted model below
Craw <- as.matrix(read.delim(gzfile("mag_class_counts.tsv.gz"), row.names = 1,
                             check.names = FALSE))
load <- setNames(rep(0, length(allm)), allm)
load[sh] <- colSums(Craw[, sh, drop = FALSE])
cat(sprintf("BGC load per genome: archaea median %.0f, bacteria median %.0f\n",
            median(load[allm %in% arc]), median(load[!(allm %in% arc)])))
dom <- ifelse(allm %in% arc, "Archaea", "Bacteria")
cat(sprintf("%d classes x %d MAGs (%d archaeal, %d bacterial)\n",
            nrow(P), ncol(P), sum(dom == "Archaea"), sum(dom == "Bacteria")))
cat(sprintf("MAGs with no BGC at all, filled as zeros: %d archaeal, %d bacterial\n",
            sum(!(arc %in% colnames(C))), sum(!(bac %in% colnames(C)))))

# ---------- D statistic, full bacterial tree --------------------------------
tr <- read.tree("mag_phylogeny/trees_all/tree_bac120.treefile")
tr$node.label <- NULL
tr <- multi2di(midpoint(tr))
tips <- intersect(tr$tip.label, allm[dom == "Bacteria"])
tr <- keep.tip(tr, tips)
cat(sprintf("bacterial tree: %d tips used\n", length(tips)))

MIN  <- 20
PB   <- P[, tips, drop = FALSE]
cand <- rownames(PB)[rowSums(PB) >= MIN & rowSums(!PB) >= MIN]
cat(sprintf("classes tested for D: %d\n", length(cand)))

set.seed(1)
res <- list()
for (cl in cand) {
  df <- data.frame(tip = tips, trait = as.integer(PB[cl, tips]),
                   stringsAsFactors = FALSE)
  cd <- comparative.data(phy = tr, data = df, names.col = tip)
  d  <- try(phylo.d(cd, binvar = trait, permut = 10000), silent = TRUE)
  if (inherits(d, "try-error")) { cat("  FAILED:", cl, "\n"); next }
  res[[cl]] <- data.frame(class = cl, n_mags = sum(df$trait), n_tips = length(tips),
                          D = unname(d$DEstimate),
                          p_random = unname(d$Pval1), p_brownian = unname(d$Pval0))
  cat(sprintf("  %-28s n=%4d  D=%+.2f  p_rand=%.3f  p_brown=%.3f\n",
              cl, sum(df$trait), d$DEstimate, d$Pval1, d$Pval0))
}
D <- do.call(rbind, res)
# Benjamini-Hochberg across classes, applied to each null separately, so the D
# tests are corrected on the same footing as the enrichment tests below.
D$p_random_BH   <- p.adjust(D$p_random,   method = "BH")
D$p_brownian_BH <- p.adjust(D$p_brownian, method = "BH")
D <- D[order(D$D), ]
write.table(D, "d_statistic_bac120.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

cat("\n--- after BH correction ---\n")
cat("indistinguishable from Brownian:\n")
print(D[D$p_brownian_BH >= 0.05, c("class","n_mags","D","p_brownian","p_brownian_BH")], row.names = FALSE)
cat("\nindistinguishable from random:\n")
print(D[D$p_random_BH >= 0.05, c("class","n_mags","D","p_random","p_random_BH")], row.names = FALSE)
cat(sprintf("\nmoved into the Brownian group by correction: %d classes\n",
            sum(D$p_brownian < 0.05 & D$p_brownian_BH >= 0.05)))

# ---------- Firth-penalised domain enrichment over all 2,029 ----------------
cand2 <- rownames(P)[rowSums(P) >= 10]
cat(sprintf("\nclasses tested for enrichment: %d\n", length(cand2)))
e <- list()
for (cl in cand2) {
  y <- as.integer(P[cl, ]); x <- factor(dom, levels = c("Bacteria", "Archaea"))
  ll <- log1p(load)
  f  <- try(logistf(y ~ x,      control = logistf.control(maxit = 500)), silent = TRUE)
  fa <- try(logistf(y ~ x + ll, control = logistf.control(maxit = 500)), silent = TRUE)
  if (inherits(f, "try-error")) next
  adj <- if (inherits(fa, "try-error")) c(NA, NA, NA, NA) else
         c(exp(unname(coef(fa)[2])), exp(unname(fa$ci.lower[2])),
           exp(unname(fa$ci.upper[2])), unname(fa$prob[2]))
  e[[cl]] <- data.frame(class = cl,
    n_arc = sum(y[dom == "Archaea"]),  n_arc_tot = sum(dom == "Archaea"),
    n_bac = sum(y[dom == "Bacteria"]), n_bac_tot = sum(dom == "Bacteria"),
    pct_arc = 100*sum(y[dom == "Archaea"])/sum(dom == "Archaea"),
    pct_bac = 100*sum(y[dom == "Bacteria"])/sum(dom == "Bacteria"),
    OR = exp(unname(coef(f)[2])),
    lo = exp(unname(f$ci.lower[2])), hi = exp(unname(f$ci.upper[2])),
    p  = unname(f$prob[2]),
    OR_adj = adj[1], lo_adj = adj[2], hi_adj = adj[3], p_adj = adj[4])
}
E <- do.call(rbind, e)
E$p_BH     <- p.adjust(E$p,     method = "BH")
E$p_adj_BH <- p.adjust(E$p_adj, method = "BH")
E <- E[order(E$OR), ]
write.table(E, "domain_enrichment_firth.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nmost depleted in Archaea:\n")
print(head(E[, c("class","n_arc","n_bac","pct_arc","pct_bac","OR","lo","hi","p_BH")], 6), row.names = FALSE)
cat("\nmost enriched in Archaea:\n")
print(tail(E[, c("class","n_arc","n_bac","pct_arc","pct_bac","OR","lo","hi","p_BH")], 6), row.names = FALSE)
cat("\nunadjusted vs load-adjusted (OR for Archaea relative to Bacteria):\n")
print(E[, c("class","n_arc","n_bac","OR","p_BH","OR_adj","p_adj_BH")], row.names = FALSE)
cat(sprintf("\nclasses significant unadjusted: %d | still significant after adjusting for load: %d\n",
            sum(E$p_BH < 0.05), sum(E$p_BH < 0.05 & E$p_adj_BH < 0.05, na.rm = TRUE)))
cat("\nwrote d_statistic_bac120.tsv + domain_enrichment_firth.tsv\n")
